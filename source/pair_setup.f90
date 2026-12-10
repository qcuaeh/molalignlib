! MolAlignLib
! Copyright (C) 2026 José M. Vásquez

! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.

! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.

! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <https://www.gnu.org/licenses/>.

module pair_setup
! Preparation of the two molecules for comparison, shared by the programs
! and the C bindings: padding, included atoms, atom types, bond graphs and
! the coordinates used by the searches (prepare_atom_pair,
! prepare_bonded_pair); and, for each result, the superposition of
! molecule 2 (superpose_pair) and the full atom permutation
! (complete_pair_mapping).
!
! With keepstereo_flag and remap_flag, prepare_bonded_pair also tags the
! sp3 centers of both molecules (see stereo_tags), including those that
! keep a single excluded neighbour (a CH seen without its hydrogen), and
! with usebondtype_flag the E/Z configuration of their double bonds. The
! searches use the tags of the included atoms; repair_pair_mapping then
! keeps the handedness of the results that did not come from a stereo
! search (the isomer solutions), and complete_pair_mapping that of the
! centers whose excluded atoms (dummy atoms, and hydrogens with heavy_flag)
! it pairs. Both search the symmetries of molecule 1 (stereo_repair), which
! keeps the adjacency difference. Without align_flag, repair_pair_mapping
! also re-pairs every result in the frame where its RMSD is computed.
!
! The routines report errors through error_code and never stop, so the C
! bindings can return the code; the programs pass it to stop_on_pair_error,
! which turns it into a message.
! They read the run options from flags (heavy_flag, massweight_flag,
! mirror_flag, align_flag, rebond_flag, usebondtype_flag, keepstereo_flag,
! remap_flag), which the caller must set first.
use, intrinsic :: iso_fortran_env, only: error_unit
use parameters
use common_types
use chemdata
use molecule
use adjacency
use euclidean
use assorting
use flags
use error_codes
use stereo_tags
use stereo_repair
implicit none
private
public molpair_t
public prepare_atom_pair
public prepare_bonded_pair
public check_atom_order
public superpose_pair
public repair_pair_mapping
public tag_pair_graphs
public complete_pair_mapping
public stop_on_pair_error

! The two molecules, ready for comparison.
!
! atoms and bonds are full (padded) arrays: the smaller molecule is padded
! with dummy atoms appended after its real atoms, so that both molecules
! have n_padding atoms and every atom permutation can be a bijection. Real
! atoms keep their indices; padding atoms are recognised by index
! (> n_atom1 or > n_atom2) and never get bonds. Padding atoms have the
! element number of dummy atoms (PADDING_ELNUM = DUMMY_ELNUM); real dummy
! atoms of the input are real atoms and keep their bonds.
!
! The comparison works on the included atoms only (atomset1, atomset2):
! every atom but the dummy atoms, and with heavy_flag but the hydrogens
! too. The excluded atoms are paired afterwards (complete_pair_mapping)
! and follow the alignment, but do not count in the RMSD. The included
! atoms are numbered 1..size(atomset1) in molecule 1 and 1..size(atomset2) in
! molecule 2. atomtypes, adjcs, weights, coords and wcoords use that
! compact numbering, and so do the atom mappings of the searches
! (mapping1); complete_pair_mapping turns a mapping into a permutation of
! all (padded) atoms.
type :: molpair_t
   ! Number of real atoms of each molecule, and of atoms after padding
   integer(IK) :: n_atom1, n_atom2, n_padding
   type(atom_t), dimension(:), allocatable :: atoms1, atoms2
   type(bond_t), dimension(:), allocatable :: bonds1, bonds2
   integer(IK), dimension(:), allocatable :: atomset1, atomset2
   type(partition_t) :: atomtypes
   ! Bond graphs of the included atoms, their numbers of fragments and the
   ! maximum allowed (only set by prepare_bonded_pair)
   type(adjc_t), dimension(:), allocatable :: adjcs1, adjcs2
   integer(IK) :: n_frag1 = 0, n_frag2 = 0, max_frags = 0
   ! Weights of the included atoms, normalised to sum 1
   real(RK), dimension(:), allocatable :: weights1, weights2
   ! Linear transformation applied to molecule 2 (MIRROR_MATRIX or
   ! IDENTITY_MATRIX)
   real(RK) :: transmat2(3,3)
   ! Centers of the included atoms (ORIGIN without align_flag); center2 is
   ! in the transformed frame of molecule 2
   real(RK) :: center1(3), center2(3)
   ! Coordinates of all (padded) atoms, molecule 2 transformed and, with
   ! align_flag, moved onto the center of molecule 1. They are only used to
   ! align the whole molecule 2 and to pair the excluded atoms.
   real(RK), dimension(:,:), allocatable :: full_coords1, full_coords2
   ! Coordinates of the included atoms, as full_coords
   real(RK), dimension(:,:), allocatable :: coords1, coords2
   ! Weighted coordinates of the included atoms, each molecule centered on
   ! its own center: the coordinates the searches work on
   real(RK), dimension(:,:), allocatable :: wcoords1, wcoords2
   ! Stereo tags of the bond graphs of the included atoms, and with
   ! heavy_flag of all (padded) atoms, with the untyped bond graphs of all
   ! atoms (only set by prepare_bonded_pair, with keepstereo_flag and
   ! remap_flag; unallocated otherwise)
   type(stereo_t) :: stereo, full_stereo
   type(adjc_t), dimension(:), allocatable :: full_adjcs1, full_adjcs2
   ! Number of excluded neighbours of every included atom (set with the
   ! stereo tags when atoms are excluded)
   integer(IK), dimension(:), allocatable :: n_hidden1, n_hidden2
end type

contains

subroutine prepare_atom_pair(atoms1, atoms2, bonds1, bonds2, pair, error_code)
! Prepare two atom clusters (atormsd): no bond graphs are built. The bonds
! are kept as given, only to pair the excluded atoms
! (complete_pair_mapping). Fails with ERROR_NOT_ISOMERS.
   type(atom_t), dimension(:), intent(in) :: atoms1, atoms2
   type(bond_t), dimension(:), intent(in) :: bonds1, bonds2
   type(molpair_t), intent(out) :: pair
   integer(IK), intent(out) :: error_code

   call set_atoms(atoms1, atoms2, bonds1, bonds2, pair, error_code)
   if (error_code /= SUCCESS) return

   call set_coordinates(pair)
end subroutine

subroutine prepare_bonded_pair(atoms1, atoms2, bonds1, bonds2, max_frags, pair, error_code)
! Prepare two molecules with bond graphs (conformsd, isormsd). Fails, in
! this order of checks, with ERROR_NOT_ISOMERS, then (only with
! usebondtype_flag) ERROR_UNDEFINED_BOND_TYPE or
! ERROR_INVALID_BOND_TYPE, then ERROR_TOO_MANY_FRAGMENTS
! when either molecule has more than max_frags fragments (pair%n_frag1
! and pair%n_frag2 tell which). With keepstereo_flag and remap_flag it
! also sets the stereo tags (set_stereo_tags).
   type(atom_t), dimension(:), intent(in) :: atoms1, atoms2
   type(bond_t), dimension(:), intent(in) :: bonds1, bonds2
   integer(IK), intent(in) :: max_frags
   type(molpair_t), intent(out) :: pair
   integer(IK), intent(out) :: error_code

   pair%max_frags = max_frags

   call set_atoms(atoms1, atoms2, bonds1, bonds2, pair, error_code)
   if (error_code /= SUCCESS) return

   call set_bond_graphs(pair, error_code)
   if (error_code /= SUCCESS) return

   call set_coordinates(pair)

   if (keepstereo_flag .and. remap_flag) call set_stereo_tags(pair)
end subroutine

subroutine set_atoms(atoms1, atoms2, bonds1, bonds2, pair, error_code)
! Pad the molecules, select the included atoms and collect their atom
! types. Fails with ERROR_NO_COMPARED_ATOMS when either molecule has no
! included atom, then with ERROR_NOT_ISOMERS when the molecules are not
! isomers. Dummy atoms are never included, so their counts may differ.
! Without heavy_flag the atom sets hold all other real atoms, so
! different hydrogen counts are caught here.
   type(atom_t), dimension(:), intent(in) :: atoms1, atoms2
   type(bond_t), dimension(:), intent(in) :: bonds1, bonds2
   type(molpair_t), intent(inout) :: pair
   integer(IK), intent(out) :: error_code

   error_code = SUCCESS

   pair%atoms1 = atoms1
   pair%atoms2 = atoms2
   pair%bonds1 = bonds1
   pair%bonds2 = bonds2

   ! Pad the smaller molecule with dummy atoms appended at the end
   pair%n_atom1 = size(atoms1)
   pair%n_atom2 = size(atoms2)
   pair%n_padding = max(pair%n_atom1, pair%n_atom2)
   call pad_atoms(pair%atoms1, pair%n_padding)
   call pad_atoms(pair%atoms2, pair%n_padding)

   ! Atom sets only ever contain real atoms, and never dummy atoms
   if (heavy_flag) then
      ! Include only heavy atoms
      call include_heavy_atoms(pair%atoms1(1:pair%n_atom1), pair%atomset1)
      call include_heavy_atoms(pair%atoms2(1:pair%n_atom2), pair%atomset2)
   else
      ! Include all atoms but the dummy atoms
      call include_all_atoms(pair%atoms1(1:pair%n_atom1), pair%atomset1)
      call include_all_atoms(pair%atoms2(1:pair%n_atom2), pair%atomset2)
   end if

   ! Abort if there is nothing to compare (the weights could not be
   ! normalised, nor the molecules superposed)
   if (size(pair%atomset1) == 0 .or. size(pair%atomset2) == 0) then
      error_code = ERROR_NO_COMPARED_ATOMS
      return
   end if

   ! Collect atom types in a partition
   call collect_atomtypes(pair%atoms1(pair%atomset1), pair%atoms2(pair%atomset2), pair%atomtypes)

   ! Abort if molecules are not isomers
   if (any(pair%atomtypes%parts%n_item1 /= pair%atomtypes%parts%n_item2)) then
      error_code = ERROR_NOT_ISOMERS
      return
   end if
end subroutine

subroutine set_bond_graphs(pair, error_code)
! Bond graphs of the included atoms (bonds to excluded atoms are dropped),
! with the bonds perceived from geometry with rebond_flag. Fails with
! ERROR_UNDEFINED_BOND_TYPE or ERROR_INVALID_BOND_TYPE
! (only with usebondtype_flag), then with ERROR_TOO_MANY_FRAGMENTS.
   type(molpair_t), intent(inout) :: pair
   integer(IK), intent(out) :: error_code

   ! Reset bonds, with tolerance bond_tol (padding atoms never get bonds).
   ! Dummy atoms have no covalent radius, so their bonds are kept from the
   ! input: they are only used to pair the dummy atoms and are written out.
   if (rebond_flag) then
      call rebond_atoms(pair%atoms1(1:pair%n_atom1), pair%bonds1)
      call rebond_atoms(pair%atoms2(1:pair%n_atom2), pair%bonds2)
   end if

   ! With usebondtype_flag, reject invalid bond types between included
   ! atoms (ERROR_UNDEFINED_BOND_TYPE or
   ! ERROR_INVALID_BOND_TYPE)
   call check_bondtypes(pair%atomset1, pair%n_padding, pair%bonds1, error_code)
   if (error_code /= SUCCESS) return
   call check_bondtypes(pair%atomset2, pair%n_padding, pair%bonds2, error_code)
   if (error_code /= SUCCESS) return

   ! Without usebondtype_flag only connectivity counts: adjacency_from_bonds
   ! makes every bond UNDEFINED_BOND_TYPE. With it, two atom pairs match
   ! when both are unbonded or bonded with the same type, so bond types
   ! guide the HNA refinement and count in the adjacency difference; bonds
   ! of undefined type are then an error.
   call adjacency_from_bonds(pair%atomset1, pair%n_padding, pair%bonds1, pair%adjcs1, error_code)
   if (error_code /= SUCCESS) return
   call adjacency_from_bonds(pair%atomset2, pair%n_padding, pair%bonds2, pair%adjcs2, error_code)
   if (error_code /= SUCCESS) return

   ! Abort if either molecule has more fragments than allowed (counted on
   ! the bond graph of the included atoms, which is what the search uses)
   pair%n_frag1 = count_fragments(pair%adjcs1)
   pair%n_frag2 = count_fragments(pair%adjcs2)
   if (pair%n_frag1 > pair%max_frags .or. pair%n_frag2 > pair%max_frags) then
      error_code = ERROR_TOO_MANY_FRAGMENTS
      return
   end if
end subroutine

subroutine rebond_atoms(atoms, bonds)
! Replace bonds by the bonds perceived from geometry (bonds_from_atoms),
! keeping the bonds of bonds to dummy atoms, which geometry cannot give.
! Pass only the real atoms (not the padding atoms).
   type(atom_t), dimension(:), intent(in) :: atoms
   type(bond_t), dimension(:), allocatable, intent(inout) :: bonds
   ! Local variables
   type(bond_t), dimension(:), allocatable :: perceived

   call bonds_from_atoms(atoms, perceived)
   bonds = [perceived, dummy_bonds(atoms, bonds)]
end subroutine

subroutine set_coordinates(pair)
! Weights, transformation of molecule 2, centers and coordinates (see
! molpair_t)
   type(molpair_t), intent(inout) :: pair
   ! Local variables
   real(RK), dimension(:), allocatable :: unit_weights

   ! Weights of the included atoms, normalised to sum 1 over them so both
   ! molecules are scaled by the same factor
   if (massweight_flag) then
      pair%weights1 = atomic_masses(pair%atoms1(pair%atomset1)%elnum)
      pair%weights2 = atomic_masses(pair%atoms2(pair%atomset2)%elnum)
   else
      allocate (pair%weights1(size(pair%atomset1)), pair%weights2(size(pair%atomset2)))
      pair%weights1 = 1.0_RK
      pair%weights2 = 1.0_RK
   end if
   pair%weights1 = pair%weights1/sum(pair%weights1)
   pair%weights2 = pair%weights2/sum(pair%weights2)

   ! Linear transformation applied to molecule 2
   if (mirror_flag) then
      pair%transmat2 = MIRROR_MATRIX
   else
      pair%transmat2 = IDENTITY_MATRIX
   end if

   ! Coordinates of all (padded) atoms, molecule 2 transformed
   allocate (unit_weights(pair%n_padding))
   unit_weights = 1.0_RK
   pair%full_coords1 = get_coords(pair%atoms1, unit_weights, ORIGIN, IDENTITY_MATRIX)
   pair%full_coords2 = get_coords(pair%atoms2, unit_weights, ORIGIN, pair%transmat2)

   ! Coordinates of the included atoms, in the compact numbering of mapping1
   pair%coords1 = pair%full_coords1(:, pair%atomset1)
   pair%coords2 = pair%full_coords2(:, pair%atomset2)

   ! Centers of the included atoms. They are taken from the coordinates, so
   ! center2 is in the transformed (e.g. mirrored) frame of molecule 2.
   if (align_flag) then
      pair%center1 = get_centroid(pair%coords1, pair%weights1)
      pair%center2 = get_centroid(pair%coords2, pair%weights2)
   else
      pair%center1 = ORIGIN
      pair%center2 = ORIGIN
   end if

   ! Weighted coordinates of the included atoms.
   ! coords2 is already transformed, hence IDENTITY_MATRIX for both.
   pair%wcoords1 = get_coords(pair%coords1, pair%weights1, pair%center1, IDENTITY_MATRIX)
   pair%wcoords2 = get_coords(pair%coords2, pair%weights2, pair%center2, IDENTITY_MATRIX)

   ! Move molecule 2 onto the center of molecule 1
   if (align_flag) then
      call translate_coords(pair%full_coords2, pair%center1 - pair%center2)
      call translate_coords(pair%coords2, pair%center1 - pair%center2)
   end if
end subroutine

subroutine set_stereo_tags(pair)
! Stereo tags of both molecules, from their unweighted coordinates
! (molecule 2 reflected with mirror_flag; translations do not change the
! tags). When atoms are excluded from the search (hydrogens with
! heavy_flag, dummy atoms) also those of all atoms, to keep the handedness
! of the centers whose excluded atoms complete_pair_mapping pairs; the bond
! types of excluded atoms were never validated, so their bond graphs are
! untyped. The tags of the included atoms then count the excluded
! neighbours, so that a center with a single one (CH) is tagged too (see
! stereo_tags::compute_stereo_tags). The units of all atoms (double bonds,
! cumulenes, hindered axes) are those between included atoms, with the
! excluded neighbours of their ends (so that the hydrogens of a =CH2 end,
! which the search does not see, are paired keeping the configuration).
   type(molpair_t), intent(inout) :: pair
   integer(IK), dimension(:), allocatable :: partner1, partner2, axis1, axis2, kind1, kind2

   if (size(pair%atomset1) < pair%n_padding .or. size(pair%atomset2) < pair%n_padding) then
      call untyped_adjcs(pair%n_padding, pair%bonds1, pair%full_adjcs1)
      call untyped_adjcs(pair%n_padding, pair%bonds2, pair%full_adjcs2)
      pair%n_hidden1 = pair%full_adjcs1(pair%atomset1)%n_adj - pair%adjcs1%n_adj
      pair%n_hidden2 = pair%full_adjcs2(pair%atomset2)%n_adj - pair%adjcs2%n_adj

      call candidate_units(pair%adjcs1, partner1, axis1, kind1, pair%n_hidden1)
      call candidate_units(pair%adjcs2, partner2, axis2, kind2, pair%n_hidden2)
      pair%full_stereo%partner1 = full_index(partner1, pair%atomset1)
      pair%full_stereo%partner2 = full_index(partner2, pair%atomset2)
      pair%full_stereo%axis1 = full_index(axis1, pair%atomset1)
      pair%full_stereo%axis2 = full_index(axis2, pair%atomset2)
      pair%full_stereo%kind1 = full_value(kind1, pair%atomset1)
      pair%full_stereo%kind2 = full_value(kind2, pair%atomset2)
      call compute_stereo_tags(pair%full_adjcs1, pair%full_coords1, pair%full_stereo, 1_IK)
      call compute_stereo_tags(pair%full_adjcs2, pair%full_coords2, pair%full_stereo, 2_IK)
   end if

   call tag_pair_graphs(pair, pair%adjcs1, pair%adjcs2, pair%stereo)

contains

   function full_index(atom_of, atomset) result(full)
   ! An atom index per included atom (partner or axis neighbour, 0 for
   ! none), moved to full indices on both sides
      integer(IK), dimension(:), intent(in) :: atom_of, atomset
      integer(IK), dimension(pair%n_padding) :: full
      integer(IK) :: i

      full = 0
      do i = 1, size(atom_of)
         if (atom_of(i) /= 0) full(atomset(i)) = atomset(atom_of(i))
      end do
   end function

   function full_value(value_of, atomset) result(full)
   ! A value per included atom (the kind of a unit), at its full index
      integer(IK), dimension(:), intent(in) :: value_of, atomset
      integer(IK), dimension(pair%n_padding) :: full

      full = 0
      full(atomset) = value_of
   end function

end subroutine

subroutine candidate_units(adjcs, partner, axis, kind, n_hidden)
! The two-ended units of adjcs (stereo_tags::stereo_units: double bonds,
! cumulenes, hindered axes), or none without usebondtype_flag
   type(adjc_t), dimension(:), intent(in) :: adjcs
   integer(IK), dimension(:), allocatable, intent(out) :: partner, axis, kind
   integer(IK), dimension(:), intent(in), optional :: n_hidden

   if (usebondtype_flag) then
      call stereo_units(adjcs, partner, axis, kind, n_hidden)
   else
      allocate (partner(size(adjcs)), axis(size(adjcs)), kind(size(adjcs)))
      partner = 0
      axis = 0
      kind = 0
   end if
end subroutine

subroutine tag_pair_graphs(pair, adjcs1, adjcs2, stereo)
! Stereo tags (tetrahedral and polyhedral centers and, with
! usebondtype_flag, units) of the included atoms for the bond graphs
! adjcs1 and adjcs2 of pair: its own
! graphs, or graphs edited to agree with each other
! (alignment_isomer::refine_isomer_records), where the atoms whose bonds
! were edited get no tag (see stereo_tags::compute_stereo_tags)
   type(molpair_t), intent(in) :: pair
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(stereo_t), intent(out) :: stereo

   call candidate_units(adjcs1, stereo%partner1, stereo%axis1, stereo%kind1, pair%n_hidden1)
   call candidate_units(adjcs2, stereo%partner2, stereo%axis2, stereo%kind2, pair%n_hidden2)
   call compute_stereo_tags(adjcs1, pair%coords1, stereo, 1_IK, pair%adjcs1, pair%n_hidden1)
   call compute_stereo_tags(adjcs2, pair%coords2, stereo, 2_IK, pair%adjcs2, pair%n_hidden2)
end subroutine

subroutine check_atom_order(pair, error_code)
! Without remapping the input atom order is kept, so the same atoms must be
! included in both molecules, with the same types (the isomer check
! guarantees that both atom sets have the same size). Fails with
! ERROR_ATOM_TYPE_MISMATCH otherwise.
   type(molpair_t), intent(in) :: pair
   integer(IK), intent(out) :: error_code

   error_code = SUCCESS

   if (any(pair%atomset1 /= pair%atomset2)) then
      error_code = ERROR_ATOM_TYPE_MISMATCH
      return
   end if
   if (any(pair%atomtypes%itemdir1 /= pair%atomtypes%itemdir2)) then
      error_code = ERROR_ATOM_TYPE_MISMATCH
      return
   end if
end subroutine

subroutine superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)
! Superpose molecule 2 onto molecule 1 under mapping1. With align_flag,
! rotquat is the rotation that minimises the RMSD of the weighted
! coordinates, and full_coords2r the full coordinates of molecule 2 rotated
! by it about center1; without it, rotquat is IDENTITY_QUATERNION and
! full_coords2r is full_coords2 as it is. rmsd is the weighted RMSD of the
! included atoms in that frame.
   type(molpair_t), intent(in) :: pair
   integer(IK), dimension(:), intent(in) :: mapping1
   real(RK), intent(out) :: rotquat(4)
   real(RK), dimension(:,:), allocatable, intent(out) :: full_coords2r
   real(RK), intent(out) :: rmsd
   ! Local variables
   real(RK), dimension(:,:), allocatable :: coords2r

   if (align_flag) then
      rotquat = least_rotquat(mapping1, pair%wcoords1, pair%wcoords2)
      full_coords2r = rotated_coords(pair%full_coords2, rotquat, pair%center1)
      coords2r = rotated_coords(pair%coords2, rotquat, pair%center1)
   else
      rotquat = IDENTITY_QUATERNION
      full_coords2r = pair%full_coords2
      coords2r = pair%coords2
   end if

   rmsd = sqrt(sqdistmean(mapping1, pair%weights1, pair%coords1, coords2r))
end subroutine

subroutine repair_pair_mapping(pair, mapping1, n_left)
! Search the symmetries of molecule 1 (stereo_repair) for the mapping with
! the adjacency difference of mapping1 (included atoms) that inverts the
! fewest centers and then has the lowest RMSD, in the frame where molecule
! 2 is superposed under mapping1 (as molecule 2 is placed without
! align_flag). With align_flag it only runs when mapping1 inverts a center
! (a result that did not come from a stereo search); without align_flag it
! re-pairs every result, with or without stereo tags (then on the RMSD
! only), since the searches that produced it did not optimize the pairing
! in that frame. n_left is the number of centers left inverted (0 without
! stereo tags). Nothing to do for pairs without bond graphs.
   type(molpair_t), intent(in) :: pair
   integer(IK), dimension(:), intent(inout) :: mapping1
   integer(IK), intent(out), optional :: n_left
   ! Local variables
   real(RK) :: fit_rotquat(4)
   real(RK), dimension(:,:), allocatable :: fit_coords2
   type(stereo_t) :: stereo
   integer(IK) :: n_fixed, n_unfixed

   n_unfixed = 0
   if (present(n_left)) n_left = 0
   if (.not. allocated(pair%adjcs1)) return
   if (.not. allocated(pair%stereo%tags1) .and. align_flag) return

   if (allocated(pair%stereo%tags1)) then
      stereo = pair%stereo
   else
      call empty_stereo(size(mapping1), stereo)
   end if

   if (align_flag) then
      fit_rotquat = least_rotquat(mapping1, pair%wcoords1, pair%wcoords2)
      fit_coords2 = rotated_coords(pair%coords2, fit_rotquat, pair%center1)
   else
      fit_coords2 = pair%coords2
   end if

   call repair_by_symmetry(pair%atomtypes%itemdir1, pair%adjcs1, pair%adjcs2, stereo, &
         pair%coords1, fit_coords2, mapping1, n_fixed, n_unfixed, weights=pair%weights1, &
         always=.not. align_flag)

   if (present(n_left)) n_left = n_unfixed
end subroutine

subroutine complete_pair_mapping(pair, mapping1, full_coords2r, full_mapping1)
! Full permutation of all (padded) atoms from the mapping of the included
! atoms, pairing the excluded atoms in the frame of full_coords2r (see
! molecule::complete_mapping). When the pair has stereo tags of all atoms
! (keepstereo_flag with excluded atoms), the centers and E/Z units that the
! pairing of the excluded atoms inverts are repaired by a search over the symmetries of
! molecule 1 that keep the images of the included atoms (stereo_repair);
! the RMSD covers the included atoms only, so it does not change. A center
! with a single excluded neighbour is kept by the search itself (see
! set_stereo_tags), so only centers whose configurations genuinely differ
! are left inverted.
   type(molpair_t), intent(in) :: pair
   integer(IK), dimension(:), intent(in) :: mapping1
   real(RK), dimension(:,:), intent(in) :: full_coords2r
   integer(IK), dimension(:), allocatable, intent(out) :: full_mapping1
   ! Local variables
   integer(IK) :: n_fixed, n_unfixed
   logical(LK), dimension(:), allocatable :: fixed

   call complete_mapping(pair%atomset1, pair%atomset2, mapping1, pair%atoms1, pair%atoms2, &
         pair%n_atom1, pair%n_atom2, pair%bonds1, pair%bonds2, pair%full_coords1, full_coords2r, &
         full_mapping1)

   if (allocated(pair%full_stereo%tags1)) then
      allocate (fixed(size(full_mapping1)))
      fixed = .FALSE.
      fixed(pair%atomset1) = .TRUE.
      call repair_by_symmetry(pair%atoms1%elnum, pair%full_adjcs1, pair%full_adjcs2, &
            pair%full_stereo, pair%full_coords1, full_coords2r, full_mapping1, n_fixed, n_unfixed, fixed)
   end if
end subroutine

subroutine stop_on_pair_error(pair, error_code)
! For the programs: stop with a message when error_code is one of the errors
! of prepare_atom_pair, prepare_bonded_pair and check_atom_order, and
! return when it is SUCCESS
   type(molpair_t), intent(in) :: pair
   integer(IK), intent(in) :: error_code

   if (error_code == SUCCESS) then
      return
   else if (error_code == ERROR_NO_COMPARED_ATOMS) then
      if (size(pair%atomset1) == 0) then
         write (error_unit, '(A)') 'First molecule has no atoms to compare (only dummy atoms, or hydrogens with -heavy)'
      else
         write (error_unit, '(A)') 'Second molecule has no atoms to compare (only dummy atoms, or hydrogens with -heavy)'
      end if
   else if (error_code == ERROR_NOT_ISOMERS) then
      write (error_unit, '(A)') 'These molecules are not isomers'
   else if (error_code == ERROR_UNDEFINED_BOND_TYPE) then
      write (error_unit, '(A)') 'Bonds of undefined type cannot be compared (see -usebondtype)'
   else if (error_code == ERROR_INVALID_BOND_TYPE) then
      write (error_unit, '(A)') 'Invalid bond type between compared atoms'
   else if (error_code == ERROR_TOO_MANY_FRAGMENTS) then
      if (pair%n_frag1 > pair%max_frags) then
         write (error_unit, '(A,1X,I0,1X,A,1X,I0,A)') 'First molecule has', pair%n_frag1, &
               'fragments, more than the maximum of', pair%max_frags, ' (see -maxfrags)'
      else
         write (error_unit, '(A,1X,I0,1X,A,1X,I0,A)') 'Second molecule has', pair%n_frag2, &
               'fragments, more than the maximum of', pair%max_frags, ' (see -maxfrags)'
      end if
   else if (error_code == ERROR_ATOM_TYPE_MISMATCH) then
      write (error_unit, '(A)') 'Atoms do not match'
   else
      error stop 'stop_on_pair_error: unexpected error code'
   end if
   stop
end subroutine

end module
