! MolAlignLib
! Copyright (C) 2025 José M. Vásquez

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

module molalignlib
! C-binding procedures of the library, declared in molalignlib.h:
!   molalignlib_atormsd    RMSD between atom clusters (see the atormsd program)
!   molalignlib_conformsd  symmetry-corrected RMSD between conformers (see the
!                          conformsd program)
! Their C names are fixed by bind(C, name=...), independently of the names of
! this module and its procedures.
!
! The modules that every procedure needs are used here. The others (mainly
! the search modules of each algorithm) are used inside the procedures that
! need them, which keeps their names out of the other procedures.
   use parameters
   use str_utils
   use molecule
   use euclidean
   use chemdata
   use permutation
   use assorting
   use registry
   use cbind_utils
   use flags
   use error_codes
   use pair_setup
   implicit none

contains

subroutine molalignlib_atormsd(                             &
      c_n_atom1,  c_atom_data1,  c_coords1,                            &
      c_n_atom2,  c_atom_data2,  c_coords2,                            &
      c_align_flag, c_remap_flag, c_heavy_flag, c_massweight_flag,         &
      c_mirror_flag, c_useatomlabel_flag,                               &
      c_printstats_flag, c_random_flag,                                   &
      c_prune_flag, c_prune_tol, c_min_freq, c_max_trials,         &
      c_max_records,                                                   &
      c_rmsd_list, c_mapping_list,                                       &
      c_transform_list, c_n_record, c_error_code)                  &
      bind(C, name="molalignlib_atormsd")
! C-callable RMSD between atom clusters (see the atormsd program).
!
! Inputs, as flat C arrays:
!   c_atom_data1/2 : packed atom data, length c_n_atom*2:
!                    [elnum0, label0, elnum1, label1, ...]
!                    elnum is an atomic number in 1..n_elem, or
!                    DUMMY_ELNUM (0) for a dummy atom, which is kept and
!                    paired afterwards but never compared.
!                    label = 0 means unlabelled.
!   c_coords1/2    : XYZ coordinates, row-major (c_n_atom x 3), length c_n_atom*3
!   c_prune_tol    : pruning tolerance (only used, and required, when
!                    c_prune_flag is true; no default)
!   c_min_freq, c_max_trials : convergence frequency and maximum number of
!                    random orientations of the search (>= 1).
!
! Multiple ranked candidate solutions:
!   c_max_records (>= 1) requests up to that many ranked candidate solutions.
!   Records beyond the first are only ever produced when both c_align_flag and
!   c_remap_flag are true (the optimize_mapping_atoms search); in every
!   other case exactly one record is written regardless of c_max_records.
!   c_n_record reports how many were actually written; only the first
!   c_n_record entries of c_rmsd_list, c_mapping_list, and
!   c_transform_list are meaningful. All output arrays are flattened and
!   must be allocated by the caller with at least c_max_records elements per
!   record (n_padding for c_mapping_list, 16 for c_transform_list).
!
! Transforms:
!   Each c_transform_list record is a row-major 4x4 homogeneous matrix that
!   maps the input coordinates of molecule 2 onto molecule 1. It includes the
!   reflection when c_mirror_flag is true, also without alignment (then it is
!   just the reflection; otherwise the identity).
!
! Atom permutations and padding:
!   n_padding = max(c_n_atom1, c_n_atom2). The smaller cluster is padded with
!   dummy atoms appended after its real atoms, so each record is a true
!   permutation of 0..n_padding-1. Entry j (0-based) is the atom of cluster 2
!   that goes on line j of cluster 1. Values >= c_n_atom2 denote padding
!   atoms of cluster 2; entries j >= c_n_atom1 carry the extra atoms of
!   cluster 2. The sizes differ when the clusters have different numbers of
!   dummy atoms, or of hydrogens with c_heavy_flag. Padding atoms are dummy
!   atoms (element number 0) at placeholder coordinates.
!   Excluded atoms (dummy atoms, and hydrogens with c_heavy_flag) are paired
!   afterwards with the nearest remaining atom of the same element, then
!   with padding atoms. They follow the alignment but do not count in the
!   RMSD.
!
! c_error_code values:
! See error_codes.f90 and molalignlib.h. This function can return SUCCESS,
! ERROR_INVALID_BOUND (c_min_freq, c_max_trials or c_max_records
! less than 1), ERROR_INVALID_ATOMIC_NUMBER, ERROR_NO_COMPARED_ATOMS
! (a cluster with only dummy atoms, or only hydrogen and dummy atoms with
! c_heavy_flag), ERROR_NOT_ISOMERS,
! ERROR_ATOM_TYPE_MISMATCH (only when c_remap_flag is false) and
! ERROR_ASSIGNMENT_FAILED (only when c_remap_flag is true;
! passed through from assign_atoms_pruned).

   use pruning_atoms
   use alignment_atoms

   ! Molecule 1
   integer(IK), intent(in), value :: c_n_atom1
   integer(IK), dimension(c_n_atom1*2), intent(in) :: c_atom_data1
   real(RK),    dimension(c_n_atom1*3), intent(in) :: c_coords1

   ! Molecule 2
   integer(IK), intent(in), value :: c_n_atom2
   integer(IK), dimension(c_n_atom2*2), intent(in) :: c_atom_data2
   real(RK),    dimension(c_n_atom2*3), intent(in) :: c_coords2

   ! Flags
   logical(LK), intent(in), value :: c_align_flag, c_remap_flag, c_heavy_flag, c_massweight_flag
   logical(LK), intent(in), value :: c_mirror_flag, c_useatomlabel_flag
   logical(LK), intent(in), value :: c_printstats_flag, c_random_flag
   logical(LK), intent(in), value :: c_prune_flag
   real(RK),    intent(in), value :: c_prune_tol
   integer(IK), intent(in), value :: c_min_freq, c_max_trials

   ! Requested number of ranked records
   integer(IK), intent(in), value :: c_max_records

   ! Outputs
   real(RK),    dimension(*), intent(out) :: c_rmsd_list
   integer(IK), dimension(*), intent(out) :: c_mapping_list
   real(RK),    dimension(*), intent(out) :: c_transform_list
   integer(IK),                intent(out) :: c_n_record
   integer(IK),                intent(out) :: c_error_code

   ! Local variables
   type(atom_t), dimension(:), allocatable :: atoms1, atoms2
   type(bond_t), dimension(0) :: no_bonds   ! clusters have no bonds
   type(bool_matrix), dimension(:), allocatable :: prunes
   type(molpair_t)   :: pair
   type(register_t)  :: register
   real(RK) :: rmsd, rotquat(4)
   real(RK), dimension(:,:), allocatable :: full_coords2r
   integer(IK), dimension(:), allocatable :: mapping1, full_mapping1
   integer(IK) :: max_records
   integer(IK) :: i

   c_error_code = SUCCESS
   c_n_record = 0

   ! Validate the count parameters before touching any output array
   if (c_min_freq < 1 .or. c_max_trials < 1 .or. c_max_records < 1) then
      c_error_code = ERROR_INVALID_BOUND
      return
   end if

   ! Requested record count
   max_records = c_max_records

   ! Initialise all requested transform slots to identity so that, even on
   ! an early error return, every slot the caller allocated is well-defined.
   do i = 1, max_records
      call set_identity_transform(c_transform_list((i-1)*16+1:i*16))
   end do

   ! Set options
   align_flag     = c_align_flag
   remap_flag     = c_remap_flag
   heavy_flag     = c_heavy_flag
   massweight_flag      = c_massweight_flag
   mirror_flag    = c_mirror_flag
   useatomlabel_flag = c_useatomlabel_flag
   random_flag    = c_random_flag
   printstats_flag    = c_printstats_flag

   if (c_prune_flag) then
      prune_procedure => prune_rd
      prune_tol = c_prune_tol
   else
      prune_procedure => prune_none
   end if

   ! Build atom_t arrays from packed C arrays
   ! (returns ERROR_INVALID_ATOMIC_NUMBER for out-of-range elnums)
   call build_atoms(c_n_atom1, c_atom_data1, c_coords1, atoms1, c_error_code)
   if (c_error_code /= SUCCESS) return
   call build_atoms(c_n_atom2, c_atom_data2, c_coords2, atoms2, c_error_code)
   if (c_error_code /= SUCCESS) return

   ! Pad the smaller cluster, select the included atoms and collect their
   ! atom types (returns ERROR_NO_COMPARED_ATOMS, then ERROR_NOT_ISOMERS).
   ! Dummy atoms are never included. From here on the
   ! comparison works on the included atoms only, in the compact numbering
   ! of mapping1 (see pair_setup::molpair_t); complete_pair_mapping turns
   ! mapping1 into full_mapping1 over all (padded) atoms, which is what the
   ! caller receives.
   call prepare_atom_pair(atoms1, atoms2, no_bonds, no_bonds, pair, c_error_code)
   if (c_error_code /= SUCCESS) return

   if (remap_flag) then

      call prune_procedure(pair%atomtypes, pair%coords1, pair%coords2, prunes)

      if (align_flag) then

         call allocate_register(register, max_records)
         call optimize_mapping_atoms(pair%atomtypes, prunes, &
               pair%wcoords1, pair%wcoords2, c_min_freq, c_max_trials, register, c_error_code)
         if (c_error_code /= SUCCESS) return

         if (printstats_flag) call print_records(register)

         c_n_record = register%n_record
         do i = 1, register%n_record
            mapping1 = register%records(i)%mapping1
            call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)

            ! Pair the excluded atoms in the aligned frame
            call complete_pair_mapping(pair, mapping1, full_coords2r, full_mapping1)

            call store_c_record(pair, i, rmsd, rotquat, full_mapping1, &
                  c_rmsd_list, c_mapping_list, c_transform_list)
         end do

      else

         allocate (mapping1(size(pair%atomset1)))
         call assign_atoms_pruned(pair%atomtypes, pair%wcoords1, pair%wcoords2, prunes, &
               mapping1, c_error_code)
         if (c_error_code /= SUCCESS) return

         ! Unaligned: molecule 2 is only transformed (mirrored or not)
         call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)
         call complete_pair_mapping(pair, mapping1, full_coords2r, full_mapping1)

         c_n_record = 1
         call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
               c_rmsd_list, c_mapping_list, c_transform_list)

      end if

   else

      ! Abort if atoms do not match (returns ERROR_ATOM_TYPE_MISMATCH)
      call check_atom_order(pair, c_error_code)
      if (c_error_code /= SUCCESS) return

      ! Maintain input atom order, both among the included atoms and in the
      ! full (padded) permutation
      call init_array(mapping1, size(pair%atomset1), identity)
      call init_array(full_mapping1, size(pair%atoms1), identity)

      call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)

      c_n_record = 1
      call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
            c_rmsd_list, c_mapping_list, c_transform_list)

   end if

end subroutine molalignlib_atormsd

subroutine molalignlib_conformsd(                                   &
      c_n_atom1,  c_atom_data1,  c_coords1,                                    &
      c_n_bond1,  c_bond_data1,                                                  &
      c_n_atom2,  c_atom_data2,  c_coords2,                                    &
      c_n_bond2,  c_bond_data2,                                                  &
      c_align_flag, c_remap_flag, c_heavy_flag, c_massweight_flag,                &
      c_mirror_flag, c_useatomlabel_flag, c_rebond_flag, c_bond_tol,           &
      c_usebondtype_flag, c_keepstereo_flag, c_prune_flag,                     &
      c_printstats_flag, c_printassigntree_flag, c_random_flag,                      &
      c_min_freq, c_max_trials, c_max_frags,                              &
      c_max_records,                                                          &
      c_rmsd_list, c_mapping_list,                                              &
      c_transform_list, c_n_record, c_error_code)                         &
      bind(C, name="molalignlib_conformsd")
! C-callable symmetry-corrected RMSD between conformers (see the conformsd
! program).
!
! Inputs, as flat C arrays:
!   c_atom_data1/2 : packed atom data, length c_n_atom*2:
!                    [elnum0, label0, elnum1, label1, ...]
!                    elnum is an atomic number in 1..n_elem, or
!                    DUMMY_ELNUM (0) for a dummy atom, which is kept and
!                    paired afterwards but never compared.
!                    label = 0 means unlabelled.
!   c_coords1/2    : XYZ coordinates, row-major (c_n_atom x 3), length c_n_atom*3
!   c_n_bond1/2   : number of bonds (may be 0 when c_rebond_flag is true, i.e. derive from geometry)
!   c_bond_data1/2 : flat bond array, length c_n_bond*3, layout: [atom1, atom2, type, ...]
!                    (1-based atom indices as in the original file; type
!                    is the code of a bond type label, see bond_types.f90,
!                    or UNDEFINED_BOND_TYPE (1446) for a bond of undefined
!                    type. Without c_usebondtype_flag the type is not used,
!                    and any value is accepted)
!   c_bond_tol     : bond detection tolerance (only used, and required, when
!                    c_rebond_flag is true; no default)
!   c_usebondtype_flag: use the bond types in the HNA refinement. Types
!                    are compared literally, as labels; only
!                    c_keepstereo_flag gives a meaning to 2, am and ax.
!                    Ignored when c_rebond_flag is true (perceived bonds
!                    are untyped).
!   c_keepstereo_flag: keep the configuration of the stereo elements (see
!                    stereo_tags): the assignment search prefers mappings
!                    that change none. The handedness of sp3 centers is
!                    kept, e.g. two hydrogens of a methyl or methylene group
!                    are never exchanged in a way that an interpolation
!                    between the structures could only follow through a
!                    planar geometry; so is the ligand
!                    arrangement of polyhedral centers (square planar,
!                    seesaw, trigonal bipyramidal, square pyramidal,
!                    octahedral, trigonal prismatic: cis/trans, fac/mer);
!                    and with c_usebondtype_flag the E/Z configuration of
!                    double bonds (bond types 2 and am) and cumulenes and
!                    the sense of chiral axes (allenes, and single bonds
!                    labelled ax) are kept the same way (the tree is built
!                    with nesting and the searches check the elements
!                    along the path; see assignment_tree).
!                    The atoms paired after the search (dummy atoms, and
!                    hydrogens with c_heavy_flag) are kept by a search
!                    over the symmetries of the first
!                    molecule (pair_setup, stereo_repair). With
!                    c_align_flag the records are ranked by the number of
!                    elements changed, then by RMSD. Only used with
!                    c_remap_flag. Can be combined with c_prune_flag.
!                    Without c_align_flag the result is re-paired by that
!                    search in the frame where its RMSD is computed, with
!                    or without c_keepstereo_flag.
!   c_prune_flag   : branch-and-bound pruning of the assignment search of
!                    each orientation (assignment_pruned). Off by default.
!   c_min_freq, c_max_trials : convergence frequency and maximum number of
!                    random orientations of the stochastic search (>= 1).
!   c_max_frags    : maximum number of molecular fragments (connected
!                    components of the bond graph of the included atoms)
!                    allowed in each molecule (>= 1; 1 by default in the
!                    program and the Python wrapper). An atom without bonds
!                    is a fragment of its own.
!
! Multiple ranked candidate solutions:
!   c_max_records (>= 1) requests up to that many ranked candidate solutions.
!   Records beyond the first are only ever produced when both c_align_flag and
!   c_remap_flag are true (the optimize_mapping_conformer search); in every
!   other case exactly one record is written regardless of c_max_records.
!   c_n_record reports how many were actually written; only the first
!   c_n_record entries of c_rmsd_list, c_mapping_list, and
!   c_transform_list are meaningful. All output arrays are flattened and
!   must be allocated by the caller with at least c_max_records elements per
!   record (n_padding for c_mapping_list, 16 for c_transform_list).
!
! Transforms:
!   Each c_transform_list record is a row-major 4x4 homogeneous matrix that
!   maps the input coordinates of molecule 2 onto molecule 1. It includes the
!   reflection when c_mirror_flag is true, also without alignment (then it is
!   just the reflection; otherwise the identity).
!
! Atom permutations and padding:
!   n_padding = max(c_n_atom1, c_n_atom2). The smaller molecule is padded with
!   dummy atoms appended after its real atoms, so each record is a true
!   permutation of 0..n_padding-1. Entry j (0-based) is the atom of molecule 2
!   that goes on line j of molecule 1. Values >= c_n_atom2 denote padding
!   atoms of molecule 2; entries j >= c_n_atom1 are padding lines of
!   molecule 1 and carry the extra atoms of molecule 2. The sizes differ
!   when the molecules have different numbers of dummy atoms, or of
!   hydrogens with c_heavy_flag. Padding atoms are dummy atoms (element
!   number 0) at placeholder coordinates.
!   Atoms excluded from the comparison (dummy atoms, and hydrogens with
!   c_heavy_flag) are paired afterwards: bonded to the image of their heavy
!   neighbour first, then by distance, then with padding atoms. They follow
!   the alignment but do not count in the RMSD. With c_rebond_flag the
!   bonds of dummy atoms are kept from the input, since geometry gives
!   them none.
!
! c_error_code values:
! See error_codes.f90 and molalignlib.h. This function can return SUCCESS,
! ERROR_INVALID_BOUND (c_min_freq, c_max_trials, c_max_frags
! or c_max_records less than 1), ERROR_INVALID_ATOMIC_NUMBER,
! ERROR_NO_COMPARED_ATOMS (a molecule with only dummy atoms, or only
! hydrogen and dummy atoms with c_heavy_flag),
! ERROR_NOT_ISOMERS, ERROR_INVALID_BOND_TYPE (a code
! outside 1..MAX_BOND_TYPE) and ERROR_UNDEFINED_BOND_TYPE (a
! bond of undefined type, UNDEFINED_BOND_TYPE) (both only with
! c_usebondtype_flag), ERROR_TOO_MANY_FRAGMENTS,
! ERROR_ATOM_TYPE_MISMATCH and ERROR_BOND_MISMATCH (both
! only when c_remap_flag is false), and ERROR_NOT_CONFORMERS
! (only when c_remap_flag is true; passed through from the conformer
! assignment routines).

   use adjacency
   use alignment_conformer

   ! Molecule 1
   integer(IK), intent(in), value :: c_n_atom1
   integer(IK), dimension(c_n_atom1*2), intent(in) :: c_atom_data1
   real(RK),    dimension(c_n_atom1*3), intent(in) :: c_coords1
   integer(IK), intent(in), value :: c_n_bond1
   integer(IK), dimension(c_n_bond1*3), intent(in) :: c_bond_data1

   ! Molecule 2
   integer(IK), intent(in), value :: c_n_atom2
   integer(IK), dimension(c_n_atom2*2), intent(in) :: c_atom_data2
   real(RK),    dimension(c_n_atom2*3), intent(in) :: c_coords2
   integer(IK), intent(in), value :: c_n_bond2
   integer(IK), dimension(c_n_bond2*3), intent(in) :: c_bond_data2

   ! Flags
   logical(LK), intent(in), value :: c_align_flag, c_remap_flag, c_heavy_flag, c_massweight_flag
   logical(LK), intent(in), value :: c_mirror_flag, c_useatomlabel_flag, c_rebond_flag
   real(RK),    intent(in), value :: c_bond_tol
   logical(LK), intent(in), value :: c_usebondtype_flag, c_keepstereo_flag, c_prune_flag
   logical(LK), intent(in), value :: c_printstats_flag, c_printassigntree_flag, c_random_flag
   integer(IK), intent(in), value :: c_min_freq, c_max_trials, c_max_frags

   ! Requested number of ranked records
   integer(IK), intent(in), value :: c_max_records

   ! Outputs
   real(RK),    dimension(*), intent(out) :: c_rmsd_list
   integer(IK), dimension(*), intent(out) :: c_mapping_list
   real(RK),    dimension(*), intent(out) :: c_transform_list
   integer(IK),                intent(out) :: c_n_record
   integer(IK),                intent(out) :: c_error_code

   ! Local variables
   type(atom_t), dimension(:), allocatable :: atoms1, atoms2
   type(bond_t), dimension(:), allocatable :: bonds1, bonds2
   type(molpair_t)   :: pair
   type(register_t)  :: register
   real(RK) :: rmsd, rotquat(4)
   real(RK), dimension(:,:), allocatable :: full_coords2r
   integer(IK), dimension(:), allocatable :: mapping1, full_mapping1
   integer(IK) :: max_records
   integer(IK) :: i

   c_error_code = SUCCESS
   c_n_record = 0

   ! Validate the count parameters before touching any output array
   if (c_min_freq < 1 .or. c_max_trials < 1 .or. c_max_frags < 1 .or. c_max_records < 1) then
      c_error_code = ERROR_INVALID_BOUND
      return
   end if

   ! Requested record count
   max_records = c_max_records

   ! Initialise all requested transform slots to identity so that, even on
   ! an early error return, every slot the caller allocated is well-defined.
   do i = 1, max_records
      call set_identity_transform(c_transform_list((i-1)*16+1:i*16))
   end do

   ! Set options
   align_flag       = c_align_flag
   remap_flag       = c_remap_flag
   heavy_flag       = c_heavy_flag
   massweight_flag        = c_massweight_flag
   mirror_flag      = c_mirror_flag
   useatomlabel_flag   = c_useatomlabel_flag
   rebond_flag      = c_rebond_flag
   bond_tol         = c_bond_tol
   usebondtype_flag    = c_usebondtype_flag .and. .not. c_rebond_flag
   keepstereo_flag     = c_keepstereo_flag
   prune_flag          = c_prune_flag
   random_flag      = c_random_flag
   printstats_flag      = c_printstats_flag
   printassigntree_flag = c_printassigntree_flag

   ! Build atom_t and bond_t arrays from flat C arrays
   ! (returns ERROR_INVALID_ATOMIC_NUMBER for out-of-range elnums)
   call build_atoms(c_n_atom1, c_atom_data1, c_coords1, atoms1, c_error_code)
   if (c_error_code /= SUCCESS) return
   call build_atoms(c_n_atom2, c_atom_data2, c_coords2, atoms2, c_error_code)
   if (c_error_code /= SUCCESS) return
   call build_bonds(c_n_bond1, c_bond_data1, bonds1)
   call build_bonds(c_n_bond2, c_bond_data2, bonds2)

   ! Pad the smaller molecule, select the included atoms, collect their atom
   ! types and build their bond graphs (perceived from geometry with
   ! rebond_flag; dummy atoms keep their input bonds). Dummy atoms are never
   ! included. Returns ERROR_NO_COMPARED_ATOMS, then ERROR_NOT_ISOMERS, then,
   ! with usebondtype_flag, ERROR_UNDEFINED_BOND_TYPE or
   ! ERROR_INVALID_BOND_TYPE, then ERROR_TOO_MANY_FRAGMENTS.
   ! From here on the comparison works on the included atoms only, in the
   ! compact numbering of mapping1 (see pair_setup::molpair_t);
   ! complete_pair_mapping turns mapping1 into full_mapping1 over all
   ! (padded) atoms, which is what the caller receives.
   ! With keepstereo_flag (and remap_flag) the pair also gets the stereo tags
   ! of both molecules.
   call prepare_bonded_pair(atoms1, atoms2, bonds1, bonds2, c_max_frags, pair, c_error_code)
   if (c_error_code /= SUCCESS) return

   if (remap_flag) then

      if (align_flag) then

         call allocate_register(register, max_records)
         if (keepstereo_flag) then
            call optimize_mapping_conformer(pair%adjcs1, pair%adjcs2, pair%atomtypes, &
                  pair%wcoords1, pair%wcoords2, c_min_freq, c_max_trials, register, c_error_code, &
                  pair%stereo)
         else
            call optimize_mapping_conformer(pair%adjcs1, pair%adjcs2, pair%atomtypes, &
                  pair%wcoords1, pair%wcoords2, c_min_freq, c_max_trials, register, c_error_code)
         end if
         if (c_error_code /= SUCCESS) return

         if (printstats_flag) call print_records(register)

         c_n_record = register%n_record
         do i = 1, register%n_record
            mapping1 = register%records(i)%mapping1
            call repair_pair_mapping(pair, mapping1)
            call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)

            ! Pair the excluded atoms in the aligned frame
            call complete_pair_mapping(pair, mapping1, full_coords2r, full_mapping1)

            call store_c_record(pair, i, rmsd, rotquat, full_mapping1, &
                  c_rmsd_list, c_mapping_list, c_transform_list)
         end do

      else

         if (keepstereo_flag) then
            call assign_mapping_conformer(pair%adjcs1, pair%adjcs2, pair%atomtypes, &
                  pair%wcoords1, pair%wcoords2, mapping1, c_error_code, pair%stereo)
         else
            call assign_mapping_conformer(pair%adjcs1, pair%adjcs2, pair%atomtypes, &
                  pair%wcoords1, pair%wcoords2, mapping1, c_error_code)
         end if
         if (c_error_code /= SUCCESS) return
         call repair_pair_mapping(pair, mapping1)

         ! Unaligned: molecule 2 is only transformed (mirrored or not)
         call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)
         call complete_pair_mapping(pair, mapping1, full_coords2r, full_mapping1)

         c_n_record = 1
         call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
               c_rmsd_list, c_mapping_list, c_transform_list)

      end if

   else

      ! Abort if atoms do not match (returns ERROR_ATOM_TYPE_MISMATCH)
      call check_atom_order(pair, c_error_code)
      if (c_error_code /= SUCCESS) return

      ! Maintain input atom order, both among the included atoms and in the
      ! full (padded) permutation. Identity is meaningful here: it is the
      ! mapping being tested.
      call init_array(mapping1, size(pair%atomset1), identity)
      call init_array(full_mapping1, size(pair%atoms1), identity)

      ! Abort if bonds do not match
      if (adjacencydiff(mapping1, pair%adjcs1, pair%adjcs2) > 0) then
         c_error_code = ERROR_BOND_MISMATCH
         return
      end if

      call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)

      c_n_record = 1
      call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
            c_rmsd_list, c_mapping_list, c_transform_list)

   end if

end subroutine molalignlib_conformsd

end module molalignlib
