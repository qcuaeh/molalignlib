module clib_conformsd
   use parameters
   use str_utils
   use molecule
   use adjacency
   use euclidean
   use chemdata
   use permutation
   use assorting
   use registry
   use alignment_conformer
   use cbind_utils
   use flags
   use error_codes
   use pair_setup
   implicit none

contains

subroutine confo_rmsd(                                              &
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
      bind(C, name="confo_rmsd")
! C-callable symmetry-corrected RMSD between conformers (see the conformsd
! program).
!
! Inputs, as flat C arrays:
!   c_atom_data1/2 : packed atom data, length c_n_atom*2:
!                    [elnum0, label0, elnum1, label1, ...]
!                    elnum is an atomic number in 1..n_elem (there is no
!                    dummy element: leave dummy atoms out).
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
!                    are compared literally, as labels, and never
!                    interpreted. Ignored when c_rebond_flag is true
!                    (perceived bonds are untyped).
!   c_keepstereo_flag: keep the handedness of the sp3 centers (see
!                    stereo_tags): the assignment search prefers mappings
!                    that invert no center, e.g. that never exchange two
!                    hydrogens of a methyl or methylene group in a way that
!                    an interpolation between the structures could only
!                    follow through a planar geometry (assignment_stereo).
!                    The few centers the search cannot resolve, and the
!                    hydrogens paired after the search with c_heavy_flag,
!                    are repaired afterwards (pair_setup). With
!                    c_align_flag the records are ranked by the number of
!                    centers inverted, then by RMSD. Only used with
!                    c_remap_flag. Incompatible with c_prune_flag.
!   c_prune_flag   : branch-and-bound pruning of the assignment search of
!                    each orientation (assignment_pruned). Off by default.
!                    Incompatible with c_keepstereo_flag.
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
!   molecule 1 and carry the extra atoms of molecule 2. The sizes can only
!   differ when c_heavy_flag is true.
!   Atoms excluded from the comparison (hydrogens with c_heavy_flag) are
!   paired afterwards: bonded to the image of their heavy neighbour first,
!   then by distance, then with padding atoms.
!
! c_error_code values:
! See error_codes.f90 and molalign.h. This function can return MOLALIGN_SUCCESS,
! MOLALIGN_ERROR_INVALID_BOUND (c_min_freq, c_max_trials, c_max_frags
! or c_max_records less than 1), MOLALIGN_ERROR_INCOMPATIBLE_OPTIONS
! (c_keepstereo_flag with c_prune_flag), MOLALIGN_ERROR_INVALID_ATOMIC_NUMBER,
! MOLALIGN_ERROR_NOT_ISOMERS, MOLALIGN_ERROR_INVALID_BOND_TYPE (a code
! outside 1..MAX_BOND_TYPE) and MOLALIGN_ERROR_UNDEFINED_BOND_TYPE (a
! bond of undefined type, UNDEFINED_BOND_TYPE) (both only with
! c_usebondtype_flag), MOLALIGN_ERROR_TOO_MANY_FRAGMENTS,
! MOLALIGN_ERROR_ATOM_TYPE_MISMATCH and MOLALIGN_ERROR_BOND_MISMATCH (both
! only when c_remap_flag is false), and MOLALIGN_ERROR_NOT_CONFORMERS
! (only when c_remap_flag is true; passed through from the conformer
! assignment routines).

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

   c_error_code = MOLALIGN_SUCCESS
   c_n_record = 0

   ! Validate the count parameters before touching any output array
   if (c_min_freq < 1 .or. c_max_trials < 1 .or. c_max_frags < 1 .or. c_max_records < 1) then
      c_error_code = MOLALIGN_ERROR_INVALID_BOUND
      return
   end if

   ! The stereo search has no branch-and-bound version
   if (c_keepstereo_flag .and. c_prune_flag) then
      c_error_code = MOLALIGN_ERROR_INCOMPATIBLE_OPTIONS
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
   ! (returns MOLALIGN_ERROR_INVALID_ATOMIC_NUMBER for out-of-range elnums)
   call build_atoms(c_n_atom1, c_atom_data1, c_coords1, atoms1, c_error_code)
   if (c_error_code /= MOLALIGN_SUCCESS) return
   call build_atoms(c_n_atom2, c_atom_data2, c_coords2, atoms2, c_error_code)
   if (c_error_code /= MOLALIGN_SUCCESS) return
   call build_bonds(c_n_bond1, c_bond_data1, bonds1)
   call build_bonds(c_n_bond2, c_bond_data2, bonds2)

   ! Pad the smaller molecule, select the included atoms, collect their atom
   ! types and build their bond graphs (perceived from geometry with
   ! rebond_flag). Returns MOLALIGN_ERROR_NOT_ISOMERS, then, with
   ! usebondtype_flag, MOLALIGN_ERROR_UNDEFINED_BOND_TYPE or
   ! MOLALIGN_ERROR_INVALID_BOND_TYPE, then MOLALIGN_ERROR_TOO_MANY_FRAGMENTS.
   ! From here on the comparison works on the included atoms only, in the
   ! compact numbering of mapping1 (see pair_setup::molpair_t);
   ! complete_pair_mapping turns mapping1 into full_mapping1 over all
   ! (padded) atoms, which is what the caller receives.
   ! With keepstereo_flag (and remap_flag) the pair also gets the stereo tags
   ! of both molecules.
   call prepare_bonded_pair(atoms1, atoms2, bonds1, bonds2, c_max_frags, pair, c_error_code)
   if (c_error_code /= MOLALIGN_SUCCESS) return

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
         if (c_error_code /= MOLALIGN_SUCCESS) return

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
         if (c_error_code /= MOLALIGN_SUCCESS) return
         call repair_pair_mapping(pair, mapping1)

         ! Unaligned: molecule 2 is only transformed (mirrored or not)
         call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)
         call complete_pair_mapping(pair, mapping1, full_coords2r, full_mapping1)

         c_n_record = 1
         call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
               c_rmsd_list, c_mapping_list, c_transform_list)

      end if

   else

      ! Abort if atoms do not match (returns MOLALIGN_ERROR_ATOM_TYPE_MISMATCH)
      call check_atom_order(pair, c_error_code)
      if (c_error_code /= MOLALIGN_SUCCESS) return

      ! Maintain input atom order, both among the included atoms and in the
      ! full (padded) permutation. Identity is meaningful here: it is the
      ! mapping being tested.
      call init_array(mapping1, size(pair%atomset1), identity)
      call init_array(full_mapping1, size(pair%atoms1), identity)

      ! Abort if bonds do not match
      if (adjacencydiff(mapping1, pair%adjcs1, pair%adjcs2) > 0) then
         c_error_code = MOLALIGN_ERROR_BOND_MISMATCH
         return
      end if

      call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)

      c_n_record = 1
      call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
            c_rmsd_list, c_mapping_list, c_transform_list)

   end if

end subroutine confo_rmsd

end module clib_conformsd
