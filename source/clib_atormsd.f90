module clib_atormsd
   use parameters
   use str_utils
   use molecule
   use euclidean
   use chemdata
   use permutation
   use assorting
   use pruning_atoms
   use registry
   use alignment_atoms
   use cbind_utils
   use flags
   use error_codes
   use pair_setup
   implicit none

contains

subroutine ato_rmsd(                                        &
      c_n_atoms1,  c_atom_data1,  c_coords1,                            &
      c_n_atoms2,  c_atom_data2,  c_coords2,                            &
      c_align_flag, c_remap_flag, c_heavy_flag, c_massweight_flag,         &
      c_mirror_flag, c_useatomlabel_flag,                               &
      c_printstats_flag, c_random_flag,                                   &
      c_prune_flag, c_prune_tol, c_min_freq, c_max_trials,         &
      c_max_records,                                                   &
      c_rmsd_list, c_mapping_list,                                       &
      c_transform_list, c_n_records, c_error_code)                  &
      bind(C, name="ato_rmsd")
! C-callable RMSD between atom clusters (see the atormsd program).
!
! Inputs, as flat C arrays:
!   c_atom_data1/2 : packed atom data, length c_n_atoms*2:
!                    [elnum0, label0, elnum1, label1, ...]
!                    elnum is an atomic number in 1..n_elems (there is no
!                    dummy element: leave dummy atoms out).
!                    label = 0 means unlabelled.
!   c_coords1/2    : XYZ coordinates, row-major (c_n_atoms x 3), length c_n_atoms*3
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
!   c_n_records reports how many were actually written; only the first
!   c_n_records entries of c_rmsd_list, c_mapping_list, and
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
!   n_padding = max(c_n_atoms1, c_n_atoms2). The smaller cluster is padded with
!   dummy atoms appended after its real atoms, so each record is a true
!   permutation of 0..n_padding-1. Entry j (0-based) is the atom of cluster 2
!   that goes on line j of cluster 1. Values >= c_n_atoms2 denote padding
!   atoms of cluster 2; entries j >= c_n_atoms1 carry the extra atoms of
!   cluster 2. The sizes can only differ when c_heavy_flag is true.
!   Excluded atoms (hydrogens with c_heavy_flag) are paired afterwards with
!   the nearest remaining atom of the same element, then with padding atoms.
!
! c_error_code values:
! See error_codes.f90 and molalign.h. This function can return MOLALIGN_SUCCESS,
! MOLALIGN_ERROR_INVALID_BOUND (c_min_freq, c_max_trials or c_max_records
! less than 1), MOLALIGN_ERROR_INVALID_ATOMIC_NUMBER, MOLALIGN_ERROR_NOT_ISOMERS,
! MOLALIGN_ERROR_ATOM_TYPE_MISMATCH (only when c_remap_flag is false) and
! MOLALIGN_ERROR_ASSIGNMENT_FAILED (only when c_remap_flag is true;
! passed through from assign_atoms_pruned).

   ! Molecule 1
   integer(IK), intent(in), value :: c_n_atoms1
   integer(IK), dimension(c_n_atoms1*2), intent(in) :: c_atom_data1
   real(RK),    dimension(c_n_atoms1*3), intent(in) :: c_coords1

   ! Molecule 2
   integer(IK), intent(in), value :: c_n_atoms2
   integer(IK), dimension(c_n_atoms2*2), intent(in) :: c_atom_data2
   real(RK),    dimension(c_n_atoms2*3), intent(in) :: c_coords2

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
   integer(IK),                intent(out) :: c_n_records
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

   c_error_code = MOLALIGN_SUCCESS
   c_n_records = 0

   ! Validate the count parameters before touching any output array
   if (c_min_freq < 1 .or. c_max_trials < 1 .or. c_max_records < 1) then
      c_error_code = MOLALIGN_ERROR_INVALID_BOUND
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
   ! (returns MOLALIGN_ERROR_INVALID_ATOMIC_NUMBER for out-of-range elnums)
   call build_atoms(c_n_atoms1, c_atom_data1, c_coords1, atoms1, c_error_code)
   if (c_error_code /= MOLALIGN_SUCCESS) return
   call build_atoms(c_n_atoms2, c_atom_data2, c_coords2, atoms2, c_error_code)
   if (c_error_code /= MOLALIGN_SUCCESS) return

   ! Pad the smaller cluster, select the included atoms and collect their
   ! atom types (returns MOLALIGN_ERROR_NOT_ISOMERS). From here on the
   ! comparison works on the included atoms only, in the compact numbering
   ! of mapping1 (see pair_setup::molpair_t); complete_pair_mapping turns
   ! mapping1 into full_mapping1 over all (padded) atoms, which is what the
   ! caller receives.
   call prepare_atom_pair(atoms1, atoms2, no_bonds, no_bonds, pair, c_error_code)
   if (c_error_code /= MOLALIGN_SUCCESS) return

   if (remap_flag) then

      call prune_procedure(pair%atomtypes, pair%coords1, pair%coords2, prunes)

      if (align_flag) then

         call allocate_register(register, max_records)
         call optimize_mapping_atoms(pair%atomtypes, prunes, &
               pair%wcoords1, pair%wcoords2, c_min_freq, c_max_trials, register, c_error_code)
         if (c_error_code /= MOLALIGN_SUCCESS) return

         if (printstats_flag) call print_records(register)

         c_n_records = register%n_records
         do i = 1, register%n_records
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
         if (c_error_code /= MOLALIGN_SUCCESS) return

         ! Unaligned: molecule 2 is only transformed (mirrored or not)
         call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)
         call complete_pair_mapping(pair, mapping1, full_coords2r, full_mapping1)

         c_n_records = 1
         call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
               c_rmsd_list, c_mapping_list, c_transform_list)

      end if

   else

      ! Abort if atoms do not match (returns MOLALIGN_ERROR_ATOM_TYPE_MISMATCH)
      call check_atom_order(pair, c_error_code)
      if (c_error_code /= MOLALIGN_SUCCESS) return

      ! Maintain input atom order, both among the included atoms and in the
      ! full (padded) permutation
      call init_array(mapping1, size(pair%atomset1), identity)
      call init_array(full_mapping1, size(pair%atoms1), identity)

      call superpose_pair(pair, mapping1, rotquat, full_coords2r, rmsd)

      c_n_records = 1
      call store_c_record(pair, 1, rmsd, rotquat, full_mapping1, &
            c_rmsd_list, c_mapping_list, c_transform_list)

   end if

end subroutine ato_rmsd

end module clib_atormsd
