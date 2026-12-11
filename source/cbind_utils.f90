module cbind_utils
   use parameters   ! IK == c_int, RK == c_double - no iso_c_binding needed
   use molecule
   use euclidean
   use str_utils
   use chemdata
   use permutation
   use assorting
   use pruning_atoms
   use registry
   use alignment_atoms
   use flags
   use error_codes
   use pair_setup
   implicit none

contains

subroutine build_atoms(n, atomdata, coords_in, atoms, error_code)
! Build an atom_t array from packed C arrays:
!   atomdata  = [elnum0, label0, elnum1, label1, ...]   (length n*2)
!   coords_in = [x0, y0, z0, x1, y1, z1, ...]           (length n*3)
! Every elnum must be an element number in 1:n_elem or DUMMY_ELNUM (0) for
! a dummy atom, which is kept but not compared (see chemdata); otherwise
! error_code is ERROR_INVALID_ATOMIC_NUMBER and atoms is deallocated, so
! no out-of-range value reaches the element tables.
   integer(IK), intent(in), value :: n
   integer(IK), dimension(n*2), intent(in) :: atomdata
   real(RK),    dimension(n*3), intent(in) :: coords_in
   type(atom_t), dimension(:), allocatable, intent(out) :: atoms
   integer(IK), intent(out) :: error_code
   integer(IK) :: i, abase, cbase, elnum

   error_code = SUCCESS

   allocate(atoms(n))
   do i = 1, n
      abase = (i - 1)*2
      cbase = (i - 1)*3
      elnum = atomdata(abase + 1)
      if (elnum /= DUMMY_ELNUM .and. (elnum < 1 .or. elnum > n_elem)) then
         error_code = ERROR_INVALID_ATOMIC_NUMBER
         deallocate(atoms)
         return
      end if
      atoms(i)%elnum     = elnum
      atoms(i)%group     = atomdata(abase + 2)
      atoms(i)%coords(1) = coords_in(cbase + 1)
      atoms(i)%coords(2) = coords_in(cbase + 2)
      atoms(i)%coords(3) = coords_in(cbase + 3)
   end do
end subroutine build_atoms

subroutine build_bonds(n, bonddata, bonds)
! Build a bond_t array from a flat C array:
!   bonddata = [atom1_0, atom2_0, type_0, atom1_1, ...]  (length n*3)
! Atom indices are 1-based, as in MOL/SDF files. Every entry is a bond. Types
! are bond type codes (see bond_types), only used, and then validated, with
! usebondlabel_flag; without it any value is accepted.
   integer(IK), intent(in), value :: n
   integer(IK), dimension(n*3), intent(in) :: bonddata
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds
   integer(IK) :: i, base

   allocate(bonds(n))
   do i = 1, n
      base = (i - 1)*3
      bonds(i)%atomidx1 = bonddata(base + 1)
      bonds(i)%atomidx2 = bonddata(base + 2)
      bonds(i)%bondtype = bonddata(base + 3)
   end do
end subroutine build_bonds

subroutine build_homogeneous_transform(rotquat, transmat, center1, center2, htrans)
! Row-major 4x4 homogeneous transformation matrix that maps a point of
! molecule 2 (original input coordinates) to the frame of
! molecule 1:
!   p_out = R * T * p_in + t,   t = center1 - R * center2
! R is the rotation of rotquat and T the linear transformation applied to
! molecule 2 before centering (MIRROR_MATRIX or IDENTITY_MATRIX, as passed
! to get_coords). center2 must be in the transformed frame, i.e. computed
! by get_centroid from the transformed coordinates. Without alignment pass
! IDENTITY_QUATERNION and ORIGIN for both centers, which gives just T.
!
! Layout (row-major, 1-based Fortran indexing):
!   [1..4]  -> row 0: R(1,*), tx
!   [5..8]  -> row 1: R(2,*), ty
!   [9..12] -> row 2: R(3,*), tz
!   [13..16]-> 0 0 0 1
   real(RK), intent(in) :: rotquat(4)
   real(RK), intent(in) :: transmat(3,3)
   real(RK), intent(in) :: center1(3), center2(3)
   real(RK), intent(out) :: htrans(16)
   real(RK) :: R(3,3), t(3)

   ! t uses the rotation alone, because center2 is already transformed
   t = center1 - matmul(quatrotmat(rotquat), center2)
   R = matmul(quatrotmat(rotquat), transmat)

   htrans(1)  = R(1,1);  htrans(2)  = R(1,2);  htrans(3)  = R(1,3);  htrans(4)  = t(1)
   htrans(5)  = R(2,1);  htrans(6)  = R(2,2);  htrans(7)  = R(2,3);  htrans(8)  = t(2)
   htrans(9)  = R(3,1);  htrans(10) = R(3,2);  htrans(11) = R(3,3);  htrans(12) = t(3)
   htrans(13) = 0.0_RK;  htrans(14) = 0.0_RK;  htrans(15) = 0.0_RK;  htrans(16) = 1.0_RK
end subroutine build_homogeneous_transform

subroutine set_identity_transform(htrans)
! Row-major 4x4 identity matrix
   real(RK), intent(out) :: htrans(16)
   htrans     = 0.0_RK
   htrans(1)  = 1.0_RK;  htrans(6)  = 1.0_RK
   htrans(11) = 1.0_RK;  htrans(16) = 1.0_RK
end subroutine set_identity_transform

subroutine store_c_record(pair, irec, rmsd, rotquat, full_mapping1, &
      c_rmsd_list, c_mapping_list, c_transform_list)
! Write record irec (1-based) of the flat C outputs: the RMSD, the
! homogeneous transform of rotquat (see build_homogeneous_transform) and
! the full (padded) permutation, 0-based. Without alignment rotquat is
! IDENTITY_QUATERNION and both centers are ORIGIN, so the transform is just
! the linear transformation of molecule 2.
   type(molpair_t), intent(in) :: pair
   integer(IK), intent(in) :: irec
   real(RK), intent(in) :: rmsd, rotquat(4)
   integer(IK), dimension(:), intent(in) :: full_mapping1
   real(RK),    dimension(*), intent(inout) :: c_rmsd_list
   integer(IK), dimension(*), intent(inout) :: c_mapping_list
   real(RK),    dimension(*), intent(inout) :: c_transform_list
   integer(IK) :: base

   c_rmsd_list(irec) = rmsd
   call build_homogeneous_transform(rotquat, pair%transmat2, pair%center1, pair%center2, &
         c_transform_list((irec-1)*16+1:irec*16))
   base = (irec-1)*pair%n_padding
   c_mapping_list(base+1:base+pair%n_padding) = full_mapping1 - 1  ! 0-based for C
end subroutine store_c_record

end module cbind_utils
