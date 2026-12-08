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

module file_writing
use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
use parameters
use str_utils
use permutation
use chemdata
use molecule
use file_utils
use flags
use pair_setup

implicit none

private
public coords_flag
public printmapping_flag
public write_result
public check_out_format

! Output options of the programs (-coords, -printmapping), read by
! write_result. The C bindings neither set nor read them.
logical(LK) :: coords_flag
logical(LK) :: printmapping_flag

! MOL/SDF bond type number 8 (any), written for the bond types that have no
! MOL/SDF number
integer(IK), parameter :: SDF_ANY = 8

contains

subroutine check_out_format(option, out_format)
! Lowercase out_format, the argument of option, and stop if it is not one of
! the formats write_result can write
   character(*), intent(in) :: option
   character(:), allocatable, intent(inout) :: out_format

   out_format = lowercase(out_format)

   select case (out_format)
   case ('xyz', 'sdf', 'mol2')
      return
   case default
      write (error_unit, '(A,1X,A,1X,A,A,A)') 'Option', option, &
            'requires an output format (xyz, sdf or mol2), not "', out_format, '"'
      stop
   end select
end subroutine

subroutine write_result(pair, full_coords2r, full_mapping1, out_format, title, line)
! Report a result of the programs to standard output. Without coords_flag
! (-coords), print line (the RMSD, and whatever else the program reports)
! and, with printmapping_flag (-printmapping), the atom permutation
! full_mapping1. With coords_flag, write instead the coordinates of
! molecule 2 (full_coords2r: as aligned, if at all) in the out_format
! format, with title as the title, in the order atoms2(full_mapping1(i)).
! Dummy atoms, padding atoms included (elnum = DUMMY_ELNUM), are written
! as X (SYBYL type Du in MOL2 files), with their bonds. The
! coordinates are stored in pair%atoms2. out_format is only allocated, and
! only used, with coords_flag.
   type(molpair_t), intent(inout) :: pair
   real(RK), dimension(:,:), intent(in) :: full_coords2r
   integer(IK), dimension(:), intent(in) :: full_mapping1
   character(:), allocatable, intent(in) :: out_format
   character(*), intent(in) :: title, line
   ! Local variables
   integer(IK) :: unit

   unit = int(output_unit, IK)

   if (coords_flag) then
      call set_coords(pair%atoms2, full_coords2r)
      select case (out_format)
      case ('xyz')
         call write_xyz(unit, title, pair%atoms2, pair%bonds2, full_mapping1)
      case ('sdf')
         call write_sdf(unit, title, pair%atoms2, pair%bonds2, full_mapping1)
      case ('mol2')
         call write_mol2(unit, title, pair%atoms2, pair%bonds2, full_mapping1)
      case default
         write (error_unit, '(A,A,A)') 'File format "', out_format, '" is not supported'
         stop
      end select
   else
      write (unit,'(A)',advance='no') line
      if (printmapping_flag) then
         write (unit,'(1X)',advance='no')
         call print_permutation(full_mapping1)
      end if
      write (unit,*)
   end if
end subroutine

subroutine write_xyz(unit, title, atoms, bonds, mapping1)
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: title
   type(atom_t), dimension(:), intent(in) :: atoms
   type(bond_t), dimension(:), intent(in) :: bonds
   integer(IK), dimension(:), intent(in) :: mapping1
   ! Local variables
   type(atom_t) :: iatom
   integer(IK) :: n_atom, i

   n_atom = size(atoms)

   write (unit, '(I0)') n_atom
   write (unit, '(A)') title

   do i = 1, n_atom
      iatom = atoms(mapping1(i))
      write (unit, '(A,3(2X,F12.6))') element_symbol(iatom%elnum), iatom%coords
   end do
end subroutine

subroutine write_sdf(unit, title, atoms, bonds, mapping1)
! Write SDF (Structure Data Format) files
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: title
   type(atom_t), dimension(:), intent(in) :: atoms
   type(bond_t), dimension(:), intent(in) :: bonds
   integer(IK), dimension(:), intent(in) :: mapping1
   ! Local variables
   type(atom_t) :: iatom
   integer(IK), dimension(:), allocatable :: mapping2
   integer(IK) :: atomidx1, atomidx2, bondtype
   integer(IK) :: n_atom, n_bond, i

   mapping2 = inverse_permutation(mapping1)

   n_atom = size(atoms)
   n_bond = size(bonds)

   ! Header block (3 lines)
   if (title /= '') then
      write (unit, '(A)') title
   else
      write (unit, '(A)') 'Untitled'
   end if
   write (unit, '(A)') '  Generated by MolAlignLib'
   write (unit, '(A)') ''

   ! Counts line (V2000): aaabbblllfffcccsssxxxrrrpppiiimmmvvvvvv
   write (unit, '(I3,I3,I3,I3,I3,I3,I3,I3,I3,I3,I3,A6)') &
      n_atom, n_bond, 0, 0, 0, 0, 0, 0, 0, 0, 999, ' V2000'

   ! Atom block
   ! Format: xxxxx.xxxxyyyyy.yyyyzzzzz.zzzz aaaddcccssshhhbbbvvvHHHrrriiimmmnnneee
   do i = 1, n_atom
      iatom = atoms(mapping1(i))
      write (unit, '(3F10.4,1X,A3,I2,11I3)') &
         iatom%coords, element_symbol(iatom%elnum), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
   end do

   ! Bond block
   ! Format: 111222tttsssxxxrrrccc
   do i = 1, size(bonds)
      atomidx1 = mapping2(bonds(i)%atomidx1)
      atomidx2 = mapping2(bonds(i)%atomidx2)
      bondtype = sdf_bondnumber(bonds(i)%bondtype)
      ! V2000 has no coordination (9) or hydrogen (10) bonds
      if (bondtype > 8) bondtype = 8
      write (unit, '(I3,I3,I3,I3,I3,I3,I3)') atomidx1, atomidx2, bondtype, 0, 0, 0, 0
   end do

   ! End of the (empty) properties block
   write (unit, '(A)') 'M  END'

   ! SDF record separator
   write (unit, '(A)') '$$$$'
end subroutine

subroutine write_mol2(unit, title, atoms, bonds, mapping1)
! Write SYBYL MOL2 files
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: title
   type(atom_t), dimension(:), intent(in) :: atoms
   type(bond_t), dimension(:), intent(in) :: bonds
   integer(IK), dimension(:), intent(in) :: mapping1
   ! Local variables
   type(atom_t) :: iatom
   integer(IK), dimension(:), allocatable :: mapping2
   character(4) :: bondtype, atomtype
   integer(IK) :: atomidx1, atomidx2
   integer(IK) :: n_atom, n_bond, bond_id, i

   mapping2 = inverse_permutation(mapping1)

   n_atom = size(atoms)
   n_bond = size(bonds)

   write (unit, '(A)') '@<TRIPOS>MOLECULE'
   if (title /= '') then
      write (unit, '(A)') title
   else
      write (unit, '(A)') 'Untitled'
   end if
   write (unit, '(5(I4,1X))') n_atom, n_bond, 0, 0, 0
   write (unit, '(A)') 'SMALL'
   write (unit, '(A)') 'NO_CHARGES'

   write (unit, '(A)') '@<TRIPOS>ATOM'
   do i = 1, n_atom
      iatom = atoms(mapping1(i))
      select case (iatom%elnum)
      case (DUMMY_ELNUM)
         atomtype = 'Du'
      case (1)
         atomtype = 'H'
      case default
         atomtype = 'Hev'
      end select
      write (unit, '(I4,2X,A2,3(1X,F12.6),2X,A4,1X,I2,1X,A4,1X,F7.3)') &
         i, element_symbol(iatom%elnum), iatom%coords, atomtype, 1, 'MOL1', 0.
   end do

   write (unit, '(A)') '@<TRIPOS>BOND'
   bond_id = 0
   do i = 1, size(bonds)
      bond_id = bond_id + 1
      atomidx1 = mapping2(bonds(i)%atomidx1)
      atomidx2 = mapping2(bonds(i)%atomidx2)
      bondtype = mol2_typestr(bonds(i)%bondtype)
      write (unit, '(I4,1X,2(1X,I4),1X,A2)') bond_id, atomidx1, atomidx2, bondtype
   end do
end subroutine

function mol2_typestr(code) result(typestr)
! MOL2 bond type string of a valid bond type code or UNDEFINED_BOND_TYPE.
! The standard MOL2 types (1, 2, 3, ar, am) are written as they are; an
! undefined type (blank label) and the extensions are written as un
! (unknown), so that any MOL2 reader can read the file.
   integer(IK), intent(in) :: code
   character(2) :: typestr

   select case (bondtype_str(code))
   case ('1', '2', '3', 'ar', 'am')
      typestr = bondtype_str(code)
   case default
      typestr = 'un'
   end select
end function

function sdf_bondnumber(code) result(number)
! MOL/SDF bond type number (1..10) of a valid bond type code or
! UNDEFINED_BOND_TYPE: the position of its label in SDF_BONDTYPES, so an
! undefined type (blank label) is 8 (any). Labels that are not in
! SDF_BONDTYPES are 8 (any) as well.
   integer(IK), intent(in) :: code
   integer(IK) :: number
   ! Local variables
   integer(IK) :: i

   number = SDF_ANY
   do i = 1, size(SDF_BONDTYPES)
      if (bondtype_code(SDF_BONDTYPES(i)) == code) then
         number = i
         return
      end if
   end do
end function

end module
