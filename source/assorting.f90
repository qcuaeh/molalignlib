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

module assorting
! Initial partition of the atoms of both molecules by atom type (element,
! and label group with useatomlabel_flag); the starting point of the HNA
! refinement
use parameters
use common_types
use flags
use chemdata
use molecule
implicit none
private
public collect_atomtypes

type :: atomtype_item_t
   integer(IK) :: elnum
   integer(IK) :: group
   integer(IK) :: partidx
end type

type :: atomtype_table_t
   integer(IK) :: n_item
   type(atomtype_item_t), dimension(:), allocatable :: items
end type

abstract interface
   logical(LK) function compare_atoms_interface(item, elnum, group)
      use parameters
      import atomtype_item_t
      type(atomtype_item_t), intent(in) :: item
      integer(IK), intent(in) :: elnum, group
   end function
end interface

procedure(compare_atoms_interface), pointer :: compare_atoms

contains

logical(LK) function compare_atoms_simple(item, elnum, group) result(equal)
! Same element
   type(atomtype_item_t), intent(in) :: item
   integer(IK), intent(in) :: elnum, group

   equal = item%elnum == elnum
end function

logical(LK) function compare_atoms_labeled(item, elnum, group) result(equal)
! Same element and label group
   type(atomtype_item_t), intent(in) :: item
   integer(IK), intent(in) :: elnum, group

   if (item%elnum == elnum) then
      if (item%group == group) then
         equal = .TRUE.
         return
      end if
   end if

   equal = .FALSE.
end function

subroutine add_atomtype(atomtypetable, elnum, group, partidx)
   type(atomtype_table_t), intent(inout) :: atomtypetable
   integer(IK), intent(in) :: elnum, group, partidx

   atomtypetable%n_item = atomtypetable%n_item + 1
   atomtypetable%items(atomtypetable%n_item)%elnum = elnum
   atomtypetable%items(atomtypetable%n_item)%group = group
   atomtypetable%items(atomtypetable%n_item)%partidx = partidx
end subroutine

function find_atomtype(atomtypetable, elnum, group) result(partidx)
! Part index of an atom type, or 0 if it is not in the table
   type(atomtype_table_t), intent(in) :: atomtypetable
   integer(IK), intent(in) :: elnum, group
   integer(IK) :: partidx
   integer(IK) :: i

   do i = 1, atomtypetable%n_item
      if (compare_atoms(atomtypetable%items(i), elnum, group)) then
         partidx = atomtypetable%items(i)%partidx
         return
      end if
   end do

   partidx = 0
end function

subroutine collect_atomtypes(atoms1, atoms2, atomtypes)
! Partition the atoms of both molecules by atom type. Every atom passed in
! is classified, so pass only the included atoms (e.g. atoms(atomset)):
! items and itemdirs then use the compact numbering of the included atoms.
   type(atom_t), dimension(:), intent(in) :: atoms1, atoms2
   type(partition_t), intent(out) :: atomtypes

   ! Local variables
   type(atomtype_table_t) :: atomtypetable
   integer(IK), dimension(:), allocatable :: n_item1, n_item2
   integer(IK), dimension(:), allocatable :: part_fill1, part_fill2
   integer(IK) :: n_atom1, n_atom2
   integer(IK) :: current_part, max_parts
   integer(IK) :: atomidx, partidx, i

   if (useatomlabel_flag) then
      compare_atoms => compare_atoms_labeled
   else
      compare_atoms => compare_atoms_simple
   end if

   n_atom1 = size(atoms1)
   n_atom2 = size(atoms2)
   max_parts = n_atom1 + n_atom2

   allocate(n_item1(max_parts))
   allocate(n_item2(max_parts))
   allocate(atomtypetable%items(max_parts))
   allocate(atomtypes%itemdir1(n_atom1))
   allocate(atomtypes%itemdir2(n_atom2))

   n_item1 = 0
   n_item2 = 0
   atomtypetable%n_item = 0
   current_part = 0

   ! Type of every atom and size of every part
   do atomidx = 1, n_atom1
      partidx = find_atomtype(atomtypetable, atoms1(atomidx)%elnum, atoms1(atomidx)%group)
      if (partidx == 0) then
         current_part = current_part + 1
         call add_atomtype(atomtypetable, atoms1(atomidx)%elnum, atoms1(atomidx)%group, current_part)
         partidx = current_part
      end if
      atomtypes%itemdir1(atomidx) = partidx
      n_item1(partidx) = n_item1(partidx) + 1
   end do

   do atomidx = 1, n_atom2
      partidx = find_atomtype(atomtypetable, atoms2(atomidx)%elnum, atoms2(atomidx)%group)
      if (partidx == 0) then
         current_part = current_part + 1
         call add_atomtype(atomtypetable, atoms2(atomidx)%elnum, atoms2(atomidx)%group, current_part)
         partidx = current_part
      end if
      atomtypes%itemdir2(atomidx) = partidx
      n_item2(partidx) = n_item2(partidx) + 1
   end do

   atomtypes%n_part = current_part
   allocate(atomtypes%parts(atomtypes%n_part))

   do i = 1, atomtypes%n_part
      atomtypes%parts(i)%elnum = atomtypetable%items(i)%elnum
      atomtypes%parts(i)%n_item1 = n_item1(i)
      atomtypes%parts(i)%n_item2 = n_item2(i)

      allocate(atomtypes%parts(i)%items1(n_item1(i)))
      allocate(atomtypes%parts(i)%items2(n_item2(i)))
   end do

   ! Atoms of every part
   allocate(part_fill1(current_part))
   allocate(part_fill2(current_part))
   part_fill1 = 0
   part_fill2 = 0

   do i = 1, n_atom1
      partidx = atomtypes%itemdir1(i)
      part_fill1(partidx) = part_fill1(partidx) + 1
      atomtypes%parts(partidx)%items1(part_fill1(partidx)) = i
   end do

   do i = 1, n_atom2
      partidx = atomtypes%itemdir2(i)
      part_fill2(partidx) = part_fill2(partidx) + 1
      atomtypes%parts(partidx)%items2(part_fill2(partidx)) = i
   end do

   deallocate(n_item1, n_item2)
   deallocate(part_fill1, part_fill2)
end subroutine

end module
