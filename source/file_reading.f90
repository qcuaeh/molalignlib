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

module file_reading
! Molecule file readers. Dummy atoms (symbol X, or SYBYL type Du in MOL2
! files) are dropped, together with every bond to them, and entries of the
! bond table that are not bonds (MOL2 du and nc, MOL/SDF type 0) are
! dropped too. The remaining atoms are renumbered consecutively in file
! order, so the atoms and bonds returned only hold real atoms and real
! bonds.
use, intrinsic :: iso_fortran_env, only: error_unit
use parameters
use bond_types
use str_utils
use chemdata
use molecule
use file_utils
use flags

implicit none

private
public read_file

! Element symbol of dummy atoms in atom labels
character(*), parameter :: DUMMY_SYMBOL = 'x'

contains

subroutine parse_label(label, elnum, group, is_dummy)
! Element number and group of an atom label: an element symbol optionally
! followed by digits (the group, 0 if absent). is_dummy is true for the
! dummy symbol X, which is not an element; elnum is then 0 and must not be
! used.
   character(*), intent(in) :: label
   integer(IK), intent(out) :: elnum, group
   logical(LK), intent(out) :: is_dummy
   ! Local variables
   character(:), allocatable :: normalized_label, elsym
   character(symlen), dimension(n_elem) :: normalized_atomic_symbols
   integer(IK) :: pos, z

   elnum = 0
   is_dummy = .FALSE.
   normalized_label = lowercase(trim(adjustl(label)))
   normalized_atomic_symbols = lowercase(atomic_symbols)
   pos = verify(normalized_label, LOWERCHAR)

   if (pos == 0) then
      elsym = normalized_label
      group = 0
   else
      if (verify(normalized_label(pos:), NUMCHAR) == 0) then
         elsym = normalized_label(:pos-1)
         group = int(normalized_label(pos:))
      else
         write (error_unit, '(A,1X,A)') 'Invalid atomic label:', normalized_label
         stop
      end if
   end if

   if (elsym == DUMMY_SYMBOL) then
      is_dummy = .TRUE.
      return
   end if

   ! atomic_symbols is indexed 1:n_elem, so z is the element number
   do z = 1, n_elem
      if (elsym == normalized_atomic_symbols(z)) then
         elnum = z
         return
      end if
   end do

   write (error_unit, '(A,1X,A)') 'Unknown element symbol:', elsym
   stop
end subroutine

function next_token(line, pos) result(token)
! Next blank- or tab-separated token of line from position pos, which is
! advanced past it. Empty when there are no more tokens. Unlike
! list-directed input, slashes and commas are ordinary characters, as
! they can be in bond type labels (see bond_types).
   character(*), intent(in) :: line
   integer(IK), intent(inout) :: pos
   character(:), allocatable :: token
   ! Local variables
   character(*), parameter :: BLANKS = ' '//achar(9)
   integer(IK) :: start, length

   token = ''
   if (pos > len(line)) return
   start = verify(line(pos:), BLANKS)
   if (start == 0) then
      pos = len(line) + 1
      return
   end if
   start = pos + start - 1
   length = scan(line(start:), BLANKS) - 1
   if (length < 0) length = len(line) - start + 1
   token = line(start:start+length-1)
   pos = start + length
end function

function is_mol2_nonbond(typestr) result(nonbond)
! Whether a MOL2 bond type string marks an entry that is not a bond (du
! dummy, nc not connected), case insensitive. The readers drop such
! entries instead of storing them.
   character(*), intent(in) :: typestr
   logical(LK) :: nonbond

   select case (lowercase(trim(adjustl(typestr))))
   case ('du', 'nc')
      nonbond = .TRUE.
   case default
      nonbond = .FALSE.
   end select
end function

function is_sdf_nonbond(number) result(nonbond)
! Whether a MOL/SDF bond type number marks an entry that is not a bond (0,
! not a standard type). The readers drop such entries instead of storing
! them.
   integer(IK), intent(in) :: number
   logical(LK) :: nonbond

   nonbond = number == 0
end function

function mol2_bondtype(typestr) result(code)
! Bond type code of a MOL2 bond type string (not du or nc, see
! is_mol2_nonbond), case insensitive. The standard MOL2 types 1, 2, 3
! (single, double, triple), ar (aromatic) and am (amide) are kept as they
! are (1, 2, 3 and ar are also the labels of the same bonds read from
! MOL/SDF files, see SDF_BONDTYPES), and un (unknown) is
! UNDEFINED_BOND_TYPE. Any other valid bond type string is accepted as an
! extension; these are the labels meant for other kinds of bonds:
!   4..6     quadruple, quintuple, sextuple
!   n/d      fractional bond order (1/2, 3/2, 5/2, 4/3, 5/4, ...)
!   n:m      multicenter bond with n centers and m electrons (3:2 is a
!            3c-2e bond, 3:4 a 3c-4e bond)
!   dv       dative
!   h1..h9   one metal-atom contact of an eta-1 .. eta-9 (haptic) bond
!   hp       haptic contact, hapticity unspecified
!   co hb    coordination, hydrogen bond
!   io       ionic
!   sd sa da single or double, single or aromatic, double or aromatic
! The directed types dr and dl (dative, electrons on the first / second
! atom) and up and dn (single bond, stereo direction up / down) are made
! undirected, because bond types are compared literally and a directed
! type would not match the same bond listed the other way round (dr on a-b
! is dl on b-a): dr and dl are read as dv, and up and dn as 1. -1 for a
! string that is not a bond type.
   character(*), intent(in) :: typestr
   integer(IK) :: code

   select case (lowercase(trim(adjustl(typestr))))
   case ('un')
      code = UNDEFINED_BOND_TYPE
   case ('dr', 'dl')
      code = bondtype_code('dv')
   case ('up', 'dn')
      code = bondtype_code('1')
   case ('')
      ! Not a bond type (the blank string would be the undefined type)
      code = -1
   case default
      code = bondtype_code(typestr)
   end select
end function

function sdf_bondtype(number) result(code)
! Bond type code of a MOL/SDF bond type number 1..10 (not 0, see
! is_sdf_nonbond): the code of its label in SDF_BONDTYPES (1, 2, 3 and ar
! for single, double, triple and aromatic, as for MOL2 files, see
! mol2_bondtype), which is UNDEFINED_BOND_TYPE for 8 (any). -1 for
! anything else.
   integer(IK), intent(in) :: number
   integer(IK) :: code

   if (number >= 1 .and. number <= size(SDF_BONDTYPES)) then
      code = bondtype_code(SDF_BONDTYPES(number))
   else
      code = -1
   end if
end function

subroutine drop_dummies(fmtname, atoms, is_dummy, bonds, is_bond)
! Remove the dummy atoms (is_dummy) and the entries of the bond table that
! are not bonds (not is_bond) or that involve a dummy atom, renumbering the
! remaining atoms consecutively. Bond atom indices are those of the file
! (1..size(atoms) on input) and are checked to be in range.
   character(*), intent(in) :: fmtname
   type(atom_t), dimension(:), allocatable, intent(inout) :: atoms
   logical(LK), dimension(:), intent(in) :: is_dummy
   type(bond_t), dimension(:), allocatable, intent(inout) :: bonds
   logical(LK), dimension(:), intent(in) :: is_bond
   ! Local variables
   type(atom_t), dimension(:), allocatable :: real_atoms
   type(bond_t), dimension(:), allocatable :: real_bonds
   integer(IK), dimension(:), allocatable :: newidx
   integer(IK) :: n_atom, n_real, n_bond, i, a1, a2

   n_atom = size(atoms)

   ! New index of every atom of the file (0 for dummy atoms)
   allocate (newidx(n_atom))
   n_real = 0
   do i = 1, n_atom
      if (is_dummy(i)) then
         newidx(i) = 0
      else
         n_real = n_real + 1
         newidx(i) = n_real
      end if
   end do

   if (n_real == 0) then
      write (error_unit, '(A)') 'File contains no atoms'
      stop
   end if

   allocate (real_atoms(n_real))
   do i = 1, n_atom
      if (newidx(i) > 0) real_atoms(newidx(i)) = atoms(i)
   end do

   allocate (real_bonds(size(bonds)))
   n_bond = 0
   do i = 1, size(bonds)
      if (.not. is_bond(i)) cycle
      a1 = bonds(i)%atomidx1
      a2 = bonds(i)%atomidx2
      if (a1 < 1 .or. a1 > n_atom .or. a2 < 1 .or. a2 > n_atom) then
         write (error_unit, '(A,1X,A)') 'Bond to a nonexistent atom in', fmtname
         stop
      end if
      if (newidx(a1) == 0 .or. newidx(a2) == 0) cycle
      n_bond = n_bond + 1
      real_bonds(n_bond)%atomidx1 = newidx(a1)
      real_bonds(n_bond)%atomidx2 = newidx(a2)
      real_bonds(n_bond)%bondtype = bonds(i)%bondtype
   end do

   call move_alloc(real_atoms, atoms)
   bonds = real_bonds(1:n_bond)
end subroutine

subroutine check_read(stat, fmtname)
! Stop with 'Invalid <fmtname> format' when a read failed (stat /= 0)
   integer(IK), intent(in) :: stat
   character(*), intent(in) :: fmtname

   if (stat /= 0) then
      write (error_unit, '(A)') 'Invalid ' // fmtname // ' format'
      stop
   end if
end subroutine

subroutine read_line(unit, fmtname, buffer)
! Read the next line of unit into buffer (see check_read)
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: fmtname
   character(*), intent(out) :: buffer
   ! Local variables
   integer(IK) :: stat

   read (unit, '(A)', iostat=stat) buffer
   call check_read(stat, fmtname)
end subroutine

subroutine find_line_containing(unit, fmtname, marker, buffer)
! Read lines of unit until one that contains marker, and return that line
! in buffer. Running out of lines is a format error (see check_read).
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: fmtname, marker
   character(*), intent(out) :: buffer

   do
      call read_line(unit, fmtname, buffer)
      if (index(buffer, marker) > 0) exit
   end do
end subroutine

subroutine find_exact_line(unit, fmtname, marker)
! Read lines of unit up to one that is marker (trailing blanks ignored).
! Running out of lines is a format error (see check_read).
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: fmtname, marker
   ! Local variables
   character(MAX_LINE_LEN) :: buffer

   do
      call read_line(unit, fmtname, buffer)
      if (trim(buffer) == marker) exit
   end do
end subroutine

subroutine check_atom_count(n_atom)
! Stop when a file declares no atoms
   integer(IK), intent(in) :: n_atom

   if (n_atom <= 0) then
      write (error_unit, '(A)') 'File contains no atoms'
      stop
   end if
end subroutine

subroutine set_atom(atom, label, coords, is_dummy)
! Element, group and coordinates of an atom from its label (see
! parse_label). The group is only kept with useatomlabel_flag and is 0
! otherwise. is_dummy is true for the dummy symbol X.
   type(atom_t), intent(out) :: atom
   character(*), intent(in) :: label
   real(RK), intent(in) :: coords(3)
   logical(LK), intent(out) :: is_dummy
   ! Local variables
   integer(IK) :: elnum, group

   call parse_label(label, elnum, group, is_dummy)
   atom%elnum = elnum
   atom%group = 0
   atom%coords = coords
   if (useatomlabel_flag) then
      atom%group = group
   end if
end subroutine

subroutine set_sdf_bond(bond, atomidx1, atomidx2, number, is_bond)
! Bond of a MOL/SDF bond block entry (V2000 or V3000) with bond type number
! number. Entries that are not bonds (see is_sdf_nonbond) are marked with
! is_bond false, to be dropped; a bond type number that is not valid stops.
   type(bond_t), intent(inout) :: bond
   integer(IK), intent(in) :: atomidx1, atomidx2, number
   logical(LK), intent(out) :: is_bond

   bond%atomidx1 = atomidx1
   bond%atomidx2 = atomidx2
   is_bond = .not. is_sdf_nonbond(number)
   if (is_bond) then
      bond%bondtype = sdf_bondtype(number)
      if (bond%bondtype < 0) then
         write (error_unit, '(A)') 'Invalid MOL/SDF bond type'
         stop
      end if
   end if
end subroutine

subroutine read_file(unit, in_format, title, atoms, bonds)
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: in_format
   character(:), allocatable, intent(out) :: title
   type(atom_t), dimension(:), allocatable, intent(out) :: atoms
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds

   select case (in_format)
   case ('xyz')
      call read_file_xyz(unit, title, atoms, bonds)
   case ('mol')
      call read_file_mol(unit, title, atoms, bonds)
   case ('sdf')
      call read_file_sdf(unit, title, atoms, bonds)
   case ('mol2')
      call read_file_mol2(unit, title, atoms, bonds)
   case default
      write (error_unit, '(A,A,A)') 'File format "', in_format, '" is not supported'
      stop
   end select
end subroutine

subroutine read_file_xyz(unit, title, atoms, bonds)
   integer(IK), intent(in) :: unit
   character(:), allocatable, intent(out) :: title
   type(atom_t), dimension(:), allocatable, intent(out) :: atoms
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds
   ! Local variables
   character(*), parameter :: FMTNAME = 'XYZ'
   character(MAX_WORD_LEN) :: label
   character(MAX_LINE_LEN) :: buffer
   logical(LK), dimension(:), allocatable :: is_dummy
   logical(LK), dimension(0) :: is_bond
   integer(IK) :: i, n_atom, stat
   real(RK) :: coords(3)

   ! Read number of atoms
   read (unit, *, iostat=stat) n_atom
   call check_read(stat, FMTNAME)
   call check_atom_count(n_atom)

   allocate (atoms(n_atom))
   allocate (is_dummy(n_atom))
   allocate (bonds(0))

   ! Read title line
   call read_line(unit, FMTNAME, buffer)
   title = trim(buffer)

   do i = 1, n_atom
      read (unit,*,iostat=stat) label, coords
      call check_read(stat, FMTNAME)
      call set_atom(atoms(i), label, coords, is_dummy(i))
   end do

   call drop_dummies('XYZ file', atoms, is_dummy, bonds, is_bond)
end subroutine

subroutine read_file_mol(unit, title, atoms, bonds)
   integer(IK), intent(in) :: unit
   character(:), allocatable, intent(out) :: title
   type(atom_t), dimension(:), allocatable, target, intent(out) :: atoms
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds
   ! Local variables
   character(*), parameter :: FMTNAME = 'MOL'
   character(MAX_LINE_LEN) :: buffer
   logical(LK) :: is_v3000

   ! Read header block (3 lines)
   call read_line(unit, FMTNAME, buffer)
   title = trim(buffer)
   call read_line(unit, FMTNAME, buffer)
   call read_line(unit, FMTNAME, buffer)

   ! Read counts line and determine format version
   call read_line(unit, FMTNAME, buffer)

   ! Check if this is V3000 format
   is_v3000 = index(buffer, 'V3000') > 0

   if (is_v3000) then
      call read_v3000_format(unit, buffer, atoms, bonds)
   else
      call read_v2000_format(unit, buffer, atoms, bonds)
   end if
end subroutine

subroutine read_file_sdf(unit, title, atoms, bonds)
   integer(IK), intent(in) :: unit
   character(:), allocatable, intent(out) :: title
   type(atom_t), dimension(:), allocatable, intent(out) :: atoms
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds
   ! Local variables
   character(MAX_LINE_LEN) :: buffer
   integer(IK) :: stat

   ! Read the molecule using MOL format reader
   call read_file_mol(unit, title, atoms, bonds)

   ! Continue reading until we reach $$$$ or end of file
   do
      read (unit, '(A)', iostat=stat) buffer
      if (stat < 0) then
         ! End of file reached, this is acceptable here
         exit
      else if (stat > 0) then
         write (error_unit, '(A)') 'Reading SDF property data'
         stop
      end if
      if (trim(buffer) == '$$$$') then
         ! End of molecule reached
         exit
      end if
   end do
end subroutine

subroutine read_v2000_format(unit, counts_line, atoms, bonds)
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: counts_line
   type(atom_t), dimension(:), allocatable, intent(out) :: atoms
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds
   ! Local variables
   character(*), parameter :: FMTNAME = 'MOL/SDF'
   real(RK) :: coords(3)
   character(MAX_WORD_LEN) :: label
   character(MAX_LINE_LEN) :: buffer
   logical(LK), dimension(:), allocatable :: is_dummy, is_bond
   integer(IK) :: atomidx1, atomidx2, bondtype
   integer(IK) :: n_atom, n_bond, stat, i

   ! Parse counts from V2000 format (two I3 fields)
   read (counts_line(1:6), '(2I3)', iostat=stat) n_atom, n_bond
   call check_read(stat, FMTNAME)
   call check_atom_count(n_atom)

   allocate (atoms(n_atom))
   allocate (is_dummy(n_atom))
   ! Read atom block (coordinates in three F10.4 fields, symbol in 32:34)
   do i = 1, n_atom
      call read_line(unit, FMTNAME, buffer)
      read (buffer(1:30), '(3F10.4)', iostat=stat) coords
      call check_read(stat, FMTNAME)

      label = adjustl(buffer(32:34))
      call set_atom(atoms(i), label, coords, is_dummy(i))
   end do

   ! Read bond block (atoms and bond type number in three I3 fields)
   allocate (bonds(n_bond))
   allocate (is_bond(n_bond))
   do i = 1, n_bond
      call read_line(unit, FMTNAME, buffer)
      read (buffer(1:9), '(3I3)', iostat=stat) atomidx1, atomidx2, bondtype
      call check_read(stat, FMTNAME)

      ! Entries that are not bonds are dropped
      call set_sdf_bond(bonds(i), atomidx1, atomidx2, bondtype, is_bond(i))
   end do

   call drop_dummies('MOL/SDF file', atoms, is_dummy, bonds, is_bond)
end subroutine

subroutine read_v3000_format(unit, counts_line, atoms, bonds)
   integer(IK), intent(in) :: unit
   character(*), intent(in) :: counts_line
   type(atom_t), dimension(:), allocatable, intent(out) :: atoms
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds
   ! Local variables
   character(*), parameter :: FMTNAME = 'MOL/SDF'
   character(MAX_LINE_LEN) :: buffer
   ! Index field of an atom or bond line, read and discarded. It must not be
   ! read into buffer, which is the internal file being read.
   character(MAX_LINE_LEN) :: entry_id
   logical(LK), dimension(:), allocatable :: is_dummy, is_bond
   real(RK) :: coords(3)
   integer(IK) :: n_atom, n_bond, stat, i, pos
   integer(IK) :: bondtype, atomidx1, atomidx2
   character(3) :: label

   ! Find BEGIN CTAB
   call find_line_containing(unit, FMTNAME, 'BEGIN CTAB', buffer)

   ! Find COUNTS line in V3000 format
   ! Parse: M  V30 COUNTS n_atom n_bond ...
   call find_line_containing(unit, FMTNAME, 'COUNTS', buffer)
   pos = index(buffer, 'COUNTS')
   read (buffer(pos+6:), *, iostat=stat) n_atom, n_bond
   call check_read(stat, FMTNAME)
   call check_atom_count(n_atom)

   allocate (atoms(n_atom))
   allocate (is_dummy(n_atom))

   ! Find BEGIN ATOM
   call find_line_containing(unit, FMTNAME, 'BEGIN ATOM', buffer)

   ! Read atoms in V3000 format
   ! Format: M  V30 atom_id element_symbol x y z charge ...
   do i = 1, n_atom
      call read_line(unit, FMTNAME, buffer)
      pos = index(buffer, 'V30')
      read (buffer(pos+3:), *, iostat=stat) entry_id, label, coords
      call check_read(stat, FMTNAME)
      call set_atom(atoms(i), label, coords, is_dummy(i))
   end do

   ! Find END ATOM
   call find_line_containing(unit, FMTNAME, 'END ATOM', buffer)

   allocate (bonds(n_bond))
   allocate (is_bond(n_bond))
   if (n_bond > 0) then
      ! Find BEGIN BOND
      call find_line_containing(unit, FMTNAME, 'BEGIN BOND', buffer)

      ! Read bonds in V3000 format
      ! Format: M  V30 bond_id type atom1 atom2 ...
      do i = 1, n_bond
         call read_line(unit, FMTNAME, buffer)
         pos = index(buffer, 'V30')
         read (buffer(pos+3:), *, iostat=stat) entry_id, bondtype, atomidx1, atomidx2
         call check_read(stat, FMTNAME)

         ! Entries that are not bonds are dropped
         call set_sdf_bond(bonds(i), atomidx1, atomidx2, bondtype, is_bond(i))
      end do

      ! Find END BOND
      call find_line_containing(unit, FMTNAME, 'END BOND', buffer)
   end if

   ! Find END CTAB
   call find_line_containing(unit, FMTNAME, 'END CTAB', buffer)

   call drop_dummies('MOL/SDF file', atoms, is_dummy, bonds, is_bond)
end subroutine

subroutine read_file_mol2(unit, title, atoms, bonds)
   integer(IK), intent(in) :: unit
   character(:), allocatable, intent(out) :: title
   type(atom_t), dimension(:), allocatable, target, intent(out) :: atoms
   type(bond_t), dimension(:), allocatable, intent(out) :: bonds
   ! Local variables
   character(*), parameter :: FMTNAME = 'MOL2'
   real(RK) :: coords(3)
   character(MAX_WORD_LEN) :: label, typestr
   character(MAX_LINE_LEN) :: buffer
   character(:), allocatable :: token
   logical(LK), dimension(:), allocatable :: is_dummy, is_bond
   integer(IK) :: n_atom, n_bond, stat
   integer(IK) :: i, j, pos, atomidx1, atomidx2

   ! Find @<TRIPOS>MOLECULE section
   call find_exact_line(unit, FMTNAME, '@<TRIPOS>MOLECULE')

   ! Read molecule name
   call read_line(unit, FMTNAME, buffer)
   title = trim(buffer)

   ! Read counts line
   read (unit, *, iostat=stat) n_atom, n_bond
   call check_read(stat, FMTNAME)
   call check_atom_count(n_atom)

   allocate (atoms(n_atom))
   allocate (is_dummy(n_atom))

   ! Find @<TRIPOS>ATOM section
   call find_exact_line(unit, FMTNAME, '@<TRIPOS>ATOM')

   ! Read atom section
   ! Format: atom_id atom_name x y z typestr [subst_id subst_name charge]
   do i = 1, n_atom
      read (unit,*,iostat=stat) buffer, label, coords, typestr
      call check_read(stat, FMTNAME)

      ! Atoms of SYBYL type Du are dummy atoms, whatever their name
      if (lowercase(trim(adjustl(typestr))) == 'du') then
         is_dummy(i) = .TRUE.
         atoms(i)%elnum = 0
         atoms(i)%group = 0
         atoms(i)%coords = coords
      else
         call set_atom(atoms(i), label, coords, is_dummy(i))
      end if
   end do

   ! Read bonds
   allocate (bonds(n_bond))
   allocate (is_bond(n_bond))
   if (n_bond > 0) then
      ! Find @<TRIPOS>BOND section
      call find_exact_line(unit, FMTNAME, '@<TRIPOS>BOND')

      ! Read bond section
      ! Format: bond_id origin_atom_id target_atom_id typestr [status_bits]
      ! The line is split into tokens by hand, because list-directed input
      ! would end the bond type at a slash or a comma (e.g. 3/2).
      do i = 1, n_bond
         call read_line(unit, FMTNAME, buffer)

         pos = 1
         do j = 1, 4
            token = next_token(buffer, pos)
            if (len(token) == 0) then
               stat = 1  ! missing field
            else
               stat = 0
               select case (j)
               case (2)
                  read (token, *, iostat=stat) atomidx1
               case (3)
                  read (token, *, iostat=stat) atomidx2
               case (4)
                  typestr = token
               end select
            end if
            call check_read(stat, FMTNAME)
         end do

         bonds(i)%atomidx1 = atomidx1
         bonds(i)%atomidx2 = atomidx2
         ! Entries that are not bonds are dropped
         is_bond(i) = .not. is_mol2_nonbond(typestr)
         if (is_bond(i)) then
            bonds(i)%bondtype = mol2_bondtype(typestr)
            if (bonds(i)%bondtype < 0) then
               write (error_unit, '(A)') 'Invalid MOL2 bond type'
               stop
            end if
         end if
      end do
   end if

   call drop_dummies('MOL2 file', atoms, is_dummy, bonds, is_bond)
end subroutine

end module
