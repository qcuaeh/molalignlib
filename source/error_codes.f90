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

module error_codes
! Error codes returned by procedures that accept an error_code argument.
! This module is the canonical numbering; molalignlib.h mirrors it by
! hand for C, so update it (and the Cython wrapper) when a value changes.
implicit none
private

public :: SUCCESS
public :: ERROR_NOT_ISOMERS
public :: ERROR_ATOM_TYPE_MISMATCH
public :: ERROR_TOO_MANY_FRAGMENTS
public :: ERROR_BOND_MISMATCH
public :: ERROR_NOT_CONFORMERS
public :: ERROR_ASSIGNMENT_FAILED
public :: ERROR_INVALID_ATOMIC_NUMBER
public :: ERROR_INVALID_BOUND
public :: ERROR_INVALID_BOND_TYPE
public :: ERROR_UNDEFINED_BOND_TYPE
public :: ERROR_INCOMPATIBLE_OPTIONS
public :: ERROR_NO_COMPARED_ATOMS

enum, bind(c)
   ! No error.
   enumerator :: SUCCESS                        = 0
   ! Different atom counts or compositions.
   enumerator :: ERROR_NOT_ISOMERS              = 1
   ! Atom types differ in input order.
   enumerator :: ERROR_ATOM_TYPE_MISMATCH       = 2
   ! More molecular fragments than max_frags.
   enumerator :: ERROR_TOO_MANY_FRAGMENTS       = 3
   ! Bonds differ in input order.
   enumerator :: ERROR_BOND_MISMATCH            = 4
   ! Same composition but non-isomorphic bond graphs.
   enumerator :: ERROR_NOT_CONFORMERS           = 5
   ! No valid assignment under the pruning constraints.
   enumerator :: ERROR_ASSIGNMENT_FAILED        = 6
   ! Atomic number outside the element tables.
   enumerator :: ERROR_INVALID_ATOMIC_NUMBER    = 7
   ! Count parameter less than 1.
   enumerator :: ERROR_INVALID_BOUND            = 8
   ! Bond type code outside 1..MAX_BOND_TYPE (not the code of any label).
   enumerator :: ERROR_INVALID_BOND_TYPE        = 9
   ! Bond of undefined type (UNDEFINED_BOND_TYPE) while bond types are used.
   enumerator :: ERROR_UNDEFINED_BOND_TYPE      = 10
   ! Options that cannot be used together. No longer returned (pruning and
   ! stereo keeping can now be combined); kept so that molalignlib.h keeps
   ! its numbering.
   enumerator :: ERROR_INCOMPATIBLE_OPTIONS     = 11
   ! A molecule has no atom left to compare (only dummy atoms, or only
   ! hydrogen and dummy atoms with heavy_flag).
   enumerator :: ERROR_NO_COMPARED_ATOMS        = 12
end enum

end module error_codes
