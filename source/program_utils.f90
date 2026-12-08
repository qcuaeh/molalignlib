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

module program_utils
! Utilities shared by the programs (atormsd, conformsd, isormsd) and not by
! the C bindings: command-line argument parsing and the lines of the option
! list
use, intrinsic :: iso_fortran_env, only: error_unit
use parameters

implicit none
integer(IK) :: iarg, ipos

private
public ipos
public get_arg
public read_posarg
public read_optarg
public init_args
public print_option

interface read_optarg
   module procedure int_read_optarg
   module procedure real_read_optarg
   module procedure char_read_optarg
end interface

contains

subroutine init_args()
   iarg = 0
   ipos = 0
end subroutine

subroutine read_posarg(arg, posargs)
   character(*), intent(in) :: arg
   character(*), dimension(:), intent(inout) :: posargs

   if (arg(1:1) == '-') then
      write (error_unit, '(A,1X,A)') 'Unknown option:', arg
      stop
   end if

   ipos = ipos + 1

   if (ipos > size(posargs)) then
      write (error_unit, '(A)') 'Too many arguments'
      stop
   end if

   if (len(arg) > len(posargs)) then
      write (error_unit, '(A,1X,I0,1X,A)') 'Arguments longer than', len(posargs), &
            'characters are not supported'
      stop
   end if

   posargs(ipos) = arg
end subroutine

logical(LK) function get_arg(arg) result(success)
   character(:), allocatable, intent(out) :: arg
   integer(IK) :: arglen

   iarg = iarg + 1

   if (iarg <= command_argument_count()) then
      call get_command_argument(iarg, length=arglen)
      allocate (character(arglen) :: arg)
      call get_command_argument(iarg, arg)
      success = .TRUE.
   else
      success = .FALSE.
   end if
end function

subroutine get_optarg(option, optarg)
   character(*), intent(in) :: option
   character(:), allocatable, intent(out) :: optarg
   integer(IK) :: arglen

   iarg = iarg + 1

   if (iarg > command_argument_count()) then
      write (error_unit, '(A,1X,A,1X,A)') 'Option', option, 'requires an argument'
      stop
   else
      call get_command_argument(iarg, length=arglen)
      allocate (character(arglen) :: optarg)
      call get_command_argument(iarg, optarg)
      if (optarg(1:1) == '-') then
         write (error_unit, '(A,1X,A,1X,A)') 'Option', option, 'requires an argument'
         stop
      end if
   end if
end subroutine

subroutine char_read_optarg(option, optarg)
   character(*), intent(in) :: option
   character(:), allocatable, intent(out) :: optarg

   call get_optarg(option, optarg)
end subroutine

subroutine int_read_optarg(option, optarg, min_value)
! Read the integer argument of option; values below min_value are rejected.
   character(*), intent(in) :: option
   integer(IK), intent(out) :: optarg
   integer(IK), intent(in) :: min_value
   character(:), allocatable :: chararg
   integer(IK) :: stat

   call get_optarg(option, chararg)
   read (chararg, *, iostat=stat) optarg
   if (stat /= 0) then
      write (error_unit, '(A,1X,A,1X,A)') 'Option', option, 'requires an integer argument'
      stop
   end if
   if (optarg < min_value) then
      write (error_unit, '(A,1X,A,1X,A,1X,I0)') 'Option', option, &
            'requires an integer argument of at least', min_value
      stop
   end if
end subroutine

subroutine real_read_optarg(option, optarg)
   character(*), intent(in) :: option
   real(RK), intent(out) :: optarg
   character(:), allocatable :: chararg
   integer(IK) :: stat

   call get_optarg(option, chararg)
   read (chararg, *, iostat=stat) optarg
   if (stat /= 0) then
      write (error_unit, '(A,1X,A,1X,A)') 'Option', option, 'requires a numeric argument'
      stop
   end if
end subroutine

subroutine print_option(head, desc)
! One line of the option list: the option and its argument, then the
! description.
   character(*), intent(in) :: head, desc
   character(18) :: column

   column = head
   write (error_unit, '(2X,A,1X,A)') column, desc
end subroutine

end module
