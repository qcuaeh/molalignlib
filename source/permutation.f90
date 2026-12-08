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

module permutation
! Atom permutations and partial permutations
use, intrinsic :: iso_fortran_env, only: output_unit
use parameters
implicit none

! Partial atom permutation, built by appending assigned pairs.
!   subset(1:n_assigned) lists the assigned atoms of molecule 1, in the
!   order they were added; mapping(i1) is the partner of i1 in molecule 2.
!   Only mapping(subset(1:n_assigned)) is defined. Other entries are
!   stale or uninitialised and must never be read. A complete submap
!   (n_assigned == n_atom) has every entry defined, because no atom is in
!   subset twice, so mapping itself is the permutation; a partial one is
!   exported by scattering the defined entries into a zeroed array.
! Both arrays have fixed capacity n_atom. Pairs are only ever appended and
! an atom is never re-added, so a submap can be rolled back to an earlier
! state by restoring n_assigned, and copied cheaply with submap_merge
! (O(assigned pairs)) instead of intrinsic assignment (O(n_atom)).
type :: partmap_t
   integer(IK) :: n_assigned = 0
   integer(IK), allocatable :: subset(:)
   integer(IK), allocatable :: mapping(:)
end type

abstract interface
   integer function int_f(i)
      use parameters
      integer(IK), intent(in) :: i
   end function
end interface

interface init_array
   module procedure init_array_integer
end interface

contains

integer function identity(i)
! Identity function, for init_array
   integer(IK), intent(in) :: i
   identity = i
end function

subroutine init_array_integer(array, n, f)
! array(i) = f(i), i = 1..n
   integer(IK), dimension(:), allocatable, intent(out) :: array
   integer, intent(in) :: n
   procedure(int_f) :: f
   integer(IK) :: i

   allocate (array(n))

   do i = 1, n
      array(i) = f(i)
   end do
end subroutine

subroutine print_permutation(permutation)
! Write a permutation as a comma-separated list (no line break)
   integer(IK), dimension(:), intent(in) :: permutation
   integer(IK) :: i

   write (output_unit,'(I0)',advance='no') permutation(1)
   do i = 2, size(permutation)
      write (output_unit,'(",",I0)',advance='no') permutation(i)
   end do
end subroutine

function inverse_permutation(permutation)
   integer(IK), dimension(:), intent(in) :: permutation
   integer(IK), dimension(:), allocatable :: inverse_permutation
   ! Local variables
   integer(IK) :: i

   allocate (inverse_permutation(size(permutation)))

   do i = 1, size(permutation)
      inverse_permutation(permutation(i)) = i
   end do
end function

logical(LK) function is_permutation(perm) result(isperm)
   implicit none
   integer(IK), dimension(:), intent(in) :: perm
   logical(LK) :: seen(size(perm))
   integer(IK) :: n, i

   n = size(perm)
   seen = .FALSE.
   isperm = .TRUE.

   do i = 1, n
      if (perm(i) < 1 .or. perm(i) > n) then
         isperm = .FALSE.
         return
      end if
      if (seen(perm(i))) then
         isperm = .FALSE.
         return
      end if
      seen(perm(i)) = .TRUE.
   end do
end function

subroutine submap_init(submap, full_size)
! Allocate an empty submap. Call it once per (unallocated) object; to reuse
! an initialised submap just set n_assigned = 0. No array is filled:
! only entries listed in subset are ever read.
   type(partmap_t), intent(inout) :: submap
   integer(IK), intent(in) :: full_size

   allocate (submap%subset(full_size), submap%mapping(full_size))
   submap%n_assigned = 0
end subroutine

subroutine submap_add(submap, i1, i2)
! Append the pair (i1, i2)
   type(partmap_t), intent(inout) :: submap
   integer(IK), intent(in) :: i1, i2
   integer(IK) :: n

   if (RUN_DEBUG_TESTS) then
   block
      integer(IK) :: i
      do i = 1, submap%n_assigned
         if (submap%subset(i) == i1) then
            error stop 'Index i1 is already in subset'
         end if
      end do
      do i = 1, submap%n_assigned
         if (submap%mapping(submap%subset(i)) == i2) then
            error stop 'Index i2 is already assigned'
         end if
      end do
   end block
   end if

   n = submap%n_assigned + 1
   submap%subset(n) = i1
   submap%mapping(i1) = i2
   submap%n_assigned = n
end subroutine

subroutine submap_merge(submap, other_subperm)
! Append all pairs of other_subperm to submap
   type(partmap_t), intent(inout) :: submap
   type(partmap_t), intent(in) :: other_subperm
   integer(IK) :: i, i1, i2

   do i = 1, other_subperm%n_assigned
      i1 = other_subperm%subset(i)
      i2 = other_subperm%mapping(i1)
      call submap_add(submap, i1, i2)
   end do
end subroutine

! Original at https://people.sc.fsu.edu/~jburkardt/f_src/subset/subset.f90
subroutine perm1_next3 ( n, p, more, rank )

!*****************************************************************************80
!
!! perm1_next3() computes permutations of (1,...,N).
!
!  Discussion:
!
!    The routine is initialized by calling with MORE = TRUE, in which case
!    it returns the identity permutation.
!
!    If the routine is called with MORE = FALSE, then the successor of the
!    input permutation is computed.
!
!    Trotter's algorithm is used.
!
!  Licensing:
!
!    This code is distributed under the MIT license.
!
!  Modified:
!
!    09 November 2018
!
!  Author:
!
!    Original Fortran77 version by Hale Trotter,
!    This version by John Burkardt
!
!  Reference:
!
!    Hale Trotter,
!    Algorithm 115:
!    PERM,
!    Communications of the Association for Computing Machinery,
!    Volume 5, 1962, pages 434-435.
!
!  Parameters:
!
!    Input, integer N, the number of objects being permuted.
!
!    Input/output, integer P(N), the permutation, in standard
!    index form.  If MORE is TRUE, then P is assumed to contain the
!    "previous" permutation, and on P(I) is the value
!    of the I-th object under the next permutation.
!    Otherwise, P will be set to the "first" permutation.
!
!    Input/output, logical MORE.
!    Set MORE = FALSE before first calling this routine.
!    MORE will be reset to TRUE and a permutation will be returned.
!    Each new call produces a new permutation until MORE is returned FALSE.
!
!    Input/output, integer RANK, the rank of the current permutation.
!

  integer(IK) n
  integer(IK) i
  integer(IK) m2
  logical(LK) more
  integer(IK) n2
  integer(IK) p(n)
  integer(IK) q
  integer(IK) rank
  integer(IK) s
  integer(IK) t

  if ( .not. more ) then
    do i = 1, n
      p(i) = i
    end do
    more = .TRUE.
    rank = 1
  else
    n2 = n
    m2 = rank
    s = n
    do
      q = mod ( m2, n2 )
      t = mod ( m2, 2 * n2 )
      if ( q /= 0 ) then
        exit
      end if
      if ( t == 0 ) then
        s = s - 1
      end if
      m2 = m2 / n2
      n2 = n2 - 1
      if ( n2 == 0 ) then
        do i = 1, n
          p(i) = i
        end do
        more = .FALSE.
        rank = 1
        exit
      end if
    end do
    if ( n2 /= 0 ) then
      if ( q == t ) then
        s = s - q
      else
        s = s + q - n2
      end if
!
!  Swap.
!
      t      = p(s)
      p(s)   = p(s+1)
      p(s+1) = t
      rank = rank + 1
    end if
  end if

  return
end subroutine

end module
