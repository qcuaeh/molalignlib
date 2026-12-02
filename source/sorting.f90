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

module sorting
use parameters

implicit none

private
public quicksort
public sort_pairs
public insertion_sort
public is_sorted

interface quicksort
   module procedure int_quicksort
   module procedure real_quicksort
   module procedure int_quicksort_all
   module procedure real_quicksort_all
end interface

contains

subroutine insertion_sort(x)
! Sort a short integer array in increasing order. For a handful of entries,
! such as HNA signatures (at most MAX_COORDNUM), insertion sort needs fewer
! operations than quicksort and no recursion.
   integer(IK), intent(inout) :: x(:)
   integer(IK) :: i, j, xi

   do i = 2, size(x)
      xi = x(i)
      j = i - 1
      do while (j >= 1)
         if (x(j) <= xi) exit
         x(j + 1) = x(j)
         j = j - 1
      end do
      x(j + 1) = xi
   end do
end subroutine

logical(LK) function is_sorted(x)
! Whether x is in increasing order (true for fewer than two entries)
   integer(IK), intent(in) :: x(:)

   is_sorted = all(x(2:) >= x(:size(x) - 1))
end function

subroutine int_quicksort_all(x)
   integer(IK), intent(inout) :: x(:)
   call int_quicksort(x, 1, size(x))
end subroutine

subroutine real_quicksort_all(x)
   real(RK), intent(inout) :: x(:)
   call real_quicksort(x, 1, size(x))
end subroutine

recursive subroutine int_quicksort(x, m, n)
   integer(IK), intent(in) :: m, n
   integer(IK), intent(inout) :: x(:)

   integer(IK) :: i, j
   integer(IK) :: xi, xp

   xp = x((m+n)/2)
   i = m
   j = n

   do
      do while (x(i) < xp)
         i = i + 1
      end do
      do while (xp < x(j))
         j = j - 1
      end do
      if (i >= j) exit
      xi = x(i); x(i) = x(j); x(j) = xi
      i = i + 1
      j = j - 1
   end do

   if (m < i-1) call int_quicksort(x, m, i-1)
   if (j+1 < n) call int_quicksort(x, j+1, n)
end subroutine

recursive subroutine real_quicksort(x, m, n)
   integer(IK), intent(in) :: m, n
   real(RK), intent(inout) :: x(:)

   integer(IK) :: i, j
   real(RK) :: xi, xp

   xp = x((m+n)/2)
   i = m
   j = n

   do
      do while (x(i) < xp)
         i = i + 1
      end do
      do while (xp < x(j))
         j = j - 1
      end do
      if (i >= j) exit
      xi = x(i); x(i) = x(j); x(j) = xi
      i = i + 1
      j = j - 1
   end do

   if (m < i-1) call real_quicksort(x, m, i-1)
   if (j+1 < n) call real_quicksort(x, j+1, n)
end subroutine

subroutine sort_pairs(pairs)
! Sort the columns of pairs lexicographically (bubble sort; lists are short)
   integer(IK), dimension(:,:), intent(inout) :: pairs
   integer(IK) :: n, i, j, temp1, temp2
   logical(LK) :: swapped

   n = size(pairs, 2)

   do i = n, 2, -1
      swapped = .FALSE.
      do j = 1, i - 1
         if (pairs(1, j) > pairs(1, j + 1) .or. &
             (pairs(1, j) == pairs(1, j + 1) .and. pairs(2, j) > pairs(2, j + 1))) then
            temp1 = pairs(1, j)
            temp2 = pairs(2, j)
            pairs(1, j) = pairs(1, j + 1)
            pairs(2, j) = pairs(2, j + 1)
            pairs(1, j + 1) = temp1
            pairs(2, j + 1) = temp2
            swapped = .TRUE.
         end if
      end do
      if (.not. swapped) exit
   end do
end subroutine

end module
