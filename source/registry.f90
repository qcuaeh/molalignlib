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

module registry
! Registry of the distinct local minima found by the stochastic search,
! or of the best assignments found by the exhaustive conformer search,
! ranked by adjacency difference and then by squared distance
use parameters
use permutation
use adjacency
use euclidean
use sorting
implicit none
private

public record_t
public register_t
public insert_record_mapping
public insert_record_moldiff
public print_records
public allocate_register
public reset_register

type :: record_t
   integer(IK) :: freq         ! times the minimum was found
   integer(IK) :: mapdiff      ! adjacency difference
   real(RK) :: mapdist         ! sum of squared distances
   real(RK) :: steps           ! mean number of minimization steps
   real(RK) :: rotation(4)
   integer(IK), dimension(:), allocatable :: mapping1
   integer(IK), dimension(:,:), allocatable :: moldiffs  ! differing bonds [2, n]
end type

type :: register_t
   logical(LK) :: overflow     ! some minimum did not fit in records
   integer(IK) :: total_steps
   integer(IK) :: n_trials
   integer(IK) :: n_records  ! occupied records
   type(record_t), dimension(:), allocatable :: records
end type

contains

subroutine allocate_register(register, max_records)
   type(register_t), intent(inout) :: register
   integer(IK), intent(in) :: max_records

   if (max_records < 1) then
      error stop 'max_records is less than 1'
   end if

   allocate (register%records(max_records))
end subroutine

subroutine reset_register(register)
   type(register_t), intent(inout) :: register

   register%n_records = 0
   register%n_trials = 0
   register%total_steps = 0
   register%overflow = .FALSE.
   register%records%freq = 0
   register%records%steps = 0
   register%records%mapdiff = huge(register%records(1)%mapdiff)
   register%records%mapdist = huge(register%records(1)%mapdist)
end subroutine

subroutine insert_record_mapping(register, mapping1, steps, rotation, mapdiff, mapdist)
! Count a trial that ended at mapping1. A known permutation only updates its
! frequency and mean steps; a new one is inserted in rank order (mapdiff,
! then mapdist), dropping the last record if the register is full.
   type(register_t), target, intent(inout) :: register
   integer(IK), dimension(:), intent(in) :: mapping1
   real(RK), intent(in) :: steps, rotation(4)
   integer(IK), intent(in) :: mapdiff
   real(RK), intent(in) :: mapdist
   ! Local variables
   type(record_t), pointer :: record
   integer(IK) :: i, j, insert_pos

   register%n_trials = register%n_trials + 1
   register%total_steps = register%total_steps + steps

   ! Known permutation
   do i = 1, register%n_records
      record => register%records(i)
      if (all(mapping1 == record%mapping1)) then
         record%freq = record%freq + 1
         record%steps = record%steps + (steps - record%steps)/record%freq
         return
      end if
   end do

   ! Rank of the new permutation
   insert_pos = register%n_records + 1
   do i = 1, register%n_records
      record => register%records(i)
      if (mapdiff < record%mapdiff) then
         insert_pos = i
         exit
      else if (mapdiff == record%mapdiff) then
         if (mapdist < record%mapdist) then
            insert_pos = i
            exit
         end if
      end if
   end do

   if (insert_pos <= size(register%records)) then
      ! Make room (if full, the last record is dropped)
      do j = min(register%n_records, size(register%records) - 1), insert_pos, -1
         register%records(j + 1) = register%records(j)
      end do

      record => register%records(insert_pos)
      record%mapping1 = mapping1
      record%freq = 1
      record%mapdiff = mapdiff
      record%mapdist = mapdist
      record%rotation = rotation
      record%steps = steps

      if (register%n_records < size(register%records)) then
         register%n_records = register%n_records + 1
      else
         register%overflow = .TRUE.
      end if
   else
      register%overflow = .TRUE.
   end if
end subroutine

subroutine insert_record_moldiff(register, moldiffs, mapping1, steps, rotation, mapdist)
! As insert_record_mapping, but minima are grouped by the set of differing
! bonds moldiffs instead of by permutation. A group keeps the permutation
! with the lowest mapdist, and is moved to its new rank when it improves.
   type(register_t), target, intent(inout) :: register
   integer(IK), dimension(:,:), intent(in) :: moldiffs
   integer(IK), dimension(:), intent(in) :: mapping1
   integer(IK), intent(in) :: steps
   real(RK), intent(in) :: rotation(4)
   real(RK), intent(in) :: mapdist
   type(record_t), pointer :: record
   type(record_t) :: temp_record
   integer(IK) :: i, j, insert_pos, mapdiff, match_pos
   logical(LK) :: bonds_match, found_match

   register%n_trials = register%n_trials + 1
   register%total_steps = register%total_steps + steps

   mapdiff = size(moldiffs, 2)
   found_match = .FALSE.
   match_pos = 0

   do i = 1, register%n_records
      record => register%records(i)

      if (mapdiff == record%mapdiff) then
         bonds_match = all(moldiffs(1, :) == record%moldiffs(1, :)) .and. &
                       all(moldiffs(2, :) == record%moldiffs(2, :))

         if (bonds_match) then
            found_match = .TRUE.
            match_pos = i
            record%freq = record%freq + 1
            record%steps = record%steps + (steps - record%steps)/record%freq

            if (mapdist < record%mapdist) then
               temp_record = record
               temp_record%mapping1 = mapping1
               temp_record%mapdist = mapdist
               temp_record%rotation = rotation

               do j = i, register%n_records - 1
                  register%records(j) = register%records(j + 1)
               end do
               register%n_records = register%n_records - 1

               insert_pos = register%n_records + 1
               do j = 1, register%n_records
                  if (mapdiff < register%records(j)%mapdiff .or. &
                      (mapdiff == register%records(j)%mapdiff .and. &
                       mapdist < register%records(j)%mapdist)) then
                     insert_pos = j
                     exit
                  end if
               end do

               if (insert_pos <= size(register%records)) then
                  do j = min(register%n_records, size(register%records) - 1), insert_pos, -1
                     register%records(j + 1) = register%records(j)
                  end do

                  register%records(insert_pos) = temp_record

                  if (register%n_records < size(register%records)) then
                     register%n_records = register%n_records + 1
                  else
                     register%overflow = .TRUE.
                  end if
               else
                  register%overflow = .TRUE.
               end if
            end if
            return
         end if
      end if
   end do

   insert_pos = register%n_records + 1
   do i = 1, register%n_records
      if (mapdiff < register%records(i)%mapdiff .or. &
          (mapdiff == register%records(i)%mapdiff .and. &
           mapdist < register%records(i)%mapdist)) then
         insert_pos = i
         exit
      end if
   end do

   if (insert_pos <= size(register%records)) then
      do j = min(register%n_records, size(register%records) - 1), insert_pos, -1
         register%records(j + 1) = register%records(j)
      end do

      record => register%records(insert_pos)
      record%mapping1 = mapping1
      record%freq = 1
      record%moldiffs = moldiffs
      record%mapdiff = mapdiff
      record%mapdist = mapdist
      record%rotation = rotation
      record%steps = steps

      if (register%n_records < size(register%records)) then
         register%n_records = register%n_records + 1
      else
         register%overflow = .TRUE.
      end if
   else
      register%overflow = .TRUE.
   end if
end subroutine

subroutine print_records(register)
! Print the ranked minima and the search statistics
   type(register_t), intent(in) :: register
   type(record_t) :: record
   character(:), allocatable :: line
   integer(IK) :: i

   line = repeat('-', 39)
   write (stdout, '(2x,a,4x,a,5x,a,4x,a,5x,a,6x,a)') '#', 'Freq', 'Steps', 'Δadj', 'Δxyz'
   write (stdout, '(a)') line
   do i = 1, register%n_records
      record = register%records(i)
      write (stdout, '(i3,4x,i4,4x,f5.1,3x,i4,4x,f8.4)') &
         i, record%freq, record%steps, record%mapdiff, record%mapdist
   end do
   write (stdout, '(a)') line

   write (stdout, *)
   write (stdout, '(a,1x,i0)') 'Random trials:', register%n_trials
   write (stdout, '(a,1x,i0)') 'Minimization steps:', register%total_steps

   if (register%overflow) then
      write (stdout, '(a,1x,i0)') 'Visited local minima: >', register%n_records
   else
      write (stdout, '(a,1x,i0)') 'Visited local minima:', register%n_records
   end if

   write (stdout, *)
end subroutine

end module
