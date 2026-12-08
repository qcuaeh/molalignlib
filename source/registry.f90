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
use, intrinsic :: iso_fortran_env, only: output_unit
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
public insert_record_group
public print_records
public allocate_register
public reset_register
public group_table_t
public reset_group_table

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
   integer(IK) :: n_trial
   integer(IK) :: n_record  ! occupied records
   type(record_t), dimension(:), allocatable :: records
end type

! Every group of minima (set of differing bonds) visited by the isomer
! search, however low it ranks, so that a group dropped from a full register
! keeps its visit count and best distance (see insert_record_group). Its
! permutation is not kept: a group can only enter the register again with
! a visit that improves its best distance, and that visit brings its own
! permutation. The table holds at most one group per trial.
type :: group_t
   integer(IK) :: hash
   integer(IK) :: freq         ! times the group was found
   real(RK) :: steps           ! mean number of minimization steps
   real(RK) :: mapdist         ! best sum of squared distances
   integer(IK), dimension(:,:), allocatable :: moldiffs  ! sorted [2, n]
end type

! Open-addressing hash table of groups keyed on their sorted moldiffs:
! slots holds 0 (empty) or the index of a group, probed linearly; its size
! is a power of two kept at least twice the number of groups.
type :: group_table_t
   integer(IK) :: n_group = 0
   integer(IK), dimension(:), allocatable :: slots
   type(group_t), dimension(:), allocatable :: groups
end type

! Initial number of slots of a group table (a power of two)
integer(IK), parameter :: GROUP_TABLE_MIN_SLOTS = 1024

! Modulus (2**31 - 1, prime) and multiplier of the polynomial hash of
! moldiffs. Every intermediate value stays below 2**51, so it is computed
! exactly in HASH_KIND without relying on integer overflow.
integer, parameter :: HASH_KIND = selected_int_kind(18)
integer(HASH_KIND), parameter :: HASH_MODULUS = 2147483647_HASH_KIND
integer(HASH_KIND), parameter :: HASH_MULTIPLIER = 1000003_HASH_KIND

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

   register%n_record = 0
   register%n_trial = 0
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
   integer(IK) :: i, insert_pos
   logical(LK) :: opened

   register%n_trial = register%n_trial + 1
   register%total_steps = register%total_steps + steps

   ! Known permutation
   do i = 1, register%n_record
      record => register%records(i)
      if (all(mapping1 == record%mapping1)) then
         call count_visit(record, steps)
         return
      end if
   end do

   ! New permutation
   insert_pos = rank_position(register, mapdiff, mapdist)
   call open_slot(register, insert_pos, opened)
   if (.not. opened) return

   record => register%records(insert_pos)
   record%mapping1 = mapping1
   record%freq = 1
   record%mapdiff = mapdiff
   record%mapdist = mapdist
   record%rotation = rotation
   record%steps = steps
end subroutine

subroutine insert_record_group(register, table, moldiffs, mapping1, steps, rotation, mapdist)
! As insert_record_mapping, but minima are grouped by the set of differing
! bonds moldiffs (sorted, as find_differing_bonds returns it) instead of by
! permutation. A group keeps the permutation with the lowest mapdist, and is
! moved to its new rank when it improves.
!
! Every group is also counted in table, which is never truncated, so the
! frequency and best distance of a group do not depend on the size of the
! register: a group dropped from a full register keeps counting its visits
! and, when a better visit brings it back, re-enters with its whole count.
! The register therefore always holds the first size(register%records)
! groups that an unbounded register would hold, with the same frequencies,
! and the search, which stops on records(1)%freq, makes the same trials
! whatever the number of records requested.
   type(register_t), target, intent(inout) :: register
   type(group_table_t), target, intent(inout) :: table
   integer(IK), dimension(:,:), intent(in) :: moldiffs
   integer(IK), dimension(:), intent(in) :: mapping1
   integer(IK), intent(in) :: steps
   real(RK), intent(in) :: rotation(4)
   real(RK), intent(in) :: mapdist
   ! Local variables
   type(group_t), pointer :: group
   type(record_t), pointer :: record
   integer(IK) :: i, pos, insert_pos, mapdiff, group_idx
   logical(LK) :: is_new, improved, opened

   register%n_trial = register%n_trial + 1
   register%total_steps = register%total_steps + steps

   mapdiff = size(moldiffs, 2)

   ! Count the visit in the table
   call find_or_add_group(table, moldiffs, group_idx, is_new)
   group => table%groups(group_idx)
   if (is_new) then
      group%freq = 1
      group%steps = steps
      group%mapdist = mapdist
      improved = .TRUE.
   else
      group%freq = group%freq + 1
      group%steps = group%steps + (steps - group%steps)/group%freq
      improved = mapdist < group%mapdist
      if (improved) group%mapdist = mapdist
   end if

   ! Record of the group in the register, if it is there
   pos = 0
   do i = 1, register%n_record
      if (register%records(i)%mapdiff /= mapdiff) cycle
      if (any(register%records(i)%moldiffs /= moldiffs)) cycle
      pos = i
      exit
   end do

   if (pos > 0) then
      if (.not. improved) then
         register%records(pos)%freq = group%freq
         register%records(pos)%steps = group%steps
         return
      end if
      ! Removing the record first leaves a free slot, so it always fits back
      call remove_record(register, pos)
   else if (.not. improved) then
      ! A group outside the register that does not improve still ranks
      ! below every record of a full register (the register only drops
      ! records when full, and stays full afterwards)
      register%overflow = .TRUE.
      return
   end if

   ! New group, or a better permutation of a group: insert it at its rank
   insert_pos = rank_position(register, mapdiff, group%mapdist)
   call open_slot(register, insert_pos, opened)
   if (.not. opened) return

   record => register%records(insert_pos)
   record%mapping1 = mapping1
   record%freq = group%freq
   record%moldiffs = moldiffs
   record%mapdiff = mapdiff
   record%mapdist = group%mapdist
   record%rotation = rotation
   record%steps = group%steps
end subroutine

subroutine reset_group_table(table)
! Empty table (also allocates it on first use)
   type(group_table_t), intent(inout) :: table

   table%n_group = 0
   if (allocated(table%slots)) deallocate(table%slots)
   if (allocated(table%groups)) deallocate(table%groups)
   allocate(table%slots(GROUP_TABLE_MIN_SLOTS))
   allocate(table%groups(GROUP_TABLE_MIN_SLOTS/2))
   table%slots = 0
end subroutine

subroutine find_or_add_group(table, moldiffs, group_idx, is_new)
! Index in table%groups of the group with the set of differing bonds
! moldiffs; a new group is appended (with only its key set) when there is
! none, and is_new is then true. The table grows as needed.
   type(group_table_t), intent(inout) :: table
   integer(IK), dimension(:,:), intent(in) :: moldiffs
   integer(IK), intent(out) :: group_idx
   logical(LK), intent(out) :: is_new
   ! Local variables
   integer(IK) :: hash, slot

   if (.not. allocated(table%slots)) call reset_group_table(table)

   hash = moldiffs_hash(moldiffs)
   slot = home_slot(hash, size(table%slots))

   do
      group_idx = table%slots(slot)
      if (group_idx == 0) exit
      if (same_group(table%groups(group_idx), hash, moldiffs)) then
         is_new = .FALSE.
         return
      end if
      slot = next_slot(slot, size(table%slots))
   end do

   ! Not found: keep the load factor at most 1/2, which may move the slot
   if (2*(table%n_group + 1) > size(table%slots)) then
      call grow_group_table(table)
      slot = home_slot(hash, size(table%slots))
      do while (table%slots(slot) /= 0)
         slot = next_slot(slot, size(table%slots))
      end do
   end if

   table%n_group = table%n_group + 1
   group_idx = table%n_group
   table%slots(slot) = group_idx
   table%groups(group_idx)%hash = hash
   table%groups(group_idx)%moldiffs = moldiffs
   is_new = .TRUE.
end subroutine

subroutine grow_group_table(table)
! Double the slots (rehashing from the stored hashes) and the group
! storage, moving the keys rather than copying them
   type(group_table_t), intent(inout) :: table
   ! Local variables
   type(group_t), dimension(:), allocatable :: new_groups
   integer(IK) :: i, slot, n_slot

   n_slot = 2*size(table%slots)
   deallocate(table%slots)
   allocate(table%slots(n_slot))
   table%slots = 0

   do i = 1, table%n_group
      slot = home_slot(table%groups(i)%hash, n_slot)
      do while (table%slots(slot) /= 0)
         slot = next_slot(slot, n_slot)
      end do
      table%slots(slot) = i
   end do

   if (size(table%groups) < n_slot/2) then
      allocate(new_groups(n_slot/2))
      do i = 1, table%n_group
         new_groups(i)%hash = table%groups(i)%hash
         new_groups(i)%freq = table%groups(i)%freq
         new_groups(i)%steps = table%groups(i)%steps
         new_groups(i)%mapdist = table%groups(i)%mapdist
         call move_alloc(table%groups(i)%moldiffs, new_groups(i)%moldiffs)
      end do
      call move_alloc(new_groups, table%groups)
   end if
end subroutine

pure function moldiffs_hash(moldiffs) result(hash)
! Polynomial hash of the number of differing bonds and their atom indices,
! modulo HASH_MODULUS, so 0 <= hash < 2**31 - 1
   integer(IK), dimension(:,:), intent(in) :: moldiffs
   integer(IK) :: hash
   ! Local variables
   integer(HASH_KIND) :: h
   integer(IK) :: j

   h = modulo(int(size(moldiffs, 2), HASH_KIND), HASH_MODULUS)
   do j = 1, size(moldiffs, 2)
      h = modulo(h*HASH_MULTIPLIER + int(moldiffs(1, j), HASH_KIND), HASH_MODULUS)
      h = modulo(h*HASH_MULTIPLIER + int(moldiffs(2, j), HASH_KIND), HASH_MODULUS)
   end do
   hash = int(h, IK)
end function

pure function home_slot(hash, n_slot) result(slot)
! First slot probed for hash; n_slot is a power of two
   integer(IK), intent(in) :: hash, n_slot
   integer(IK) :: slot

   slot = iand(hash, n_slot - 1) + 1
end function

pure function next_slot(slot, n_slot) result(next)
! Slot probed after slot (linear probing, wrapping around)
   integer(IK), intent(in) :: slot, n_slot
   integer(IK) :: next

   next = slot + 1
   if (next > n_slot) next = 1
end function

pure logical(LK) function same_group(group, hash, moldiffs)
! Whether group has the set of differing bonds moldiffs (whose hash is hash)
   type(group_t), intent(in) :: group
   integer(IK), intent(in) :: hash
   integer(IK), dimension(:,:), intent(in) :: moldiffs

   same_group = .FALSE.
   if (group%hash /= hash) return
   if (size(group%moldiffs, 2) /= size(moldiffs, 2)) return
   same_group = all(group%moldiffs == moldiffs)
end function

subroutine count_visit(record, steps)
! Count one more trial that ended at record, updating its running mean of
! minimization steps
   type(record_t), intent(inout) :: record
   real(RK), intent(in) :: steps

   record%freq = record%freq + 1
   record%steps = record%steps + (steps - record%steps)/record%freq
end subroutine

pure function rank_position(register, mapdiff, mapdist) result(pos)
! Position of a new record among the occupied ones, ranked by mapdiff and
! then by mapdist: before the first record it beats, after all records it
! ties with. n_record + 1 when it beats none.
   type(register_t), intent(in) :: register
   integer(IK), intent(in) :: mapdiff
   real(RK), intent(in) :: mapdist
   integer(IK) :: pos
   ! Local variables
   integer(IK) :: i

   pos = register%n_record + 1
   do i = 1, register%n_record
      if (mapdiff < register%records(i)%mapdiff .or. &
          (mapdiff == register%records(i)%mapdiff .and. &
           mapdist < register%records(i)%mapdist)) then
         pos = i
         return
      end if
   end do
end function

subroutine open_slot(register, pos, opened)
! Free slot pos (from rank_position) for a new record and count it, moving
! the records from pos on one place down; if the register is full the last
! record is dropped. When pos is past the end, the new record ranks below a
! full register and does not fit: opened is false and nothing moves. Both
! cases where a minimum is lost set register%overflow.
   type(register_t), intent(inout) :: register
   integer(IK), intent(in) :: pos
   logical(LK), intent(out) :: opened
   ! Local variables
   integer(IK) :: j

   opened = pos <= size(register%records)
   if (.not. opened) then
      register%overflow = .TRUE.
      return
   end if

   do j = min(register%n_record, size(register%records) - 1), pos, -1
      register%records(j + 1) = register%records(j)
   end do

   if (register%n_record < size(register%records)) then
      register%n_record = register%n_record + 1
   else
      register%overflow = .TRUE.
   end if
end subroutine

subroutine remove_record(register, pos)
! Remove occupied record pos, moving the records after it one place up
   type(register_t), intent(inout) :: register
   integer(IK), intent(in) :: pos
   ! Local variables
   integer(IK) :: j

   do j = pos, register%n_record - 1
      register%records(j) = register%records(j + 1)
   end do
   register%n_record = register%n_record - 1
end subroutine

subroutine print_records(register)
! Print the ranked minima and the search statistics
   type(register_t), intent(in) :: register
   type(record_t) :: record
   character(:), allocatable :: line
   integer(IK) :: i

   line = repeat('-', 39)
   write (output_unit, '(2x,a,4x,a,5x,a,4x,a,5x,a,6x,a)') '#', 'Freq', 'Steps', 'Δadj', 'Δxyz'
   write (output_unit, '(a)') line
   do i = 1, register%n_record
      record = register%records(i)
      write (output_unit, '(i3,4x,i4,4x,f5.1,3x,i4,4x,f8.4)') &
         i, record%freq, record%steps, record%mapdiff, record%mapdist
   end do
   write (output_unit, '(a)') line

   write (output_unit, *)
   write (output_unit, '(a,1x,i0)') 'Random trials:', register%n_trial
   write (output_unit, '(a,1x,i0)') 'Minimization steps:', register%total_steps

   if (register%overflow) then
      write (output_unit, '(a,1x,i0)') 'Visited local minima: >', register%n_record
   else
      write (output_unit, '(a,1x,i0)') 'Visited local minima:', register%n_record
   end if

   write (output_unit, *)
end subroutine

end module
