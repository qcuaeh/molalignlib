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

module alignment_conformer
use, intrinsic :: iso_fortran_env, only: output_unit
use parameters
use common_types
use str_utils
use random
use chemdata
use permutation
use euclidean
use adjacency
use pruning_atoms
use indexed_list_types
use refinement
use assignment_atoms
use assignment_local
use assignment_pruned
use assignment_global
use assignment_tree, only: stereo_checks_t, build_stereo_checks
use stereo_tags
use registry
use flags
use error_codes
implicit none

contains

subroutine optimize_mapping_conformer( adjcs1, adjcs2, atomtypes, &
      coords1, coords2, min_freq, max_trials, register, error_code, stereo)
! Symmetry-corrected alignment of two conformers (Figure S1 of the paper).
! The assignment tree is built once and the strategy is chosen from its
! shape: when the total number of assignments exceeds min_freq times the
! sum of partial combinations, the stochastic search is used; otherwise
! every assignment is enumerated and scored after optimal superposition.
!
! Stochastic search: coords2 is given a random orientation, the optimal
! assignment at that orientation is found and the pair is iterated
! (superposition, reassignment) until the assignment no longer changes.
! Each local minimum is recorded, and the search stops when the best one
! has been found min_freq times or after max_trials trials (the same
! stopping rules as alignment_atoms::optimize_mapping_atoms).
!
! In both strategies register holds up to size(register%records) distinct
! ranked assignments (the -maxrecords option): the distinct local minima of the
! stochastic search, or the best complete assignments of the exhaustive one.
!
! The assignment at each orientation of the stochastic search is found by
! assignment_local, or by its branch-and-bound variant assignment_pruned
! with prune_flag. When stereo (the tags of adjcs1 and adjcs2, see
! stereo_tags) is given, the tree is built with nesting
! (refinement::nest_t) and both searches check the tagged centers along the
! path (assignment_tree::stereo_checks_t), keeping their handedness
! whenever possible. With stereo the records are ranked by the number of
! centers they invert (mapdiff), then by distance; the exhaustive search
! ranks the same way.
!
! adjcs, atomtypes and coords hold the included atoms only, in a common
! numbering; the atom permutations stored in register use that numbering.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(partition_t), intent(in) :: atomtypes
   real(RK), dimension(:,:), intent(in) :: coords1, coords2
   integer(IK), intent(in) :: min_freq, max_trials
   type(register_t), target, intent(inout) :: register
   integer(IK), intent(out) :: error_code
   type(stereo_t), intent(in), optional :: stereo

   ! Local variables
   integer(IK) :: i, n_inverted, new_n_inverted, n_nested, n_capped
   type(stereo_checks_t) :: checks
   integer(IK), dimension(:), allocatable :: mapping1, new_mapping
   real(RK), dimension(:,:), allocatable :: coords2r
   real(RK), dimension(4) :: rotation, total_rotation
   real(RK) :: mapdist, new_mapdist
   integer(IK) :: steps
   type(array_trees_t) :: cache_arrays

   allocate (coords2r(size(coords2, 1), size(coords2, 2)))

   ! Self-consistent HNA partition and assignment tree, in the array form
   ! used by the searches; with stereo, coupled parts are nested
   call build_tree( adjcs1, adjcs2, atomtypes, cache_arrays, error_code, stereo, checks, &
         n_nested, n_capped)
   if (error_code /= SUCCESS) return

   if (printassigntree_flag) then
      call print_assignment_tree_array( atomtypes, cache_arrays)
      if (present(stereo)) call print_stereo_checks( checks, n_nested, n_capped)
   end if

   call reset_register( register)

   ! Adaptive choice of strategy (see FORCE_EXHAUSTIVE and FORCE_STOCHASTIC)
   if (.not. FORCE_EXHAUSTIVE .and. (FORCE_STOCHASTIC .or. &
         cache_arrays%total_combinations > min_freq*cache_arrays%partial_combinations)) then

      call random_initialize()

      ! Search until the best local minimum has been found min_freq times
      do while (register%records(1)%freq < min_freq)

         ! Random orientation of molecule 2
         coords2r = coords2
         total_rotation = randrotquat()
         call rotate_coords( coords2r, total_rotation)

         ! Optimal assignment at this orientation. With pruning, the greedy
         ! assignment provides the initial budget.
         n_inverted = 0
         if (prune_flag .and. present(stereo)) then
            call assign_atoms_greedy( coords1, coords2r, cache_arrays, mapping1, mapdist, checks, n_inverted)
            call assign_atoms_local_pruned( coords1, coords2r, cache_arrays, mapping1, mapdist, &
                  checks, n_inverted)
         else if (prune_flag) then
            call assign_atoms_greedy( coords1, coords2r, cache_arrays, mapping1, mapdist)
            call assign_atoms_local_pruned( coords1, coords2r, cache_arrays, mapping1, mapdist)
         else if (present(stereo)) then
            call assign_atoms_local( coords1, coords2r, cache_arrays, mapping1, mapdist, checks, n_inverted)
         else
            call assign_atoms_local( coords1, coords2r, cache_arrays, mapping1, mapdist)
         end if

         rotation = least_rotquat( mapping1, coords1, coords2r)
         total_rotation = quatmul( total_rotation, rotation)
         call rotate_coords( coords2r, rotation)
         mapdist = sqdistsum( mapping1, coords1, coords2r)
         steps = 1

         ! Alternate superposition and assignment until the assignment is
         ! stable. The cost of the current assignment after superposition
         ! (its inversions do not change with the rotation) bounds the
         ! pruned search.
         do
            new_n_inverted = 0
            if (prune_flag .and. present(stereo)) then
               new_mapdist = mapdist
               new_n_inverted = n_inverted
               call assign_atoms_local_pruned( coords1, coords2r, cache_arrays, new_mapping, new_mapdist, &
                     checks, new_n_inverted)
            else if (prune_flag) then
               new_mapdist = mapdist
               call assign_atoms_local_pruned( coords1, coords2r, cache_arrays, new_mapping, new_mapdist)
            else if (present(stereo)) then
               call assign_atoms_local( coords1, coords2r, cache_arrays, new_mapping, new_mapdist, &
                     checks, new_n_inverted)
            else
               call assign_atoms_local( coords1, coords2r, cache_arrays, new_mapping, new_mapdist)
            end if
            n_inverted = new_n_inverted
            if (all(mapping1 == new_mapping)) exit
            mapping1 = new_mapping
            rotation = least_rotquat( mapping1, coords1, coords2r)
            total_rotation = quatmul( total_rotation, rotation)
            call rotate_coords( coords2r, rotation)
            mapdist = sqdistsum( mapping1, coords1, coords2r)
            steps = steps + 1
         end do

         ! n_inverted is that of the last assignment, which is mapping1
         call count_trial( register, steps)
         call insert_record_mapping( register, mapping1, total_rotation, n_inverted, mapdist)

         ! Stop after max_trials trials
         if (register%n_trial >= max_trials) exit

      end do

   else

      ! Exhaustive search: the best assignments after superposition, up to
      ! the size of the register, ranked by distance (with stereo, after the
      ! number of inverted centers)
      call assign_atoms_global( coords1, coords2, cache_arrays, register, stereo)

      ! Optimal rotation and distance of each ranked assignment
      do i = 1, register%n_record
         mapping1 = register%records(i)%mapping1
         rotation = least_rotquat( mapping1, coords1, coords2)
         coords2r = coords2
         call rotate_coords( coords2r, rotation)
         register%records(i)%rotation = rotation
         register%records(i)%mapdist = sqdistsum( mapping1, coords1, coords2r)
      end do

   end if
end subroutine

subroutine assign_mapping_conformer( adjcs1, adjcs2, atomtypes, coords1, coords2, mapping1, &
      error_code, stereo)
! Symmetry-corrected assignment of two conformers at their current relative
! orientation (no alignment). With stereo (see optimize_mapping_conformer)
! the handedness of the tagged centers is kept whenever possible.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(partition_t), intent(in) :: atomtypes
   real(RK), dimension(:,:), intent(in) :: coords1, coords2
   integer(IK), dimension(:), allocatable, intent(out) :: mapping1
   integer(IK), intent(out) :: error_code
   type(stereo_t), intent(in), optional :: stereo

   ! Local variables
   type(array_trees_t) :: cache_arrays
   type(stereo_checks_t) :: checks
   real(RK) :: mapdist
   integer(IK) :: n_inverted, n_nested, n_capped

   ! Self-consistent HNA partition and assignment tree, in the array form
   ! used by the searches; with stereo, coupled parts are nested
   call build_tree( adjcs1, adjcs2, atomtypes, cache_arrays, error_code, stereo, checks, &
         n_nested, n_capped)
   if (error_code /= SUCCESS) return

   if (printassigntree_flag) then
      call print_assignment_tree_array( atomtypes, cache_arrays)
      if (present(stereo)) call print_stereo_checks( checks, n_nested, n_capped)
   end if

   if (present(stereo)) then
      call assign_atoms_local( coords1, coords2, cache_arrays, mapping1, mapdist, checks, n_inverted)
   else
      call assign_atoms_local( coords1, coords2, cache_arrays, mapping1, mapdist)
   end if
end subroutine

subroutine build_tree( adjcs1, adjcs2, atomtypes, cache_arrays, error_code, stereo, checks, &
      n_nested, n_capped)
! Assignment tree of the conformer searches (refinement::build_cache_arrays).
! With stereo it is built with nesting on the tags of molecule 1, and checks
! tells at which node each tagged center is checked; n_nested and n_capped
! are the parts nested and those the nesting cap left as siblings.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(partition_t), intent(in) :: atomtypes
   type(array_trees_t), intent(out) :: cache_arrays
   integer(IK), intent(out) :: error_code
   type(stereo_t), intent(in), optional :: stereo
   type(stereo_checks_t), intent(out) :: checks
   integer(IK), intent(out) :: n_nested, n_capped

   n_nested = 0
   n_capped = 0
   if (present(stereo)) then
      call build_cache_arrays( adjcs1, adjcs2, atomtypes, cache_arrays, error_code, &
            stereo%tags1, n_nested, n_capped)
      if (error_code /= SUCCESS) return
      call build_stereo_checks( cache_arrays, stereo, checks)
   else
      call build_cache_arrays( adjcs1, adjcs2, atomtypes, cache_arrays, error_code)
   end if
end subroutine

subroutine print_stereo_checks( checks, n_nested, n_capped)
! Print how many tagged centers the searches check, how many parts the tree
! builder nested, and how many centers are left to the caller
   type(stereo_checks_t), intent(in) :: checks
   integer(IK), intent(in) :: n_nested, n_capped

   write (output_unit, '(A,I0,A,I0,A,I0,A)') 'Stereo centers: ', checks%n_center, ' (nested parts: ', &
         n_nested, ', left by the cap: ', n_capped, ')'
   write (output_unit, '(A,I0)') 'Stereo centers not handled by the search: ', checks%n_unsupported
   write (output_unit, *)
end subroutine

end module
