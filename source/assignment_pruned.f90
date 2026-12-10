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

module assignment_pruned
! Branch-and-bound variant of assignment_local (prune_flag): a greedy descent
! of the assignment tree gives an upper bound of the optimal distance, and a
! subtree is abandoned as soon as the distance accumulated so far plus a
! lower bound of the rest reaches it.
!
! With stereo checks (keepstereo_flag, see assignment_tree) a cost is a
! pair (inverted centers, distance) ranked lexicographically, as in
! assignment_local. The pairs form an ordered group under componentwise
! addition (a + c <= b + c whenever a <= b), so budgets are charged and
! compared exactly as distances are; the lower bound of the rest is (0,
! the distance bound), valid because inversions are never negative. The
! greedy assignment is a valid budget once its inversions are counted.
!
! The greedy assignment must avoid inversions to be useful with stereo: a
! budget of k > 0 inversions admits every branch with fewer than k, whatever
! its distance, so it prunes almost nothing. The plain greedy descent
! ignores the centers and inverts some in nearly every orientation, so with
! checks the descent pairs the first atom of each split part, as the
! searches do, which lets it check the centers along the path, and takes the
! partner that inverts the fewest centers checked at the node, then adds the
! least distance (recur_assign_atoms_greedy_stereo).
use parameters
use permutation
use euclidean
use indexed_list_types
use assignment_tree
use stereo_tags, only: count_inverted_stereo
use assignment_local
implicit none
private
public assign_atoms_greedy
public assign_atoms_local_pruned

contains

pure logical(LK) function cost_lt(inv_a, dist_a, inv_b, dist_b)
! Whether (inv_a, dist_a) < (inv_b, dist_b) lexicographically
   integer(IK), intent(in) :: inv_a, inv_b
   real(RK), intent(in) :: dist_a, dist_b

   cost_lt = inv_a < inv_b .or. (inv_a == inv_b .and. dist_a < dist_b)
end function

recursive subroutine recur_assign_atoms_greedy(coords1, coords2, cache_arrays, &
      node_idx, greedy_map, feasible)
! Greedy descent of the assignment tree: every split part is assigned its
! closest pair of atoms. The result is a valid assignment whose distance
! is an upper bound for the pruned search. When the atoms of a split part
! are not all equivalent (see assignment_tree) the closest pair may be one
! the tree cannot refine; the descent then stops with feasible false and
! greedy_map incomplete (there is no backtracking: the greedy assignment is
! only a bound).
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   type(partmap_t), intent(inout) :: greedy_map
   logical(LK), intent(out) :: feasible

   integer(IK) :: i, idx1, idx2
   integer(IK) :: child_node_idx, split_part_idx
   integer(IK) :: n_item, items_offset
   real(RK) :: min_dist, current_dist
   integer(IK) :: greedy_idx1, greedy_idx2
   integer(IK) :: item1_idx, item2_idx

   feasible = .TRUE.

   do i = 1, size(cache_arrays%nodes(node_idx)%child_indices)
      child_node_idx = cache_arrays%nodes(node_idx)%child_indices(i)
      split_part_idx = cache_arrays%nodes(child_node_idx)%split_part_idx

      n_item = cache_arrays%parts(split_part_idx)%n_item
      items_offset = cache_arrays%parts(split_part_idx)%items_offset

      ! Closest pair of the split part. The indices start at the first pair
      ! so that they stay valid even if no distance compares below huge
      ! (e.g. NaN coordinates).
      min_dist = huge(min_dist)
      greedy_idx1 = 1
      greedy_idx2 = 1

      do idx1 = 1, n_item
         item1_idx = cache_arrays%atomidcs1(items_offset + idx1)
         do idx2 = 1, n_item
            item2_idx = cache_arrays%atomidcs2(items_offset + idx2)

            current_dist = sum((coords1(:, item1_idx) - coords2(:, item2_idx))**2)

            if (current_dist < min_dist) then
               min_dist = current_dist
               greedy_idx1 = idx1
               greedy_idx2 = idx2
            end if
         end do
      end do

      call assign_node_atoms(cache_arrays, child_node_idx, greedy_idx1, greedy_idx2, greedy_map, &
            feasible)
      if (feasible) then
         call recur_assign_atoms_greedy(coords1, coords2, cache_arrays, child_node_idx, &
               greedy_map, feasible)
      end if
      call clear_node_dirs(cache_arrays, child_node_idx)
      if (.not. feasible) return
   end do
end subroutine

recursive subroutine recur_assign_atoms_greedy_stereo(coords1, coords2, cache_arrays, &
      node_idx, greedy_map, n_inverted, feasible, checks)
! Greedy descent of the assignment tree that keeps the handedness: the
! first atom of every split part is paired with the partner whose choice
! inverts the fewest centers checked at the node and, among those, adds the
! least distance (the pairs it fixes, including those of the refinement).
! The pairs of the path are kept on checks%images, so the inversions are
! counted exactly as in the searches and added to n_inverted. There is no
! backtracking: the choices below are not looked at, and if a node has no
! feasible choice the descent stops with feasible false.
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   type(partmap_t), intent(inout) :: greedy_map
   integer(IK), intent(inout) :: n_inverted
   logical(LK), intent(out) :: feasible
   type(stereo_checks_t), intent(inout) :: checks

   integer(IK) :: i, j, child_node_idx, n_before, n_after, best_j, inv, best_inv
   real(RK) :: dist, best_dist
   logical(LK) :: choice_feasible

   feasible = .TRUE.

   do i = 1, size(cache_arrays%nodes(node_idx)%child_indices)
      child_node_idx = cache_arrays%nodes(node_idx)%child_indices(i)
      n_before = greedy_map%n_assigned

      ! Partner of the first atom with the lowest (inversions, distance)
      ! at this node
      best_j = 0
      best_inv = huge(best_inv)
      best_dist = huge(best_dist)
      do j = 1, cache_arrays%parts(cache_arrays%nodes(child_node_idx)%split_part_idx)%n_item
         call assign_node_atoms(cache_arrays, child_node_idx, 1, j, greedy_map, choice_feasible)
         if (choice_feasible) then
            n_after = greedy_map%n_assigned
            dist = sqdistsum(greedy_map%subset(n_before+1:n_after), greedy_map%mapping, coords1, coords2)
            checks%images(greedy_map%subset(n_before+1:n_after)) = &
                  greedy_map%mapping(greedy_map%subset(n_before+1:n_after))
            inv = count_checked(checks, cache_arrays, child_node_idx)
            checks%images(greedy_map%subset(n_before+1:n_after)) = 0
            ! The first feasible choice is kept even if its distance does
            ! not compare below huge (e.g. NaN coordinates)
            if (best_j == 0 .or. cost_lt(inv, dist, best_inv, best_dist)) then
               best_j = j
               best_inv = inv
               best_dist = dist
            end if
         end if
         greedy_map%n_assigned = n_before
         call clear_node_dirs(cache_arrays, child_node_idx)
      end do

      if (best_j == 0) then
         feasible = .FALSE.
         return
      end if

      ! Replay the chosen pair and descend with its pairs on the path
      call assign_node_atoms(cache_arrays, child_node_idx, 1, best_j, greedy_map, choice_feasible)
      n_after = greedy_map%n_assigned
      checks%images(greedy_map%subset(n_before+1:n_after)) = &
            greedy_map%mapping(greedy_map%subset(n_before+1:n_after))
      n_inverted = n_inverted + best_inv
      call recur_assign_atoms_greedy_stereo(coords1, coords2, cache_arrays, child_node_idx, &
            greedy_map, n_inverted, feasible, checks)
      checks%images(greedy_map%subset(n_before+1:n_after)) = 0
      call clear_node_dirs(cache_arrays, child_node_idx)
      if (.not. feasible) return
   end do
end subroutine

subroutine assign_atoms_greedy(coords1, coords2, cache_arrays, mapping1, mapdist, checks, n_inverted)
! Greedy assignment (see recur_assign_atoms_greedy); mapdist is its sum of
! squared distances. If the greedy descent reaches a pair choice the tree
! cannot refine, mapping1 is all zeros and mapdist is huge, so that
! assign_atoms_local_pruned, which takes mapdist as its budget, prunes
! nothing and still finds the optimal assignment.
! With checks, the descent avoids inversions (recur_assign_atoms_greedy_stereo)
! and n_inverted is the number of checked centers it inverts (huge with
! mapdist).
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), dimension(:), allocatable, intent(out) :: mapping1
   real(RK), intent(out) :: mapdist
   type(stereo_checks_t), intent(inout), optional :: checks
   integer(IK), intent(out), optional :: n_inverted
   ! Local variables
   type(partmap_t) :: greedy_map
   logical(LK) :: feasible
   integer(IK) :: greedy_inv

   call submap_init(greedy_map, cache_arrays%n_atom)

   ! Pairs already fixed by the self-consistent partition
   call collect_leaf_assignments(cache_arrays, 1, greedy_map)

   ! Descend from the root node
   greedy_inv = 0
   if (present(checks)) then
      checks%images = 0
      checks%images(greedy_map%subset(:greedy_map%n_assigned)) = &
            greedy_map%mapping(greedy_map%subset(:greedy_map%n_assigned))
      greedy_inv = count_checked(checks, cache_arrays, 1)
      call recur_assign_atoms_greedy_stereo(coords1, coords2, cache_arrays, 1, greedy_map, &
            greedy_inv, feasible, checks)
      checks%images = 0
   else
      call recur_assign_atoms_greedy(coords1, coords2, cache_arrays, 1, greedy_map, feasible)
   end if

   if (.not. feasible) then
      allocate (mapping1(cache_arrays%n_atom))
      mapping1 = 0
      mapdist = huge(mapdist)
      if (present(n_inverted)) n_inverted = huge(n_inverted)
      return
   end if

   mapdist = sqdistsum(greedy_map%subset(:greedy_map%n_assigned), greedy_map%mapping, coords1, coords2)

   call get_mapping(cache_arrays, greedy_map, mapping1)

   if (present(n_inverted)) n_inverted = greedy_inv

   if (RUN_DEBUG_TESTS .and. present(checks)) then
      if (greedy_inv /= count_inverted_stereo(cache_arrays%adjcs1, cache_arrays%adjcs2, checks%stereo, mapping1)) then
         error stop 'assign_atoms_greedy: counted inversions do not match the assignment'
      end if
   end if
end subroutine

function estimate_unassigned_lower_bound(coords1, coords2, cache_arrays, node_idx) result(lower_bound)
! Lower bound of the distance still to be added below node node_idx: each
! atom of molecule 1 in the split part of a child contributes its squared
! distance to the closest atom of molecule 2 in the same part
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   real(RK) :: dist, min_dist, lower_bound
   integer(IK) :: child_idx, split_part_idx, item1_idx, item2_idx
   integer(IK) :: items_offset, n_item
   integer(IK) :: i, j, k

   lower_bound = 0.0_RK

   do i = 1, size(cache_arrays%nodes(node_idx)%child_indices)
      child_idx = cache_arrays%nodes(node_idx)%child_indices(i)
      split_part_idx = cache_arrays%nodes(child_idx)%split_part_idx

      items_offset = cache_arrays%parts(split_part_idx)%items_offset
      n_item = cache_arrays%parts(split_part_idx)%n_item

      do j = 1, n_item
         item1_idx = cache_arrays%atomidcs1(items_offset + j)
         min_dist = huge(min_dist)

         do k = 1, n_item
            item2_idx = cache_arrays%atomidcs2(items_offset + k)
            dist = sum((coords1(:, item1_idx) - coords2(:, item2_idx))**2)

            if (dist < min_dist) then
               min_dist = dist
            end if
         end do

         lower_bound = lower_bound + min_dist
      end do
   end do
end function

recursive subroutine recur_assign_atoms_local_pruned(coords1, coords2, cache_arrays, &
         node_idx, budget_inv, total_budget, best_map, accumulated_inv, accumulated_dist, success, checks)
! Branch-and-bound version of recur_assign_atoms_local. total_budget is an
! upper bound of the optimal total distance; a subtree is abandoned as soon
! as the distance accumulated so far plus a lower bound of the rest
! (estimate_unassigned_lower_bound) reaches it. Pair choices that the tree
! cannot refine (see assignment_tree::assign_node_atoms) are skipped.
! success is false when no feasible assignment within the budget exists
! below this node; it is set on every path.
! Costs are pairs (inverted centers, distance): the budget is (budget_inv,
! total_budget) and the accumulated cost (accumulated_inv,
! accumulated_dist); without checks every inversion count is 0 and this is
! the plain distance search. With checks the pairs of each choice are on
! checks%images while its subtree is searched (see assignment_local).
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   integer(IK), intent(in) :: budget_inv
   real(RK), intent(in) :: total_budget
   type(partmap_t), intent(inout) :: best_map
   integer(IK), intent(inout) :: accumulated_inv
   real(RK), intent(inout) :: accumulated_dist
   logical(LK), intent(out) :: success
   type(stereo_checks_t), intent(inout), optional :: checks

   integer(IK) :: child_node_idx, split_part_idx, i, j, n_own
   integer(IK) :: branch_inv, min_branch_inv, remaining_inv
   type(partmap_t) :: best_branch_map, branch_map
   real(RK) :: branch_dist, min_branch_dist
   logical(LK) :: branch_success, child_success, choice_feasible
   real(RK) :: remaining_budget, lower_bound_estimate

   if (size(cache_arrays%nodes(node_idx)%child_indices) == 0) then
      success = .TRUE.
      return
   end if

   remaining_inv = budget_inv - accumulated_inv
   remaining_budget = total_budget - accumulated_dist

   ! Prune if even the lower bound, (0, lower_bound_estimate), reaches the
   ! budget
   lower_bound_estimate = estimate_unassigned_lower_bound(coords1, coords2, cache_arrays, node_idx)
   if (.not. cost_lt(0_IK, lower_bound_estimate, remaining_inv, remaining_budget)) then
      success = .FALSE.
      return
   end if

   ! Allocated once per call and emptied for each child
   call submap_init(best_branch_map, cache_arrays%n_atom)
   call submap_init(branch_map, cache_arrays%n_atom)

   do i = 1, size(cache_arrays%nodes(node_idx)%child_indices)
      ! Budget exhausted by the previous children
      if (cost_lt(remaining_inv, remaining_budget, 0_IK, 0.0_RK)) then
         success = .FALSE.
         return
      end if

      child_node_idx = cache_arrays%nodes(node_idx)%child_indices(i)
      split_part_idx = cache_arrays%nodes(child_node_idx)%split_part_idx

      min_branch_inv = huge(min_branch_inv)
      min_branch_dist = huge(min_branch_dist)
      branch_success = .FALSE.
      best_branch_map%n_assigned = 0

      ! Pair the first atom of molecule 1 with each atom of molecule 2
      do j = 1, cache_arrays%parts(split_part_idx)%n_item
         branch_map%n_assigned = 0

         ! Individualize the pair and propagate it through the branch
         call assign_node_atoms(cache_arrays, child_node_idx, 1, j, branch_map, choice_feasible)
         if (.not. choice_feasible) then
            call clear_node_dirs(cache_arrays, child_node_idx)
            cycle
         end if

         ! Cost of the pairs fixed at this level, and of the centers they
         ! complete
         n_own = branch_map%n_assigned
         branch_dist = sqdistsum(branch_map%subset(:n_own), branch_map%mapping, coords1, coords2)
         branch_inv = 0
         if (present(checks)) then
            checks%images(branch_map%subset(:n_own)) = branch_map%mapping(branch_map%subset(:n_own))
            branch_inv = count_checked(checks, cache_arrays, child_node_idx)
         end if

         ! Explore the subtree only while within budget
         if (cost_lt(branch_inv, branch_dist, remaining_inv, remaining_budget)) then
            call recur_assign_atoms_local_pruned(coords1, coords2, cache_arrays, &
                  child_node_idx, budget_inv, total_budget, branch_map, branch_inv, branch_dist, &
                  child_success, checks)
            if (child_success) then
               if (cost_lt(branch_inv, branch_dist, min_branch_inv, min_branch_dist)) then
                  min_branch_inv = branch_inv
                  min_branch_dist = branch_dist
                  best_branch_map%n_assigned = 0
                  call submap_merge(best_branch_map, branch_map)
                  branch_success = .TRUE.
               end if
            end if
         end if

         if (present(checks)) checks%images(branch_map%subset(:n_own)) = 0
         call clear_node_dirs(cache_arrays, child_node_idx)
      end do

      ! Any child without a solution within budget fails the whole node
      if (.not. branch_success) then
         success = .FALSE.
         return
      end if

      ! Keep the best choice for this child and charge it to the budget
      call submap_merge(best_map, best_branch_map)
      accumulated_inv = accumulated_inv + min_branch_inv
      accumulated_dist = accumulated_dist + min_branch_dist
      remaining_inv = remaining_inv - min_branch_inv
      remaining_budget = remaining_budget - min_branch_dist
   end do

   success = .not. cost_lt(remaining_inv, remaining_budget, 0_IK, 0.0_RK)
end subroutine

subroutine assign_atoms_local_pruned(coords1, coords2, cache_arrays, mapping1, mapdist, checks, n_inverted)
! Optimal assignment at fixed orientation with branch-and-bound pruning. On
! entry mapdist is an upper bound of the optimal distance (from
! assign_atoms_greedy or a previous assignment); MAPDIST_TOL is added so the
! assignment that attains it is not pruned. On exit mapdist is the optimal
! sum of squared distances.
! With checks, (n_inverted, mapdist) is on entry the cost of a feasible
! assignment, ranked lexicographically, and on exit that of the assignment
! that inverts the fewest checked centers and, among those, has the lowest
! distance (see assignment_local).
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), dimension(:), allocatable, intent(out) :: mapping1
   real(RK), intent(inout) :: mapdist
   type(stereo_checks_t), intent(inout), optional :: checks
   integer(IK), intent(inout), optional :: n_inverted
   ! Local variables
   real(RK) :: total_budget
   integer(IK) :: budget_inv, total_inv
   type(partmap_t) :: best_map
   logical(LK) :: success

   total_budget = mapdist + MAPDIST_TOL
   budget_inv = 0
   if (present(checks)) budget_inv = n_inverted

   call submap_init(best_map, cache_arrays%n_atom)

   ! Pairs already fixed by the self-consistent partition, and the centers
   ! they complete
   call collect_leaf_assignments(cache_arrays, 1, best_map)
   mapdist = sqdistsum(best_map%subset(:best_map%n_assigned), best_map%mapping, coords1, coords2)
   total_inv = 0
   if (present(checks)) then
      checks%images = 0
      checks%images(best_map%subset(:best_map%n_assigned)) = best_map%mapping(best_map%subset(:best_map%n_assigned))
      total_inv = count_checked(checks, cache_arrays, 1)
   end if

   ! Search from the root node
   call recur_assign_atoms_local_pruned(coords1, coords2, cache_arrays, 1, budget_inv, total_budget, &
         best_map, total_inv, mapdist, success, checks)
   if (present(checks)) n_inverted = total_inv

   ! Only fails if MAPDIST_TOL does not cover the rounding of the budget
   ! (the budget is the distance of a feasible assignment, or huge)
   if (.not. success) error stop 'Assignment failed'

   if (RUN_DEBUG_TESTS) then
   block
      integer(IK), dimension(:), allocatable :: check_mapping
      real(RK) :: check_dist
      integer(IK) :: check_inv
      ! mapdist is accumulated branch by branch, separately from the pairs
      ! merged into best_map; both must describe the same assignment
      if (abs(mapdist - sqdistsum(best_map%subset(:best_map%n_assigned), best_map%mapping, &
            coords1, coords2)) > MAPDIST_TOL) then
         error stop 'assign_atoms_local_pruned: accumulated distance does not match the assignment'
      end if
      ! An invalid lower bound (estimate_unassigned_lower_bound) would prune
      ! the optimum and return a worse assignment without failing; the
      ! unpruned search must reach the same distance
      if (present(checks)) then
         call assign_atoms_local(coords1, coords2, cache_arrays, check_mapping, check_dist, checks, check_inv)
         if (check_inv /= total_inv) error stop 'assign_atoms_local_pruned: pruning lost the fewest inversions'
      else
         call assign_atoms_local(coords1, coords2, cache_arrays, check_mapping, check_dist)
      end if
      if (abs(mapdist - check_dist) > MAPDIST_TOL) then
         error stop 'assign_atoms_local_pruned: pruning lost the optimal assignment'
      end if
   end block
   end if

   call get_mapping(cache_arrays, best_map, mapping1)
end subroutine

end module
