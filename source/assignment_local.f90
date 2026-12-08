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

module assignment_local
! Optimal symmetry-corrected assignment at a fixed relative orientation by
! exhaustive depth-first traversal of the assignment tree, solving the
! children of every node independently (the default search; see
! assignment_tree, assignment_pruned for the branch-and-bound variant and
! assignment_stereo for the stereo-preserving one)
use parameters
use permutation
use euclidean
use indexed_list_types
use assignment_tree
implicit none
private
public assign_atoms_local

contains

recursive subroutine recur_assign_atoms_local(coords1, coords2, cache_arrays, &
      node_idx, best_map, accumulated_dist, feasible)
! Depth-first search for the assignment of the subtree of node node_idx
! that minimizes the sum of squared distances at fixed orientation
! (Pseudocode S3). The children of a node are independent: for each child,
! every pair choice of its split part is tried and its subtree solved
! recursively, and the best choice is merged into best_map. The squared
! distances of the best choices are added to accumulated_dist.
! Pair choices that the tree cannot refine (see
! assignment_tree::assign_node_atoms), or whose subtree has a child with no
! feasible choice, are skipped. feasible is false when a child of node_idx
! has no feasible choice at all; best_map and accumulated_dist are then
! incomplete and the caller must discard them.
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   type(partmap_t), intent(inout) :: best_map
   real(RK), intent(inout) :: accumulated_dist
   logical(LK), intent(out) :: feasible

   integer(IK) :: child_node_idx, split_part_idx, i, j
   type(partmap_t) :: best_branch_map, branch_map
   real(RK) :: branch_dist, min_branch_dist
   logical(LK) :: choice_feasible, branch_feasible

   feasible = .TRUE.

   ! Leaves need no work maps
   if (size(cache_arrays%nodes(node_idx)%child_indices) == 0) return

   ! Allocated once per call and emptied for each child
   call submap_init(best_branch_map, cache_arrays%n_atom)
   call submap_init(branch_map, cache_arrays%n_atom)

   do i = 1, size(cache_arrays%nodes(node_idx)%child_indices)
      child_node_idx = cache_arrays%nodes(node_idx)%child_indices(i)
      split_part_idx = cache_arrays%nodes(child_node_idx)%split_part_idx

      min_branch_dist = huge(min_branch_dist)
      best_branch_map%n_assigned = 0
      branch_feasible = .FALSE.

      ! Pair the first atom of molecule 1 with each atom of molecule 2
      do j = 1, cache_arrays%parts(split_part_idx)%n_item
         branch_map%n_assigned = 0

         ! Individualize the pair and propagate it through the branch
         call assign_node_atoms(cache_arrays, child_node_idx, 1, j, branch_map, choice_feasible)

         if (choice_feasible) then
            ! Distance of the pairs fixed at this level
            branch_dist = sqdistsum(branch_map%subset(:branch_map%n_assigned), branch_map%mapping, coords1, coords2)

            ! Add the optimal distance of the subtree
            call recur_assign_atoms_local(coords1, coords2, cache_arrays, &
                  child_node_idx, branch_map, branch_dist, choice_feasible)
         end if

         ! The first feasible choice is kept even if its distance does not
         ! compare below huge (e.g. NaN coordinates)
         if (choice_feasible) then
            if (branch_dist < min_branch_dist .or. .not. branch_feasible) then
               min_branch_dist = branch_dist
               best_branch_map%n_assigned = 0
               call submap_merge(best_branch_map, branch_map)
               branch_feasible = .TRUE.
            end if
         end if

         call clear_node_dirs(cache_arrays, child_node_idx)
      end do

      ! A child without a feasible choice makes the whole node infeasible
      if (.not. branch_feasible) then
         feasible = .FALSE.
         return
      end if

      ! Keep the best choice for this child
      call submap_merge(best_map, best_branch_map)
      accumulated_dist = accumulated_dist + min_branch_dist
   end do
end subroutine

subroutine assign_atoms_local(coords1, coords2, cache_arrays, mapping1, total_dist)
! Optimal assignment at fixed orientation (see recur_assign_atoms_local);
! total_dist is its sum of squared distances
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), dimension(:), allocatable, intent(out) :: mapping1
   real(RK), intent(out) :: total_dist
   ! Local variables
   type(partmap_t) :: best_map
   logical(LK) :: feasible

   call submap_init(best_map, cache_arrays%n_atom)

   ! Pairs already fixed by the self-consistent partition
   call collect_leaf_assignments(cache_arrays, 1, best_map)
   total_dist = sqdistsum(best_map%subset(:best_map%n_assigned), best_map%mapping, coords1, coords2)

   ! Search from the root node
   call recur_assign_atoms_local(coords1, coords2, cache_arrays, 1, best_map, total_dist, feasible)

   ! The pair choices the tree was built with (refinement) are always
   ! feasible, and the search tries every partner
   if (.not. feasible) error stop 'assign_atoms_local: no feasible assignment'

   if (RUN_DEBUG_TESTS) then
      ! total_dist is accumulated branch by branch, separately from the pairs
      ! merged into best_map; both must describe the same assignment
      if (abs(total_dist - sqdistsum(best_map%subset(:best_map%n_assigned), best_map%mapping, &
            coords1, coords2)) > MAPDIST_TOL) then
         error stop 'assign_atoms_local: accumulated distance does not match the assignment'
      end if
   end if

   call get_mapping(cache_arrays, best_map, mapping1)
end subroutine

end module
