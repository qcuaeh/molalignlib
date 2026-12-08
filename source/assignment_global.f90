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

module assignment_global
! Orientation-independent exhaustive search of the assignment tree: every
! complete assignment is scored after optimal superposition, so it is only
! used when the tree has few complete assignments (see
! alignment_conformer::optimize_mapping_conformer)
use parameters
use permutation
use euclidean
use indexed_list_types
use registry
use stereo_tags
use assignment_tree
implicit none
private
public assign_atoms_global

contains

recursive subroutine recur_assign_atoms_global(coords1, coords2, cache_arrays, &
      node_idx, this_map, register, stereo)
! Exhaustive enumeration of complete assignments: every pair choice of the
! split part of node node_idx is combined with every choice of the nodes
! after it, and each complete assignment is scored by its sum of squared
! distances after optimal superposition. Nodes are numbered in preorder and
! every node but the root has a split part (see indexed_list_types), so
! walking nodes 2..size(nodes) in order individualizes every
! split part after the node that creates it. The cost is the product of
! the branch possibilities, so this is only used when that product is small
! compared with their sum (adaptive alignment strategy).
! Every complete assignment that ranks among the best size(register%records)
! found so far is inserted in register (ranked by mapdiff, then by mapdist;
! ties keep the earlier assignment first), so the search yields as many
! ranked candidates as the register holds. mapdiff is 0, or with stereo the
! number of centers the assignment inverts (stereo_tags::count_inverted_centers,
! on the bond graphs of cache_arrays). The rotation of the records is not
! set here. Pair choices that the tree cannot refine (see
! assignment_tree::assign_node_atoms) are skipped.
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   type(partmap_t), intent(inout) :: this_map
   type(register_t), intent(inout) :: register
   type(stereo_t), intent(in), optional :: stereo

   integer(IK) :: split_part_idx, j
   integer(IK) :: saved_n_assigned, n_inverted
   logical(LK) :: feasible
   integer(IK), dimension(:), allocatable :: mapping1
   real(RK) :: total_dist

   ! All split parts assigned: score the complete assignment
   if (node_idx > size(cache_arrays%nodes)) then
      total_dist = least_sqdistsum(this_map%subset(:this_map%n_assigned), this_map%mapping, coords1, coords2)
      call get_mapping(cache_arrays, this_map, mapping1)

      n_inverted = 0
      if (present(stereo)) then
         n_inverted = count_inverted_centers(cache_arrays%adjcs1, cache_arrays%adjcs2, &
               stereo%tags1, stereo%tags2, mapping1)
      end if

      ! A full register only accepts an assignment strictly better than its
      ! last record; skip the insertion otherwise
      if (register%n_record == size(register%records)) then
         if (.not. (n_inverted < register%records(register%n_record)%mapdiff .or. &
               (n_inverted == register%records(register%n_record)%mapdiff .and. &
                total_dist < register%records(register%n_record)%mapdist))) then
            register%overflow = .TRUE.
            return
         end if
      end if

      call insert_record_mapping(register, mapping1, 1.0_RK, &
            [1.0_RK, 0.0_RK, 0.0_RK, 0.0_RK], n_inverted, total_dist)
      return
   end if

   split_part_idx = cache_arrays%nodes(node_idx)%split_part_idx

   ! Pair the first atom of molecule 1 with each atom of molecule 2
   do j = 1, cache_arrays%parts(split_part_idx)%n_item
      ! Pairs are only appended, so the size is enough to roll back
      saved_n_assigned = this_map%n_assigned

      call assign_node_atoms(cache_arrays, node_idx, 1, j, this_map, feasible)
      if (feasible) then
         call recur_assign_atoms_global(coords1, coords2, cache_arrays, node_idx + 1, &
               this_map, register, stereo)
      end if

      this_map%n_assigned = saved_n_assigned
      call clear_node_dirs(cache_arrays, node_idx)
   end do
end subroutine

subroutine assign_atoms_global(coords1, coords2, cache_arrays, register, stereo)
! Orientation-independent exhaustive search: the valid assignments with the
! lowest RMSD after optimal superposition (see recur_assign_atoms_global).
! register is reset and filled with up to size(register%records) distinct
! assignments ranked by their sum of squared distances after superposition
! (mapdist), after the number of inverted centers (mapdiff) when stereo is
! given; records(1) is the best one. Each record has freq = 1 and
! steps = 1, and its rotation is left to the caller. No random trials are
! made, so n_trial and total_steps are left at 0.
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   type(register_t), intent(inout) :: register
   type(stereo_t), intent(in), optional :: stereo
   ! Local variables
   type(partmap_t) :: this_map

   call submap_init(this_map, cache_arrays%n_atom)

   ! Pairs already fixed by the self-consistent partition
   call collect_leaf_assignments(cache_arrays, 1, this_map)

   call reset_register(register)

   ! Every node after the root (node 1)
   call recur_assign_atoms_global(coords1, coords2, cache_arrays, 2, this_map, register, stereo)

   ! insert_record_mapping counts every insertion as a trial
   register%n_trial = 0
   register%total_steps = 0

   if (RUN_DEBUG_TESTS) then
      ! The first complete assignment always enters the empty register
      if (register%n_record < 1) then
         error stop 'assign_atoms_global: no complete assignment was found'
      end if
   end if
end subroutine

end module
