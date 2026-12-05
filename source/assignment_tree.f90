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

module assignment_tree
! Assignment tree machinery shared by the conformer assignment searches
! (assignment_local, assignment_pruned, assignment_global and
! assignment_stereo): individualization of a pair of a split part, replay of
! the refinement recorded in the links of a node, and export of the result.
! See J. Chem. Theory Comput., doi:10.1021/acs.jctc.6c00545.
!
! Each assignment tree node is a branch point that owns a split part: a leaf
! of the HNA partition holding several topologically equivalent atom pairs.
! Assigning one pair of the split part (individualization) and replaying the
! refinement recorded in the links of the node fixes the pairs of every part
! that becomes a singleton. The children of a node are independent
! subproblems, so their optimal assignments are found separately and
! combined, which evaluates the sum of the branch possibilities instead of
! their product. Since the atoms of a part are equivalent, the exact
! searches always pair the first atom of molecule 1 in the split part and
! only vary its partner in molecule 2. Consequently which atoms of molecule
! 1 a node fixes does not depend on the pair choices (only their partners
! in molecule 2 do), which assignment_stereo relies on.
!
! All procedures work on the array representation of the trees
! (array_trees_t). The per-link vertex directories (itemdir1/2_entries) are
! rewritten while a pair choice is explored and cleared afterwards.
use parameters
use common_types
use permutation
use sorting
use indexed_list_types
implicit none
private
public get_mapping
public collect_leaf_assignments
public assign_node_atoms
public clear_node_dirs

contains

function signature_equivalence_array(cache_arrays, part_idx, signature_size, signature) result(equiv)
! Multiset equality between signature(:signature_size) and the cached
! signature of part part_idx. Both are sorted, so they are compared element
! by element, stopping at the first difference.
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: part_idx
   integer(IK), intent(in) :: signature_size, signature(:)
   logical(LK) :: equiv
   integer(IK) :: i

   equiv = .FALSE.
   if (signature_size /= cache_arrays%parts(part_idx)%signature_size) return

   do i = 1, signature_size
      if (signature(i) /= cache_arrays%parts(part_idx)%signature(i)) return
   end do

   equiv = .TRUE.
end function

function find_child_part_array(cache_arrays, parent_idx, signature_size, signature) result(child_relative_idx)
! Position (1..n_child) of the child of part parent_idx whose signature
! equals signature. The search replays the refinement that created the
! children, so a match exists as long as the atoms of each part are
! equivalent under automorphisms, which the exact searches assume. A
! self-consistent part need not be an orbit (e.g. in regular graphs with
! few automorphisms); then the replay of another pair choice can produce a
! signature of no child, which is caught here rather than written to the
! wrong child, so every child must be compared. If the signatures match but
! the counts do not, update_hna_part catches the overflow.
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: parent_idx
   integer(IK), intent(in) :: signature_size, signature(:)
   integer(IK) :: child_relative_idx
   integer(IK) :: n_child, child_idx, i

   n_child = cache_arrays%parts(parent_idx)%n_child

   do i = 1, n_child
      child_idx = cache_arrays%parts(parent_idx)%first_child_idx + i - 1
      if (signature_equivalence_array(cache_arrays, child_idx, signature_size, signature)) then
         child_relative_idx = i
         return
      end if
   end do

   error stop 'Part signature did not match any child'
end function

subroutine get_mapping(atom_map, mapping1)
! Export a complete atom_map as a permutation array. Once a search is over
! every atom of the tree has been assigned, so every entry of
! atom_map%mapping is defined and it can be copied as it is (see
! permutation::partmap_t). A full subset means a complete map because
! submap_add rejects repeated atoms under DEBUG_TESTS.
   type(partmap_t), intent(in) :: atom_map
   integer(IK), dimension(:), allocatable, intent(out) :: mapping1

   if (DEBUG_TESTS) then
      if (atom_map%n_assigned /= size(atom_map%mapping)) then
         error stop 'get_mapping: assignment is incomplete'
      end if
   end if

   mapping1 = atom_map%mapping

   if (DEBUG_TESTS) then
      if (.not. is_permutation(mapping1)) then
         error stop 'get_mapping: assignment is not a permutation'
      end if
   end if
end subroutine

subroutine collect_leaf_assignments(cache_arrays, part_idx, atom_map)
! Add to atom_map the pair of every child of part part_idx that is a
! singleton (one atom of each molecule), i.e. the pairs fixed by the last
! subdivision of that part. Singletons are leaves (see indexed_list_types),
! so n_item == 1 is enough to tell them.
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: part_idx
   type(partmap_t), intent(inout) :: atom_map
   integer(IK) :: i, child_idx, item1_idx, item2_idx

   do i = 1, cache_arrays%parts(part_idx)%n_child
      child_idx = cache_arrays%parts(part_idx)%first_child_idx + i - 1
      if (cache_arrays%parts(child_idx)%n_item == 1) then
         item1_idx = cache_arrays%atomidcs1(cache_arrays%parts(child_idx)%items_offset + 1)
         item2_idx = cache_arrays%atomidcs2(cache_arrays%parts(child_idx)%items_offset + 1)
         call submap_add(atom_map, item1_idx, item2_idx)
      end if
   end do
end subroutine

subroutine update_hna_part(cache_arrays, part_idx, read_link_idx, write_link_idx, atom_map)
! Refine part part_idx for the current pair choices: every atom goes to the
! child whose cached signature matches its signature under the vertex
! directory of link read_link_idx, and its new part is written to the
! directory of link write_link_idx. The children and their sizes were fixed
! when the tree was built; only the atoms they hold change. Only neighbors
! with a part in the read directory, i.e. those moved at the previous level,
! enter the signature; the others contribute equally to all atoms of a
! self-consistent part.
! Pairs of new singleton children are added to atom_map.
! The number of atoms placed so far in each child is counted in n_filled,
! so a part can have any number of children. A child that receives more
! atoms than it holds stops the program, also in release builds: this
! happens when the atoms of a part are not all equivalent under
! automorphisms but the replay still matches the signatures of the
! children (see find_child_part_array), and would otherwise overwrite the
! atoms of the next part.
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: part_idx, read_link_idx, write_link_idx
   type(partmap_t), intent(inout) :: atom_map
   integer(IK) :: n_filled(cache_arrays%parts(part_idx)%n_child)
   integer(IK) :: signature_size, signature(MAX_COORDNUM)
   integer(IK) :: child_pos, child_idx, item_idx, part_ref_idx
   integer(IK) :: adj_atom
   integer(IK) :: i, j

   ! Atoms of molecule 1
   n_filled = 0
   do i = 1, cache_arrays%parts(part_idx)%n_item
      item_idx = cache_arrays%atomidcs1(cache_arrays%parts(part_idx)%items_offset + i)

      ! Signature of the atom
      signature_size = 0
      do j = 1, cache_arrays%adjcs1(item_idx)%n_adj
         adj_atom = cache_arrays%adjcs1(item_idx)%list(j)
         part_ref_idx = cache_arrays%itemdir1_entries(adj_atom, read_link_idx)
         if (part_ref_idx /= 0) then
            signature_size = signature_size + 1
            ! Inlined adjacency::edge_code
            signature(signature_size) = part_ref_idx*BOND_TYPE_RADIX &
                                      + cache_arrays%adjcs1(item_idx)%bondtype(j)
         end if
      end do
      call insertion_sort(signature(:signature_size))

      ! Move the atom to the child with the same signature
      child_pos = find_child_part_array(cache_arrays, part_idx, signature_size, signature)
      child_idx = cache_arrays%parts(part_idx)%first_child_idx + child_pos - 1
      n_filled(child_pos) = n_filled(child_pos) + 1
      ! A replay whose signatures match but whose counts do not would
      ! overwrite the segment of the next part (checked in release builds)
      if (n_filled(child_pos) > cache_arrays%parts(child_idx)%n_item) then
         error stop 'update_hna_part: child part overflow'
      end if
      cache_arrays%atomidcs1(cache_arrays%parts(child_idx)%items_offset + n_filled(child_pos)) = item_idx

      if (DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir1_entries(item_idx, write_link_idx))
      cache_arrays%itemdir1_entries(item_idx, write_link_idx) = child_idx
   end do

   ! Atoms of molecule 2
   n_filled = 0
   do i = 1, cache_arrays%parts(part_idx)%n_item
      item_idx = cache_arrays%atomidcs2(cache_arrays%parts(part_idx)%items_offset + i)

      ! Signature of the atom
      signature_size = 0
      do j = 1, cache_arrays%adjcs2(item_idx)%n_adj
         adj_atom = cache_arrays%adjcs2(item_idx)%list(j)
         part_ref_idx = cache_arrays%itemdir2_entries(adj_atom, read_link_idx)
         if (part_ref_idx /= 0) then
            signature_size = signature_size + 1
            ! Inlined adjacency::edge_code
            signature(signature_size) = part_ref_idx*BOND_TYPE_RADIX &
                                      + cache_arrays%adjcs2(item_idx)%bondtype(j)
         end if
      end do
      call insertion_sort(signature(:signature_size))

      ! Move the atom to the child with the same signature
      child_pos = find_child_part_array(cache_arrays, part_idx, signature_size, signature)
      child_idx = cache_arrays%parts(part_idx)%first_child_idx + child_pos - 1
      n_filled(child_pos) = n_filled(child_pos) + 1
      if (n_filled(child_pos) > cache_arrays%parts(child_idx)%n_item) then
         error stop 'update_hna_part: child part overflow'
      end if
      cache_arrays%atomidcs2(cache_arrays%parts(child_idx)%items_offset + n_filled(child_pos)) = item_idx

      if (DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir2_entries(item_idx, write_link_idx))
      cache_arrays%itemdir2_entries(item_idx, write_link_idx) = child_idx
   end do

   call collect_leaf_assignments(cache_arrays, part_idx, atom_map)
end subroutine

subroutine assign_pair_to_children(cache_arrays, split_part_idx, first_link_idx, &
      chosen_item1_idx, chosen_item2_idx, atom_map)
! Individualize a pair of split part split_part_idx: the atoms at positions
! chosen_item1_idx and chosen_item2_idx of the part go to its first child
! and the remaining atoms to its second child, in the vertex directory of
! link first_link_idx. The new pair is added to atom_map.
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: split_part_idx, first_link_idx, chosen_item1_idx, chosen_item2_idx
   type(partmap_t), intent(inout) :: atom_map
   integer(IK) :: child_part1, child_part2, chosen_item1, chosen_item2, i, item_idx, target_idx
   integer(IK) :: items_offset, n_item

   items_offset = cache_arrays%parts(split_part_idx)%items_offset
   n_item = cache_arrays%parts(split_part_idx)%n_item

   ! The pair and the rest (see indexed_list_types)
   child_part1 = cache_arrays%parts(split_part_idx)%first_child_idx
   child_part2 = child_part1 + 1

   chosen_item1 = cache_arrays%atomidcs1(items_offset + chosen_item1_idx)
   chosen_item2 = cache_arrays%atomidcs2(items_offset + chosen_item2_idx)

   ! Chosen pair to the first child
   cache_arrays%atomidcs1(cache_arrays%parts(child_part1)%items_offset + 1) = chosen_item1
   cache_arrays%atomidcs2(cache_arrays%parts(child_part1)%items_offset + 1) = chosen_item2
   if (DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir1_entries(chosen_item1, first_link_idx))
   if (DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir2_entries(chosen_item2, first_link_idx))
   cache_arrays%itemdir1_entries(chosen_item1, first_link_idx) = child_part1
   cache_arrays%itemdir2_entries(chosen_item2, first_link_idx) = child_part1

   ! Remaining atoms to the second child
   target_idx = cache_arrays%parts(child_part2)%items_offset
   do i = 1, n_item
      if (i /= chosen_item1_idx) then
         item_idx = cache_arrays%atomidcs1(items_offset + i)
         target_idx = target_idx + 1
         cache_arrays%atomidcs1(target_idx) = item_idx
         if (DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir1_entries(item_idx, first_link_idx))
         cache_arrays%itemdir1_entries(item_idx, first_link_idx) = child_part2
      end if
   end do

   target_idx = cache_arrays%parts(child_part2)%items_offset
   do i = 1, n_item
      if (i /= chosen_item2_idx) then
         item_idx = cache_arrays%atomidcs2(items_offset + i)
         target_idx = target_idx + 1
         cache_arrays%atomidcs2(target_idx) = item_idx
         if (DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir2_entries(item_idx, first_link_idx))
         cache_arrays%itemdir2_entries(item_idx, first_link_idx) = child_part2
      end if
   end do

   call collect_leaf_assignments(cache_arrays, split_part_idx, atom_map)
end subroutine

subroutine check_dir_unset(entry)
! DEBUG_TESTS: every atom is placed once per link, and the links of a node
! are cleared after every pair choice, so a vertex directory entry is still
! 0 when it is written. A nonzero entry means a missed clear, links that
! overlap, or an atom repeated in a part; its stale part would silently
! enter the signatures of the neighbors.
   integer(IK), intent(in) :: entry

   if (entry /= 0) then
      error stop 'Vertex directory entry written twice'
   end if
end subroutine

subroutine assign_node_atoms(cache_arrays, node_idx, chosen_item1_idx, chosen_item2_idx, atom_map)
! Assign one pair of the split part of node node_idx and propagate it
! through the links of the node (Pseudocode S3, lines 9-12): the pair goes
! to the vertex directory of the first link, then the parts listed in link
! i are refined reading the vertex directory of link i and writing that of
! link i+1. Every pair fixed on the way is added to atom_map. The
! directories written are cleared with clear_node_dirs.
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   integer(IK), intent(in) :: chosen_item1_idx, chosen_item2_idx
   type(partmap_t), intent(inout) :: atom_map
   integer(IK) :: link_idx, part_idx, first_link, last_link
   integer(IK) :: j

   if (DEBUG_TESTS) then
   block
      integer(IK) :: split_part_idx
      split_part_idx = cache_arrays%nodes(node_idx)%split_part_idx
      if (split_part_idx == 0) then
         error stop 'assign_node_atoms: the root node has no split part'
      end if
      if (min(chosen_item1_idx, chosen_item2_idx) < 1 .or. &
          max(chosen_item1_idx, chosen_item2_idx) > cache_arrays%parts(split_part_idx)%n_item) then
         error stop 'assign_node_atoms: chosen pair out of range'
      end if
   end block
   end if

   ! Every node but the root has at least one link (see indexed_list_types)
   first_link = cache_arrays%nodes(node_idx)%first_link
   last_link = cache_arrays%nodes(node_idx)%last_link

   call assign_pair_to_children(cache_arrays, cache_arrays%nodes(node_idx)%split_part_idx, &
         first_link, chosen_item1_idx, chosen_item2_idx, atom_map)

   if (DEBUG_TESTS) then
      ! The searches only clear links first_link..last_link, so the last link
      ! must have no parts, or its writes to the next link would survive the
      ! reset
      if (cache_arrays%links(last_link)%last_partref >= cache_arrays%links(last_link)%first_partref) then
         error stop 'Last link of the branch has parts to update'
      end if
   end if

   do link_idx = first_link, last_link
      do j = cache_arrays%links(link_idx)%first_partref, cache_arrays%links(link_idx)%last_partref
         part_idx = cache_arrays%partref_entries(j)
         call update_hna_part(cache_arrays, part_idx, link_idx, link_idx + 1, atom_map)
      end do
   end do
end subroutine

subroutine clear_node_dirs(cache_arrays, node_idx)
! Clear the vertex directories of the links of node node_idx, written by
! assign_node_atoms. Needed after every pair choice, since the atoms
! written depend on the choice.
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   integer(IK) :: first_link, last_link

   first_link = cache_arrays%nodes(node_idx)%first_link
   last_link = cache_arrays%nodes(node_idx)%last_link

   cache_arrays%itemdir1_entries(:, first_link:last_link) = 0
   cache_arrays%itemdir2_entries(:, first_link:last_link) = 0
end subroutine

end module
