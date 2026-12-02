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

module indexed_list_types
! Array representation of the partition and assignment trees. They are
! built as linked lists (linked_list_types), which suits their dynamic
! growth, and converted once to fixed-size arrays for the searches, which
! improves cache locality and avoids pointer chasing.
!
! The searches rely on these invariants of a successful build, checked
! during the conversion when DEBUG_TESTS is set (see also the checks in
! assignment_conformer):
!  - every part holds as many atoms of each molecule (it is even), a part
!    with a single pair is a leaf, and the children of a part hold exactly
!    its atoms;
!  - every assignment tree node but the root (node 1) has a split part with
!    at least two pairs, whose two children are the individualized pair and
!    the rest;
!  - nodes are numbered parents first;
!  - every array entry is written once by the conversion.
use, intrinsic :: iso_fortran_env, only: int64, real64
use parameters
use common_types
use linked_list_types
use chemdata
use adjacency
implicit none
private
public cache_trees
public print_chain_tree_array

! Part of the HNA partition tree
type, public :: partree_item_t
   integer(IK) :: n_children
   ! Indices of the children (empty for a leaf)
   integer(IK), allocatable :: child_indices(:)
   ! Atoms of the part: atomidcs1(items1_offset+1 : items1_offset+n_items1)
   ! and likewise for molecule 2
   integer(IK) :: items1_offset, n_items1
   integer(IK) :: items2_offset, n_items2
   ! Signature as distinct values with their frequencies
   integer(IK) :: signature_values(MAX_COORDNUM)
   integer(IK) :: signature_frequencies(MAX_COORDNUM)
   integer(IK) :: signature_unique_count  ! number of distinct values
   integer(IK) :: signature_size          ! sum of frequencies
end type

! Link: one refinement level of an assignment tree node
type, public :: chain_item_t
   integer(IK) :: n_parts
   ! Parts refined at this level:
   ! partref_entries(partref_offset+1 : partref_offset+n_parts)
   integer(IK) :: partref_offset
end type

! Assignment tree node
type, public :: assigntree_item_t
   integer(IK) :: n_links, n_children
   ! Part individualized at this node (0 = none, for the root)
   integer(IK) :: split_part_idx
   ! Indices of the children (empty for a leaf)
   integer(IK), allocatable :: child_indices(:)
   ! Links of the node: chain(link_offset+1 : link_offset+n_links)
   integer(IK) :: link_offset
end type

! Partition tree, assignment tree and adjacency lists in array form
type, public :: array_trees_t
   ! Atoms of all parts, in contiguous segments per part
   integer(IK), allocatable :: atomidcs1(:)
   integer(IK), allocatable :: atomidcs2(:)
   type(chain_item_t), allocatable :: chain(:)
   type(partree_item_t), allocatable :: partree(:)
   type(assigntree_item_t), allocatable :: assignment_tree(:)
   ! Vertex directories [atom, link]: part of each atom at each link
   ! (0 = not placed at that link). Each link is a column, so the
   ! consecutive links of a node are cleared as one contiguous block.
   integer(IK), allocatable :: itemdir1_entries(:,:)
   integer(IK), allocatable :: itemdir2_entries(:,:)
   ! Part indices listed by the links
   integer(IK), allocatable :: partref_entries(:)
   ! Adjacency lists, with bond types
   type(adjc_t), allocatable :: adjcs1(:)
   type(adjc_t), allocatable :: adjcs2(:)
   ! Number of atoms of each molecule (they are equal)
   integer(IK) :: n_atoms1
   ! Assignment tree statistics (Table 1 of the paper): number of complete
   ! assignments (product of branch possibilities) and sum of partial
   ! combinations evaluated by the local search
   real(real64) :: partial_combinations
   real(real64) :: total_combinations
end type

contains

subroutine cache_trees(partition_tree, assignment_tree, adjcs1, adjcs2, cache_arrays)
! Convert the linked partition tree and assignment tree into cache_arrays,
! with a copy of the adjacency lists, and compute the combination
! statistics of the assignment tree. The vertex directories start empty.
   type(partition_node_t), pointer, intent(in) :: partition_tree
   type(chaintree_node_t), pointer, intent(in) :: assignment_tree
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(array_trees_t), intent(out) :: cache_arrays
   integer(IK) :: item1_idx, item2_idx, partref_idx, link_idx

   cache_arrays%adjcs1 = adjcs1
   cache_arrays%adjcs2 = adjcs2
   cache_arrays%n_atoms1 = size(adjcs1)

   ! Partition tree. Every atom segment and part is written by the
   ! conversion.
   allocate(cache_arrays%atomidcs1(partition_tree%total_items1))
   allocate(cache_arrays%atomidcs2(partition_tree%total_items2))
   allocate(cache_arrays%partree(partition_tree%total_parts))

   ! Mark every part as not converted (see check_cache_arrays)
   if (DEBUG_TESTS) cache_arrays%partree(:)%n_children = -1

   item1_idx = 0
   item2_idx = 0
   call convert_parts_recurse(partition_tree, cache_arrays, item1_idx, item2_idx)

   ! Assignment tree. Every link, node and part reference is written by the
   ! conversion; the vertex directories must start empty.
   allocate(cache_arrays%chain(assignment_tree%total_links))
   allocate(cache_arrays%assignment_tree(assignment_tree%total_chains))
   allocate(cache_arrays%partref_entries(assignment_tree%total_partrefs))
   allocate(cache_arrays%itemdir1_entries(size(adjcs1), assignment_tree%total_links))
   allocate(cache_arrays%itemdir2_entries(size(adjcs2), assignment_tree%total_links))

   cache_arrays%itemdir1_entries = 0
   cache_arrays%itemdir2_entries = 0

   ! Mark every node as not converted (see check_cache_arrays)
   if (DEBUG_TESTS) cache_arrays%assignment_tree(:)%n_children = -1

   partref_idx = 0
   link_idx = 0
   call convert_chains_recurse(assignment_tree, cache_arrays, partref_idx, link_idx, &
         cache_arrays%partial_combinations, cache_arrays%total_combinations)

   if (DEBUG_TESTS) then
      call check_cache_arrays(cache_arrays, size(adjcs2), item1_idx, item2_idx, link_idx, partref_idx)
   end if
end subroutine

subroutine check_cache_arrays(cache_arrays, n_atoms2, item1_idx, item2_idx, link_idx, partref_idx)
! DEBUG_TESTS checks of a finished conversion. The arrays are not zeroed
! first, so an entry the conversion missed would hold garbage: the counts
! of written atoms, links and part references must match the allocated
! sizes, and every part and node must have been written. The children of
! every part must also hold exactly its atoms (check_children_cover).
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: n_atoms2, item1_idx, item2_idx, link_idx, partref_idx

   if (item1_idx /= size(cache_arrays%atomidcs1) .or. item2_idx /= size(cache_arrays%atomidcs2) &
       .or. link_idx /= size(cache_arrays%chain) .or. partref_idx /= size(cache_arrays%partref_entries)) then
      error stop 'cache_trees: the tree counters do not match the converted entries'
   end if

   if (any(cache_arrays%partree(:)%n_children < 0) .or. any(cache_arrays%assignment_tree(:)%n_children < 0)) then
      error stop 'cache_trees: some part or node was not converted'
   end if

   call check_children_cover(cache_arrays, cache_arrays%atomidcs1, cache_arrays%partree(:)%items1_offset, &
         cache_arrays%partree(:)%n_items1, cache_arrays%n_atoms1)
   call check_children_cover(cache_arrays, cache_arrays%atomidcs2, cache_arrays%partree(:)%items2_offset, &
         cache_arrays%partree(:)%n_items2, n_atoms2)
end subroutine

subroutine check_children_cover(cache_arrays, atomidcs, items_offset, n_items, n_atoms)
! DEBUG_TESTS: for one molecule, the children of every part hold exactly
! the atoms of the part, each once, and the children of the root (part 1,
! which holds no atoms itself) hold every atom once. Otherwise atoms would
! be lost or assigned twice. owner(atom) is the part whose children are
! being checked, and becomes negative once the atom is found in one of them.
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), dimension(:), intent(in) :: atomidcs, items_offset, n_items
   integer(IK), intent(in) :: n_atoms
   integer(IK) :: owner(n_atoms)
   integer(IK) :: part_idx, child_idx, atom, n_found, i, k

   owner = 1
   do part_idx = 1, size(n_items)
      if (cache_arrays%partree(part_idx)%n_children == 0) cycle

      if (part_idx /= 1) then
         do i = 1, n_items(part_idx)
            owner(atomidcs(items_offset(part_idx) + i)) = part_idx
         end do
      end if

      n_found = 0
      do k = 1, cache_arrays%partree(part_idx)%n_children
         child_idx = cache_arrays%partree(part_idx)%child_indices(k)
         do i = 1, n_items(child_idx)
            atom = atomidcs(items_offset(child_idx) + i)
            if (atom < 1 .or. atom > n_atoms) then
               error stop 'cache_trees: atom index out of range'
            end if
            if (owner(atom) /= part_idx) then
               error stop 'cache_trees: child atom missing from its parent, or repeated'
            end if
            owner(atom) = -part_idx
            n_found = n_found + 1
         end do
      end do

      if (part_idx == 1) then
         if (n_found /= n_atoms) error stop 'cache_trees: the root children do not hold every atom'
      else
         if (n_found /= n_items(part_idx)) error stop 'cache_trees: children lose atoms of their parent'
      end if
   end do
end subroutine

subroutine convert_signature(part, cache_arrays, part_idx)
! Store the signature of part as distinct values with their frequencies.
! Entries past signature_unique_count are left undefined: they are never
! read.
   type(partition_node_t), pointer, intent(in) :: part
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: part_idx
   integer(IK) :: i, j, n_unique
   logical(LK) :: found

   ! Edge codes (see adjacency::edge_code) of the neighbors with a part
   cache_arrays%partree(part_idx)%signature_size = size(part%signature)

   n_unique = 0
   do i = 1, size(part%signature)
      found = .FALSE.

      do j = 1, n_unique
         if (cache_arrays%partree(part_idx)%signature_values(j) == part%signature(i)) then
            cache_arrays%partree(part_idx)%signature_frequencies(j) = &
               cache_arrays%partree(part_idx)%signature_frequencies(j) + 1
            found = .TRUE.
            exit
         end if
      end do

      if (.not. found) then
         n_unique = n_unique + 1
         cache_arrays%partree(part_idx)%signature_values(n_unique) = part%signature(i)
         cache_arrays%partree(part_idx)%signature_frequencies(n_unique) = 1
      end if
   end do

   cache_arrays%partree(part_idx)%signature_unique_count = n_unique
end subroutine

recursive subroutine convert_parts_recurse(part, cache_arrays, item1_idx, item2_idx)
! Store part and its subtree at their global indices. item1_idx and
! item2_idx are the last used positions of atomidcs1 and atomidcs2.
   type(partition_node_t), pointer, intent(in) :: part
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(inout) :: item1_idx, item2_idx
   type(partition_node_t), pointer :: child_part
   type(item_node_t), pointer :: item
   integer(IK) :: part_idx, n_children

   part_idx = part%global_idx

   if (DEBUG_TESTS) then
      ! An out-of-range index would write outside partree
      if (part_idx < 1 .or. part_idx > size(cache_arrays%partree)) then
         error stop 'convert_parts_recurse: part index out of range'
      end if
      if (part%n_items1 /= part%n_items2) then
         error stop 'convert_parts_recurse: uneven part'
      end if
      if (part%n_items1 == 1 .and. part%n_children /= 0) then
         error stop 'convert_parts_recurse: a single pair was subdivided'
      end if
   end if

   cache_arrays%partree(part_idx)%n_children = part%n_children

   ! Atom segments start after the last used positions
   cache_arrays%partree(part_idx)%items1_offset = item1_idx
   cache_arrays%partree(part_idx)%n_items1 = part%n_items1

   cache_arrays%partree(part_idx)%items2_offset = item2_idx
   cache_arrays%partree(part_idx)%n_items2 = part%n_items2

   call convert_signature(part, cache_arrays, part_idx)

   item => part%first_item1
   do while (associated(item))
      item1_idx = item1_idx + 1
      cache_arrays%atomidcs1(item1_idx) = item%idx
      item => item%next_item
   end do

   item => part%first_item2
   do while (associated(item))
      item2_idx = item2_idx + 1
      cache_arrays%atomidcs2(item2_idx) = item%idx
      item => item%next_item
   end do

   allocate(cache_arrays%partree(part_idx)%child_indices(part%n_children))
   child_part => part%first_child_part
   n_children = 0
   do while (associated(child_part))
      n_children = n_children + 1
      cache_arrays%partree(part_idx)%child_indices(n_children) = child_part%global_idx
      child_part => child_part%next_sibling_part
   end do

   child_part => part%first_child_part
   do while (associated(child_part))
      call convert_parts_recurse(child_part, cache_arrays, item1_idx, item2_idx)
      child_part => child_part%next_sibling_part
   end do
end subroutine

recursive subroutine convert_chains_recurse(chain, cache_arrays, partref_idx, link_idx, &
                                            partial_combinations, total_combinations)
! Store the node chain and its subtree at their global indices, and return
! the combination statistics of the subtree: total_combinations is the
! number of complete assignments (product over the children of the pair
! choices times their own totals) and partial_combinations the number of
! leaves visited by the local search (sum over the children of the same
! terms).
   type(chaintree_node_t), pointer, intent(in) :: chain
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(inout) :: partref_idx, link_idx
   real(RK), intent(out) :: partial_combinations, total_combinations
   type(chaintree_node_t), pointer :: child_chain
   type(chain_node_t), pointer :: link
   type(partref_node_t), pointer :: partref
   type(partition_node_t), pointer :: split_part
   integer(IK) :: chain_idx, n_children
   real(RK) :: child_combinations, child_product
   integer(IK) :: n_items2

   if (chain%n_children == 0) then
      partial_combinations = 1
      total_combinations = 1
   else
      partial_combinations = 0
      total_combinations = 1
   end if

   chain_idx = chain%global_idx

   if (DEBUG_TESTS) then
      ! An out-of-range index would write outside assignment_tree
      if (chain_idx < 1 .or. chain_idx > size(cache_arrays%assignment_tree)) then
         error stop 'convert_chains_recurse: node index out of range'
      end if
      if (chain_idx > 1) then
         ! The searches index partree with the split part of every non-root
         ! node, and assign_pair_to_children puts the chosen pair in its
         ! first child and the other atoms in its second
         if (.not. associated(chain%split_part)) then
            error stop 'convert_chains_recurse: node without a split part'
         end if
         split_part => chain%split_part
         if (split_part%n_items1 < 2) then
            error stop 'convert_chains_recurse: split part with a single pair'
         end if
         if (split_part%n_children /= 2) then
            error stop 'convert_chains_recurse: split part without exactly two children'
         end if
         if (split_part%first_child_part%n_items1 /= 1 .or. &
             split_part%last_child_part%n_items1 /= split_part%n_items1 - 1) then
            error stop 'convert_chains_recurse: split part children are not the pair and the rest'
         end if
      end if
   end if

   cache_arrays%assignment_tree(chain_idx)%n_links = chain%n_links
   cache_arrays%assignment_tree(chain_idx)%n_children = chain%n_children

   if (associated(chain%split_part)) then
      cache_arrays%assignment_tree(chain_idx)%split_part_idx = chain%split_part%global_idx
   else
      cache_arrays%assignment_tree(chain_idx)%split_part_idx = 0
   end if

   allocate(cache_arrays%assignment_tree(chain_idx)%child_indices(chain%n_children))
   child_chain => chain%first_child_chain
   n_children = 0
   do while (associated(child_chain))
      n_children = n_children + 1
      cache_arrays%assignment_tree(chain_idx)%child_indices(n_children) = child_chain%global_idx
      if (DEBUG_TESTS) then
         if (child_chain%global_idx <= chain_idx) then
            error stop 'convert_chains_recurse: child numbered before its parent'
         end if
      end if
      child_chain => child_chain%next_sibling_chain
   end do

   ! Link segment starts after the last used position
   cache_arrays%assignment_tree(chain_idx)%link_offset = link_idx

   link => chain%first_link
   do while (associated(link))
      link_idx = link_idx + 1

      cache_arrays%chain(link_idx)%n_parts = link%n_parts
      cache_arrays%chain(link_idx)%partref_offset = partref_idx

      partref => link%first_partref
      do while (associated(partref))
         partref_idx = partref_idx + 1
         cache_arrays%partref_entries(partref_idx) = partref%part%global_idx
         partref => partref%nextref
      end do

      link => link%next_link
   end do

   child_chain => chain%first_child_chain
   do while (associated(child_chain))
      call convert_chains_recurse(child_chain, cache_arrays, partref_idx, link_idx, &
                                  child_combinations, child_product)

      ! The first atom of molecule 1 is paired with each atom of molecule 2
      n_items2 = child_chain%split_part%n_items2
      partial_combinations = partial_combinations + (n_items2 * child_combinations)
      total_combinations = total_combinations * (n_items2 * child_product)

      child_chain => child_chain%next_sibling_chain
   end do
end subroutine

subroutine print_chain_tree_array(atomtypes, cache_arrays)
! Print the assignment tree (as in Figure 2 of the paper, one node per
! split part labeled element*size) and its combination statistics
   type(partition_t), intent(in) :: atomtypes
   type(array_trees_t), intent(in) :: cache_arrays
   ! Whether the node drawn at each depth is the last of its siblings. The
   ! depth is less than the number of nodes.
   logical(LK), dimension(:), allocatable :: is_last_child

   allocate(is_last_child(size(cache_arrays%assignment_tree)))

   write(stdout, '(A)') '*'
   call print_chain_recursive_array(atomtypes, cache_arrays, 1, 0, is_last_child)
   write(stdout, *)

   if (cache_arrays%total_combinations < 1.0E+12) then
      write(stdout, '(A,I0)') "Total combinations: ", int(cache_arrays%total_combinations, kind=int64)
   else
      write(stdout, '(A,ES10.4)') "Total combinations: ", cache_arrays%total_combinations
   end if
   if (cache_arrays%partial_combinations < 1.0E+12) then
      write(stdout, '(A,I0)') "Sum of partial combinations: ", int(cache_arrays%partial_combinations, kind=int64)
   else
      write(stdout, '(A,ES10.4)') "Sum of partial combinations: ", cache_arrays%partial_combinations
   end if
   write(stdout, *)
end subroutine

recursive subroutine print_chain_recursive_array(atomtypes, cache_arrays, chain_idx, depth, is_last_child)
   type(partition_t), intent(in) :: atomtypes
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: chain_idx, depth
   logical(LK), dimension(:), intent(inout) :: is_last_child
   integer(IK) :: child_idx, split_part_idx, first_atom_idx
   integer(IK) :: i, j

   do i = 1, cache_arrays%assignment_tree(chain_idx)%n_children
      child_idx = cache_arrays%assignment_tree(chain_idx)%child_indices(i)

      ! Tree drawing prefix
      is_last_child(depth + 1) = (i == cache_arrays%assignment_tree(chain_idx)%n_children)
      do j = 1, depth
         if (is_last_child(j)) then
            write(stdout, '(A)', advance='no') "   "
         else
            write(stdout, '(A)', advance='no') "|  "
         end if
      end do

      if (is_last_child(depth + 1)) then
         write(stdout, '(A)', advance='no') "'--"
      else
         write(stdout, '(A)', advance='no') "|--"
      end if

      ! Element and size of the split part
      split_part_idx = cache_arrays%assignment_tree(child_idx)%split_part_idx
      first_atom_idx = cache_arrays%atomidcs1(cache_arrays%partree(split_part_idx)%items1_offset+1)
      write(stdout, '(A,"*",I0)') &
         trim(atomic_symbols(atomtypes%parts(atomtypes%itemdir1(first_atom_idx))%elnum)), &
         cache_arrays%partree(split_part_idx)%n_items1

      call print_chain_recursive_array(atomtypes, cache_arrays, child_idx, depth + 1, is_last_child)
   end do
end subroutine

end module
