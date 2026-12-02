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
!  - every part holds as many atoms of each molecule (it is even), so both
!    molecules share its offset and count, a part with a single pair is a
!    leaf, and the children of a part hold exactly its atoms;
!  - the children of a part have consecutive indices, as refinement creates
!    them one after another;
!  - every assignment tree node but the root (node 1) has a split part with
!    at least two pairs, whose two children are the individualized pair and
!    the rest, and at least one link;
!  - every array entry is written once by the conversion.
! The conversion numbers the assignment tree nodes in preorder, so a node
! always comes before its descendants.
use, intrinsic :: iso_fortran_env, only: int64, real64
use parameters
use common_types
use sorting
use linked_list_types
use chemdata
use adjacency
implicit none
private
public cache_trees
public print_chain_tree_array

! Part of the HNA partition tree
type, public :: part_item_t
   ! Children: parts(first_child_idx : first_child_idx+n_children-1)
   integer(IK) :: first_child_idx, n_children
   ! Atoms of the part, at the same positions for both molecules:
   ! atomidcs1(items_offset+1 : items_offset+n_items) and atomidcs2(same)
   integer(IK) :: items_offset, n_items
   ! Signature, sorted (see refinement::hna_signature): signature(:signature_size)
   integer(IK) :: signature(MAX_COORDNUM)
   integer(IK) :: signature_size
end type

! Link: one refinement level of an assignment tree node
type, public :: link_item_t
   ! Parts refined at this level: partref_entries(first_partref:last_partref)
   ! (empty when last_partref < first_partref)
   integer(IK) :: first_partref, last_partref
end type

! Assignment tree node
type, public :: node_item_t
   ! Part individualized at this node (0 = none, for the root)
   integer(IK) :: split_part_idx
   ! Indices of the children (empty for a leaf). Unlike parts, the children
   ! of a node are not consecutive: the subtree of each child is numbered
   ! before the next child.
   integer(IK), allocatable :: child_indices(:)
   ! Links of the node: links(first_link:last_link) (empty for the root)
   integer(IK) :: first_link, last_link
end type

! Partition tree, assignment tree and adjacency lists in array form. parts
! are the parts of the partition tree, nodes the assignment tree nodes
! (chains in the linked form) and links their refinement levels. Parts keep
! the indices they got when created (global_idx); nodes are numbered in
! preorder and links in the order of their nodes.
type, public :: array_trees_t
   ! Atoms of all parts, in contiguous segments per part (see part_item_t)
   integer(IK), allocatable :: atomidcs1(:)
   integer(IK), allocatable :: atomidcs2(:)
   type(link_item_t), allocatable :: links(:)
   type(part_item_t), allocatable :: parts(:)
   type(node_item_t), allocatable :: nodes(:)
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
   integer(IK) :: n_atoms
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
   integer(IK) :: n_items1, n_items2, n_nodes, n_links, n_partrefs
   integer(IK) :: item_idx, node_idx, partref_idx, link_idx

   if (DEBUG_TESTS) then
      ! Both molecules are indexed up to n_atoms
      if (size(adjcs1) /= size(adjcs2)) then
         error stop 'cache_trees: the molecules have different numbers of atoms'
      end if
   end if

   cache_arrays%adjcs1 = adjcs1
   cache_arrays%adjcs2 = adjcs2
   cache_arrays%n_atoms = size(adjcs1)

   ! Partition tree. Every atom segment and part is written by the
   ! conversion. Parts keep the indices they got when created.
   n_items1 = 0
   n_items2 = 0
   call count_part_items(partition_tree, n_items1, n_items2)
   allocate(cache_arrays%atomidcs1(n_items1))
   allocate(cache_arrays%atomidcs2(n_items2))
   allocate(cache_arrays%parts(partition_tree%total_parts))

   ! Mark every part as not converted (see check_cache_arrays)
   if (DEBUG_TESTS) cache_arrays%parts(:)%n_children = -1

   item_idx = 0
   call convert_parts_recurse(partition_tree, cache_arrays, item_idx)

   ! Assignment tree. Nodes, links and part references are numbered in the
   ! order the conversion visits them, and every one is written; the vertex
   ! directories must start empty.
   n_nodes = 0
   n_links = 0
   n_partrefs = 0
   call count_chain_tree(assignment_tree, n_nodes, n_links, n_partrefs)
   allocate(cache_arrays%links(n_links))
   allocate(cache_arrays%nodes(n_nodes))
   allocate(cache_arrays%partref_entries(n_partrefs))
   allocate(cache_arrays%itemdir1_entries(cache_arrays%n_atoms, n_links))
   allocate(cache_arrays%itemdir2_entries(cache_arrays%n_atoms, n_links))

   cache_arrays%itemdir1_entries = 0
   cache_arrays%itemdir2_entries = 0

   node_idx = 0
   partref_idx = 0
   link_idx = 0
   call convert_chains_recurse(assignment_tree, cache_arrays, node_idx, partref_idx, link_idx, &
         cache_arrays%partial_combinations, cache_arrays%total_combinations)

   if (DEBUG_TESTS) then
      call check_cache_arrays(cache_arrays, item_idx, node_idx, link_idx, partref_idx)
   end if
end subroutine

recursive subroutine count_part_items(part, n_items1, n_items2)
! Add the atoms of each molecule in part and its subtree to n_items1 and
! n_items2
   type(partition_node_t), pointer, intent(in) :: part
   integer(IK), intent(inout) :: n_items1, n_items2
   type(partition_node_t), pointer :: child_part

   n_items1 = n_items1 + part%n_items1
   n_items2 = n_items2 + part%n_items2

   child_part => part%first_child_part
   do while (associated(child_part))
      call count_part_items(child_part, n_items1, n_items2)
      child_part => child_part%next_sibling_part
   end do
end subroutine

recursive subroutine count_chain_tree(chain, n_nodes, n_links, n_partrefs)
! Add the nodes, links and part references of the subtree of chain to
! n_nodes, n_links and n_partrefs
   type(chaintree_node_t), pointer, intent(in) :: chain
   integer(IK), intent(inout) :: n_nodes, n_links, n_partrefs
   type(chaintree_node_t), pointer :: child_chain
   type(chain_node_t), pointer :: link

   n_nodes = n_nodes + 1
   n_links = n_links + chain%n_links

   link => chain%first_link
   do while (associated(link))
      n_partrefs = n_partrefs + link%n_parts
      link => link%next_link
   end do

   child_chain => chain%first_child_chain
   do while (associated(child_chain))
      call count_chain_tree(child_chain, n_nodes, n_links, n_partrefs)
      child_chain => child_chain%next_sibling_chain
   end do
end subroutine

subroutine check_cache_arrays(cache_arrays, item_idx, node_idx, link_idx, partref_idx)
! DEBUG_TESTS checks of a finished conversion. The arrays are not zeroed
! first, so an entry the conversion missed would hold garbage: the counts
! of written atoms, nodes, links and part references must match the
! allocated sizes, and every part must have been written (parts are stored
! at their creation indices, the rest in sequence). The children of every
! part must also hold exactly its atoms (check_children_cover).
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: item_idx, node_idx, link_idx, partref_idx

   if (item_idx /= size(cache_arrays%atomidcs1) .or. item_idx /= size(cache_arrays%atomidcs2) &
       .or. node_idx /= size(cache_arrays%nodes) .or. link_idx /= size(cache_arrays%links) &
       .or. partref_idx /= size(cache_arrays%partref_entries)) then
      error stop 'cache_trees: the counted sizes do not match the converted entries'
   end if

   if (any(cache_arrays%parts(:)%n_children < 0)) then
      error stop 'cache_trees: some part was not converted'
   end if

   call check_children_cover(cache_arrays, cache_arrays%atomidcs1)
   call check_children_cover(cache_arrays, cache_arrays%atomidcs2)
end subroutine

subroutine check_children_cover(cache_arrays, atomidcs)
! DEBUG_TESTS: for one molecule (atomidcs is atomidcs1 or atomidcs2), the
! children of every part hold exactly the atoms of the part, each once, and
! the children of the root (part 1, which holds no atoms itself) hold every
! atom once. Otherwise atoms would be lost or assigned twice. owner(atom) is
! the part whose children are being checked, and becomes negative once the
! atom is found in one of them.
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), dimension(:), intent(in) :: atomidcs
   integer(IK) :: owner(cache_arrays%n_atoms)
   integer(IK) :: part_idx, child_idx, atom, n_found, i, k

   owner = 1
   do part_idx = 1, size(cache_arrays%parts)
      if (cache_arrays%parts(part_idx)%n_children == 0) cycle

      if (part_idx /= 1) then
         do i = 1, cache_arrays%parts(part_idx)%n_items
            owner(atomidcs(cache_arrays%parts(part_idx)%items_offset + i)) = part_idx
         end do
      end if

      n_found = 0
      do k = 1, cache_arrays%parts(part_idx)%n_children
         child_idx = cache_arrays%parts(part_idx)%first_child_idx + k - 1
         do i = 1, cache_arrays%parts(child_idx)%n_items
            atom = atomidcs(cache_arrays%parts(child_idx)%items_offset + i)
            if (atom < 1 .or. atom > cache_arrays%n_atoms) then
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
         if (n_found /= cache_arrays%n_atoms) error stop 'cache_trees: the root children do not hold every atom'
      else
         if (n_found /= cache_arrays%parts(part_idx)%n_items) error stop 'cache_trees: children lose atoms of their parent'
      end if
   end do
end subroutine

recursive subroutine convert_parts_recurse(part, cache_arrays, item_idx)
! Store part and its subtree at their global indices. item_idx is the last
! used position of atomidcs1 and atomidcs2, which advance together because
! every part is even.
   type(partition_node_t), pointer, intent(in) :: part
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(inout) :: item_idx
   type(partition_node_t), pointer :: child_part
   type(item_node_t), pointer :: item
   integer(IK) :: part_idx, i, k

   part_idx = part%global_idx

   if (DEBUG_TESTS) then
      ! An out-of-range index would write outside parts
      if (part_idx < 1 .or. part_idx > size(cache_arrays%parts)) then
         error stop 'convert_parts_recurse: part index out of range'
      end if
      ! Both molecules share the offset and count of the part
      if (part%n_items1 /= part%n_items2) then
         error stop 'convert_parts_recurse: uneven part'
      end if
      if (part%n_items1 == 1 .and. part%n_children /= 0) then
         error stop 'convert_parts_recurse: a single pair was subdivided'
      end if
      ! The searches compare signatures element by element
      if (.not. is_sorted(part%signature)) then
         error stop 'convert_parts_recurse: signature is not sorted'
      end if
   end if

   cache_arrays%parts(part_idx)%n_children = part%n_children
   if (associated(part%first_child_part)) then
      cache_arrays%parts(part_idx)%first_child_idx = part%first_child_part%global_idx
   else
      cache_arrays%parts(part_idx)%first_child_idx = 0
   end if

   ! Atom segment after the last used position, the same in both molecules
   cache_arrays%parts(part_idx)%items_offset = item_idx
   cache_arrays%parts(part_idx)%n_items = part%n_items1

   ! Entries past signature_size are never read
   cache_arrays%parts(part_idx)%signature_size = size(part%signature)
   cache_arrays%parts(part_idx)%signature(:size(part%signature)) = part%signature

   i = item_idx
   item => part%first_item1
   do while (associated(item))
      i = i + 1
      cache_arrays%atomidcs1(i) = item%idx
      item => item%next_item
   end do

   i = item_idx
   item => part%first_item2
   do while (associated(item))
      i = i + 1
      cache_arrays%atomidcs2(i) = item%idx
      item => item%next_item
   end do

   item_idx = item_idx + part%n_items1

   child_part => part%first_child_part
   k = 0
   do while (associated(child_part))
      if (DEBUG_TESTS) then
         ! The searches read the children as a range of indices
         if (child_part%global_idx /= cache_arrays%parts(part_idx)%first_child_idx + k) then
            error stop 'convert_parts_recurse: the children of a part are not consecutive'
         end if
      end if
      k = k + 1
      call convert_parts_recurse(child_part, cache_arrays, item_idx)
      child_part => child_part%next_sibling_part
   end do
end subroutine

recursive subroutine convert_chains_recurse(chain, cache_arrays, node_idx, partref_idx, link_idx, &
                                            partial_combinations, total_combinations)
! Store the node chain and its subtree, numbering the nodes in preorder, and
! return the combination statistics of the subtree: total_combinations is
! the number of complete assignments (product over the children of the
! pair choices times their own totals) and partial_combinations the number
! of leaves visited by the local search (sum over the children of the same
! terms). node_idx, partref_idx and link_idx are the last used positions of
! nodes, partref_entries and links. In preorder a node comes before its
! descendants, which the global search relies on, and the links of a node
! come before those of its descendants.
   type(chaintree_node_t), pointer, intent(in) :: chain
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(inout) :: node_idx, partref_idx, link_idx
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

   node_idx = node_idx + 1
   chain_idx = node_idx

   if (DEBUG_TESTS) then
      if (chain_idx > 1) then
         ! The searches index parts with the split part of every non-root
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
         ! assign_node_atoms writes the chosen pair to the first link
         if (chain%n_links < 1) then
            error stop 'convert_chains_recurse: node without links'
         end if
      end if
   end if

   if (associated(chain%split_part)) then
      cache_arrays%nodes(chain_idx)%split_part_idx = chain%split_part%global_idx
   else
      cache_arrays%nodes(chain_idx)%split_part_idx = 0
   end if

   ! Links after the last used position
   cache_arrays%nodes(chain_idx)%first_link = link_idx + 1

   link => chain%first_link
   do while (associated(link))
      link_idx = link_idx + 1
      cache_arrays%links(link_idx)%first_partref = partref_idx + 1

      partref => link%first_partref
      do while (associated(partref))
         partref_idx = partref_idx + 1
         cache_arrays%partref_entries(partref_idx) = partref%part%global_idx
         partref => partref%nextref
      end do

      cache_arrays%links(link_idx)%last_partref = partref_idx
      link => link%next_link
   end do

   cache_arrays%nodes(chain_idx)%last_link = link_idx

   ! Children: each one takes the next index, then its subtree the following
   allocate(cache_arrays%nodes(chain_idx)%child_indices(chain%n_children))
   n_children = 0
   child_chain => chain%first_child_chain
   do while (associated(child_chain))
      n_children = n_children + 1
      cache_arrays%nodes(chain_idx)%child_indices(n_children) = node_idx + 1
      call convert_chains_recurse(child_chain, cache_arrays, node_idx, partref_idx, link_idx, &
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

   allocate(is_last_child(size(cache_arrays%nodes)))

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
   integer(IK) :: child_idx, split_part_idx, first_atom_idx, n_children
   integer(IK) :: i, j

   n_children = size(cache_arrays%nodes(chain_idx)%child_indices)
   do i = 1, n_children
      child_idx = cache_arrays%nodes(chain_idx)%child_indices(i)

      ! Tree drawing prefix
      is_last_child(depth + 1) = (i == n_children)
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
      split_part_idx = cache_arrays%nodes(child_idx)%split_part_idx
      first_atom_idx = cache_arrays%atomidcs1(cache_arrays%parts(split_part_idx)%items_offset+1)
      write(stdout, '(A,"*",I0)') &
         trim(atomic_symbols(atomtypes%parts(atomtypes%itemdir1(first_atom_idx))%elnum)), &
         cache_arrays%parts(split_part_idx)%n_items

      call print_chain_recursive_array(atomtypes, cache_arrays, child_idx, depth + 1, is_last_child)
   end do
end subroutine

end module
