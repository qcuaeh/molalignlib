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

module linked_list_types
! Linked-list (left-child right-sibling) representation of the HNA
! partition tree and the assignment tree, used while they are built, when
! parts are subdivided dynamically. See indexed_list_types for the array
! form used by the searches.
!
! Lists of part references (part_list_t) have three uses, each with its own
! type: plain candidate lists (add_branch_part); the links of assignment
! tree nodes (node_link_t), which record the parts refined at each level;
! and the refinement levels of a partition (level_t, chained in a
! level_chain_t such as hna_chain), which also hold the vertex directory.
!
! Parts keep a global index, assigned at creation from a counter shared by
! all parts of a tree (allocated by the root, pointed to by the others):
! signatures encode it while the tree is built, and it becomes the position
! of the part in the array form. Assignment trees need no counters: the array
! form numbers their nodes and links while converting them.
!
! DEBUG_TESTS checks only guard misuse that would otherwise go unnoticed,
! such as deleting a tree from a node other than its root. A null pointer
! argument needs no check: it stops the program at its first use.
use parameters
use common_types
use sorting
implicit none
private
public isdescendant
public new_root_part
public new_child_part
public new_level_chain
public add_level
public new_root_node
public new_child_node
public add_link
public chain_from_partition
public link_part
public add_new_item1
public add_new_item2
public copy_part_items
public find_child_part
public add_branch_part
public clear_part_list
public delete_level_chain
public delete_assignment_tree
public delete_part_tree
public is_partition_uneven
public operator(.equiv.)

! Atom of a part
type, public :: item_node_t
   integer(IK) :: idx
   type(item_node_t), pointer :: next_item => null()
end type

! Part node pointer
type, public :: part_nodeptr_t
   type(partition_node_t), pointer :: ptr => null()
end type

! List of part references. A candidate list (see add_branch_part) is a
! plain part_list_t; node_link_t and level_t hold one in their parts
! component.
type, public :: part_list_t
   integer(IK) :: n_parts = 0
   type(partref_node_t), pointer :: first_partref => null()
   type(partref_node_t), pointer :: last_partref => null()
end type

! Link of an assignment tree node: the parts refined at one level after the
! individualization of its split part, which the searches replay
type, public :: node_link_t
   type(part_list_t) :: parts
   type(node_link_t), pointer :: next_link => null()
end type

! Refinement level of a partition: its parts, and the vertex directory
! (the part of each atom placed at that level, null for the others)
type, public :: level_t
   type(part_list_t) :: parts
   type(level_t), pointer :: next_level => null()
   type(part_nodeptr_t), dimension(:), allocatable :: itemdir1
   type(part_nodeptr_t), dimension(:), allocatable :: itemdir2
end type

! Sequence of refinement levels of a partition, such as hna_chain.
! n_atoms1 and n_atoms2 size the vertex directories of its levels.
type, public :: level_chain_t
   integer(IK) :: n_atoms1 = 0
   integer(IK) :: n_atoms2 = 0
   type(level_t), pointer :: first_level => null()
   type(level_t), pointer :: last_level => null()
end type

! Assignment tree node, with its chain of links. split_part is the part
! individualized at the node (null for the root).
type, public :: assignment_node_t
   logical(LK) :: is_root = .FALSE.
   integer(IK) :: n_links = 0
   integer(IK) :: n_children = 0
   type(assignment_node_t), pointer :: first_child => null()
   type(assignment_node_t), pointer :: last_child => null()
   type(assignment_node_t), pointer :: next_sibling => null()
   type(node_link_t), pointer :: first_link => null()
   type(node_link_t), pointer :: last_link => null()
   type(partition_node_t), pointer :: split_part => null()
end type

! Part of the HNA partition tree
type, public :: partition_node_t
   integer(IK) :: depth = 0
   integer(IK) :: global_idx = 0
   integer(IK) :: n_items1 = 0
   integer(IK) :: n_items2 = 0
   integer(IK) :: n_children = 0
   integer(IK), pointer :: total_parts => null()
   type(item_node_t), pointer :: first_item1 => null()
   type(item_node_t), pointer :: first_item2 => null()
   type(item_node_t), pointer :: last_item1 => null()
   type(item_node_t), pointer :: last_item2 => null()
   type(partition_node_t), pointer :: parent_part => null()
   type(partition_node_t), pointer :: first_child_part => null()
   type(partition_node_t), pointer :: last_child_part => null()
   type(partition_node_t), pointer :: next_sibling_part => null()
   ! Bond-typed signature: one edge_code(part global_idx, bond type)
   ! per neighbor with a known part, sorted (see
   ! refinement::hna_signature) and compared as a multiset. Empty for
   ! the parts not created by refinement.
   integer(IK), dimension(:), allocatable :: signature
end type

! Reference to a part in a part list
type, public :: partref_node_t
   type(partition_node_t), pointer :: part => null()
   type(partref_node_t), pointer :: nextref => null()
end type

interface operator (.equiv.)
   module procedure signature_equivalence
end interface

contains

function signature_equivalence(signature1, signature2) result(equiv)
! Multiset equality of two signatures. Signatures are sorted
! (refinement::hna_signature), so it is plain array equality.
   integer(IK), dimension(:), intent(in) :: signature1, signature2
   logical(LK) :: equiv

   if (DEBUG_TESTS) then
      ! An unsorted signature would differ from an equal multiset, and the
      ! part being refined would silently get two children for one signature
      if (.not. (is_sorted(signature1) .and. is_sorted(signature2))) then
         error stop 'signature_equivalence: signature is not sorted'
      end if
   end if

   if (size(signature1) /= size(signature2)) then
      equiv = .FALSE.
      return
   end if

   equiv = all(signature1 == signature2)
end function

logical(LK) function isdescendant(part, top_part)
! Whether part lies in the subtree of top_part (excluding top_part itself)
   type(partition_node_t), pointer, intent(in) :: part, top_part
   ! Local variables
   type(partition_node_t), pointer :: up_part

   if (part%depth <= top_part%depth) then
      isdescendant = .FALSE.
      return
   end if

   up_part => part%parent_part
   do while (up_part%depth > top_part%depth)
      up_part => up_part%parent_part
   end do

   isdescendant = associated(up_part, top_part)
end function

function new_bare_part() result(part)
! Part without atoms or children, and with an empty signature
   type(partition_node_t), pointer :: part

   allocate (part)
   allocate (part%signature(0))
end function

function new_root_part() result(part)
   type(partition_node_t), pointer :: part

   part => new_bare_part()
   part%global_idx = 1

   ! Counter shared by the whole tree
   allocate(part%total_parts)
   part%total_parts = 1
end function

function new_child_part(parent_part) result(child_part)
   type(partition_node_t), pointer, intent(inout) :: parent_part
   type(partition_node_t), pointer :: child_part

   child_part => new_bare_part()
   child_part%depth = parent_part%depth + 1
   child_part%parent_part => parent_part

   ! Share the tree counter
   child_part%total_parts => parent_part%total_parts

   child_part%total_parts = child_part%total_parts + 1
   child_part%global_idx = child_part%total_parts

   ! Append to the children of the parent (the part is not linked)
   if (.not. associated(parent_part%first_child_part)) then
      parent_part%first_child_part => child_part
   else
      parent_part%last_child_part%next_sibling_part => child_part
   end if
   parent_part%last_child_part => child_part
   parent_part%n_children = parent_part%n_children + 1
end function

subroutine link_part(list, part)
! Append a reference to part to list (for a level, the vertex directory is
! not updated)
   type(part_list_t), intent(inout) :: list
   type(partition_node_t), target, intent(inout) :: part
   type(partref_node_t), pointer :: newref

   allocate(newref)
   newref%part => part

   if (.not. associated(list%first_partref)) then
      list%first_partref => newref
   else
      list%last_partref%nextref => newref
   end if
   list%last_partref => newref
   list%n_parts = list%n_parts + 1
end subroutine

subroutine add_new_item1(part, idx)
! Append atom idx of molecule 1 to part (no vertex directory is updated)
   type(partition_node_t), target, intent(inout) :: part
   integer(IK), intent(in) :: idx
   type(item_node_t), pointer :: new_item

   allocate(new_item)
   new_item%idx = idx

   if (.not. associated(part%first_item1)) then
      part%first_item1 => new_item
   else
      part%last_item1%next_item => new_item
   end if
   part%last_item1 => new_item
   part%n_items1 = part%n_items1 + 1
end subroutine

subroutine add_new_item2(part, idx)
! Append atom idx of molecule 2 to part (no vertex directory is updated)
   type(partition_node_t), target, intent(inout) :: part
   integer(IK), intent(in) :: idx
   type(item_node_t), pointer :: new_item

   allocate(new_item)
   new_item%idx = idx

   if (.not. associated(part%first_item2)) then
      part%first_item2 => new_item
   else
      part%last_item2%next_item => new_item
   end if
   part%last_item2 => new_item
   part%n_items2 = part%n_items2 + 1
end subroutine

subroutine copy_part_items(orig, dest)
! Append copies of all atoms of orig to dest (no vertex directory is updated)
   type(partition_node_t), intent(inout) :: orig, dest
   type(item_node_t), pointer :: item

   item => orig%first_item1
   do while (associated(item))
      call add_new_item1(dest, item%idx)
      item => item%next_item
   end do

   item => orig%first_item2
   do while (associated(item))
      call add_new_item2(dest, item%idx)
      item => item%next_item
   end do
end subroutine

subroutine delete_node(node)
! Delete an assignment tree node and its links; the referenced parts are
! preserved
   type(assignment_node_t), pointer, intent(inout) :: node
   type(node_link_t), pointer :: link, next_link

   link => node%first_link
   do while (associated(link))
      next_link => link%next_link
      call clear_part_list(link%parts)
      deallocate(link)
      link => next_link
   end do

   deallocate(node)
   node => null()
end subroutine

subroutine delete_assignment_tree(root_node)
! Delete a whole assignment tree: every node and its links. The referenced
! parts are preserved.
   type(assignment_node_t), pointer, intent(inout) :: root_node

   if (DEBUG_TESTS) then
      ! A node does not know its parent, so deleting a subtree would leave
      ! the parent pointing to freed memory
      if (.not. root_node%is_root) then
         error stop 'delete_assignment_tree: root_node is not the root of its tree'
      end if
   end if

   call delete_node_children(root_node)
   call delete_node(root_node)
end subroutine

recursive subroutine delete_node_children(parent_node)
! Delete all descendants of an assignment tree node
   type(assignment_node_t), pointer, intent(in) :: parent_node
   type(assignment_node_t), pointer :: child_node, next_child

   child_node => parent_node%first_child
   do while (associated(child_node))
      next_child => child_node%next_sibling
      call delete_node_children(child_node)
      call delete_node(child_node)
      child_node => next_child
   end do

   parent_node%first_child => null()
   parent_node%last_child => null()
   parent_node%n_children = 0
end subroutine

subroutine clear_part_list(list)
! Free the part references of list, leaving it empty; the parts are
! preserved
   type(part_list_t), intent(inout) :: list
   type(partref_node_t), pointer :: partref, nextref

   partref => list%first_partref
   do while (associated(partref))
      nextref => partref%nextref
      deallocate(partref)
      partref => nextref
   end do

   list%first_partref => null()
   list%last_partref => null()
   list%n_parts = 0
end subroutine

subroutine delete_level_chain(chain)
! Delete a level chain and its levels, with their vertex directories; the
! referenced parts are preserved
   type(level_chain_t), pointer, intent(inout) :: chain
   type(level_t), pointer :: level, next_level

   level => chain%first_level
   do while (associated(level))
      next_level => level%next_level
      call clear_part_list(level%parts)
      deallocate(level)
      level => next_level
   end do

   deallocate(chain)
   chain => null()
end subroutine

subroutine delete_part_tree(partition_tree)
! Delete a whole part tree and its shared counter
   type(partition_node_t), pointer, intent(inout) :: partition_tree

   if (DEBUG_TESTS) then
      ! Only the root owns the shared counter: freeing it from another part
      ! would leave the rest of the tree pointing to freed memory
      if (associated(partition_tree%parent_part)) then
         error stop 'delete_part_tree: partition_tree is not the root of its tree'
      end if
   end if

   call delete_part_children(partition_tree)

   deallocate(partition_tree%total_parts)

   call delete_part(partition_tree)
end subroutine

recursive subroutine delete_part_children(parent_part)
! Delete all descendants of a part
   type(partition_node_t), pointer, intent(in) :: parent_part
   type(partition_node_t), pointer :: child_part, next_child

   child_part => parent_part%first_child_part
   do while (associated(child_part))
      next_child => child_part%next_sibling_part
      call delete_part_children(child_part)
      call delete_part(child_part)

      child_part => next_child
   end do
end subroutine

subroutine delete_part(part_node)
! Delete a single part and its atoms (its children must be deleted
! already). The signature is freed with the part.
   type(partition_node_t), pointer, intent(inout) :: part_node

   call deallocate_items(part_node%first_item1)
   call deallocate_items(part_node%first_item2)

   deallocate(part_node)
   part_node => null()
end subroutine

subroutine deallocate_items(first_item)
   type(item_node_t), pointer, intent(inout) :: first_item
   type(item_node_t), pointer :: item, next_item

   item => first_item
   do while (associated(item))
      next_item => item%next_item
      deallocate(item)
      item => next_item
   end do

   first_item => null()
end subroutine

function new_level_chain(n_atoms1, n_atoms2) result(chain)
! Empty level chain whose vertex directories hold n_atoms1 and n_atoms2
! atoms
   integer(IK), intent(in) :: n_atoms1, n_atoms2
   type(level_chain_t), pointer :: chain

   allocate(chain)
   chain%n_atoms1 = n_atoms1
   chain%n_atoms2 = n_atoms2
end function

function add_level(chain) result(level)
! Append a new level, with an empty vertex directory, to chain
   type(level_chain_t), intent(inout) :: chain
   type(level_t), pointer :: level

   allocate(level)
   ! Every entry starts null (default initialization of part_nodeptr_t)
   allocate(level%itemdir1(chain%n_atoms1))
   allocate(level%itemdir2(chain%n_atoms2))

   if (.not. associated(chain%first_level)) then
      chain%first_level => level
   else
      chain%last_level%next_level => level
   end if
   chain%last_level => level
end function

function new_root_node() result(node)
! Root of an assignment tree
   type(assignment_node_t), pointer :: node

   allocate(node)
   node%is_root = .TRUE.
end function

subroutine add_link(node)
! Append a new, empty link to the assignment tree node
   type(assignment_node_t), intent(inout) :: node
   type(node_link_t), pointer :: link

   allocate(link)

   if (.not. associated(node%first_link)) then
      node%first_link => link
   else
      node%last_link%next_link => link
   end if
   node%last_link => link
   node%n_links = node%n_links + 1
end subroutine

function find_child_part(part, signature) result(child_part)
! Child of part with the given signature, or null if there is none
   type(partition_node_t), intent(in) :: part
   integer(IK), dimension(:), intent(in) :: signature
   type(partition_node_t), pointer :: child_part

   child_part => part%first_child_part
   do while (associated(child_part))
      if (child_part%signature .equiv. signature) then
         return
      end if
      child_part => child_part%next_sibling_part
   end do

   child_part => null()
end function

function chain_from_partition(partition, partition_tree) result(chain)
! Level chain whose first level holds the parts of partition (typically the
! atom types), as children of a new part tree, with a complete vertex
! directory. partition_tree returns the root of that part tree: the caller
! owns it and must delete it with delete_part_tree, after the chain.
   type(partition_t), intent(in) :: partition
   type(partition_node_t), pointer, intent(out) :: partition_tree
   ! Local variables
   type(level_chain_t), pointer :: chain
   type(level_t), pointer :: first_level
   type(partition_node_t), pointer :: new_part
   integer(IK) :: i, j

   partition_tree => new_root_part()
   chain => new_level_chain(size(partition%itemdir1), size(partition%itemdir2))
   first_level => add_level(chain)

   do i = 1, partition%n_parts
      new_part => new_child_part(partition_tree)

      do j = 1, partition%parts(i)%n_items1
         call add_new_item1(new_part, partition%parts(i)%items1(j))
      end do

      do j = 1, partition%parts(i)%n_items2
         call add_new_item2(new_part, partition%parts(i)%items2(j))
      end do

      call link_part(first_level%parts, new_part)
      call update_itemdir(first_level, new_part)
   end do
end function

function new_child_node(node, split_part) result(new_node)
! New assignment tree node below node that individualizes split_part
   type(assignment_node_t), pointer, intent(inout) :: node
   type(partition_node_t), pointer, intent(in) :: split_part
   type(assignment_node_t), pointer :: new_node

   allocate(new_node)
   new_node%split_part => split_part

   ! Append to the children of the parent
   if (.not. associated(node%first_child)) then
      node%first_child => new_node
   else
      node%last_child%next_sibling => new_node
   end if
   node%last_child => new_node

   node%n_children = node%n_children + 1
end function

subroutine add_branch_part(list, part)
! Insert a reference to part in the candidate list list, keeping it sorted
! by increasing size, so that the smallest parts are individualized first.
! Parts with a single pair need no individualization and are skipped.
   type(part_list_t), intent(inout) :: list
   type(partition_node_t), target, intent(in) :: part
   type(partref_node_t), pointer :: partref, prevref, newref

   if (part%n_items1 < 2) return

   allocate(newref)
   newref%part => part

   ! Insert before the first part that is not smaller (at the end if
   ! there is none, which covers the empty list)
   partref => list%first_partref
   prevref => null()

   do while (associated(partref))
      if (part%n_items1 <= partref%part%n_items1) then
         exit
      end if
      prevref => partref
      partref => partref%nextref
   end do

   newref%nextref => partref

   if (associated(prevref)) then
      prevref%nextref => newref
   else
      list%first_partref => newref
   end if

   if (.not. associated(partref)) then
      list%last_partref => newref
   end if

   list%n_parts = list%n_parts + 1
end subroutine

subroutine update_itemdir(level, part)
! Point the vertex directory of level to part for all atoms of part
   type(level_t), intent(inout) :: level
   type(partition_node_t), target, intent(in) :: part
   type(item_node_t), pointer :: item

   item => part%first_item1
   do while (associated(item))
      level%itemdir1(item%idx)%ptr => part
      item => item%next_item
   end do

   item => part%first_item2
   do while (associated(item))
      level%itemdir2(item%idx)%ptr => part
      item => item%next_item
   end do
end subroutine

function is_partition_uneven(list) result(uneven)
! Whether some part of list holds different numbers of atoms of each molecule
   type(part_list_t), intent(in) :: list
   logical(LK) :: uneven
   type(partref_node_t), pointer :: partref

   uneven = .FALSE.
   partref => list%first_partref
   do while (associated(partref))
      if (partref%part%n_items1 /= partref%part%n_items2) then
         uneven = .TRUE.
         return
      end if
      partref => partref%nextref
   end do
end function

end module
