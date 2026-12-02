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
! Parts and chain nodes keep a global index, assigned from counters shared
! by all nodes of a tree (allocated by the root, pointed to by the others),
! which becomes their position in the array form. The shared counters of
! atoms, links and part references only size the arrays.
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
public new_bare_link
public add_link
public new_chain_link
public new_root_chain
public new_child_chain
public chain_from_partition
public link_part
public add_new_item1
public add_new_item2
public copy_part_items
public find_child_part
public add_branch_part
public delete_chain_tree
public delete_link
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

! Link of a chain: one refinement level, listing its parts. Links of a
! level chain (new_chain_link) also hold the vertex directory (part of each
! atom placed at that level, null otherwise); links of assignment tree
! nodes (add_link) and candidate lists (new_bare_link) have none.
type, public :: chain_node_t
   integer(IK) :: n_parts = 0
   integer(IK), pointer :: total_partrefs => null()
   type(chain_node_t), pointer :: next_link => null()
   type(partref_node_t), pointer :: first_partref => null()
   type(partref_node_t), pointer :: last_partref => null()
   type(part_nodeptr_t), dimension(:), allocatable :: itemdir1
   type(part_nodeptr_t), dimension(:), allocatable :: itemdir2
end type

! Chain: assignment tree node, or the sequence of refinement levels of a
! partition. split_part is the part individualized at the node (null for
! the root). n_atoms1 and n_atoms2 size the vertex directories of the
! level links, which only root chains have.
type, public :: chaintree_node_t
   integer(IK) :: n_links = 0
   integer(IK) :: n_children = 0
   integer(IK) :: global_idx = 0
   integer(IK) :: n_atoms1 = 0
   integer(IK) :: n_atoms2 = 0
   integer(IK), pointer :: total_chains => null()
   integer(IK), pointer :: total_links => null()
   integer(IK), pointer :: total_partrefs => null()
   type(chaintree_node_t), pointer :: first_child_chain => null()
   type(chaintree_node_t), pointer :: last_child_chain => null()
   type(chaintree_node_t), pointer :: next_sibling_chain => null()
   type(chain_node_t), pointer :: first_link => null()
   type(chain_node_t), pointer :: last_link => null()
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
   integer(IK), pointer :: total_items1 => null()
   integer(IK), pointer :: total_items2 => null()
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

! Reference to a part in a link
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

   ! Counters shared by the whole tree
   allocate(part%total_parts)
   allocate(part%total_items1)
   allocate(part%total_items2)

   part%total_parts = 1
   part%total_items1 = 0
   part%total_items2 = 0
end function

function new_child_part(parent_part) result(child_part)
   type(partition_node_t), pointer, intent(inout) :: parent_part
   type(partition_node_t), pointer :: child_part

   child_part => new_bare_part()
   child_part%depth = parent_part%depth + 1
   child_part%parent_part => parent_part

   ! Share the tree counters
   child_part%total_parts => parent_part%total_parts
   child_part%total_items1 => parent_part%total_items1
   child_part%total_items2 => parent_part%total_items2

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

subroutine link_part(link, part)
! Append a reference to part to link (the vertex directory is not updated)
   type(chain_node_t), target, intent(inout) :: link
   type(partition_node_t), target, intent(inout) :: part
   type(partref_node_t), pointer :: newref

   allocate(newref)
   newref%part => part

   link%total_partrefs = link%total_partrefs + 1

   if (.not. associated(link%first_partref)) then
      link%first_partref => newref
   else
      link%last_partref%nextref => newref
   end if
   link%last_partref => newref
   link%n_parts = link%n_parts + 1
end subroutine

subroutine add_new_item1(part, idx)
! Append atom idx of molecule 1 to part (no vertex directory is updated)
   type(partition_node_t), target, intent(inout) :: part
   integer(IK), intent(in) :: idx
   type(item_node_t), pointer :: new_item

   allocate(new_item)
   new_item%idx = idx

   part%total_items1 = part%total_items1 + 1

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

   part%total_items2 = part%total_items2 + 1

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

subroutine delete_chain(root_chain)
! Delete a chain and its links; the referenced parts are preserved
   type(chaintree_node_t), pointer, intent(inout) :: root_chain
   type(chain_node_t), pointer :: link, next_link

   link => root_chain%first_link
   do while (associated(link))
      next_link => link%next_link
      call delete_link(link)
      link => next_link
   end do

   deallocate(root_chain)
   root_chain => null()
end subroutine

subroutine delete_chain_tree(root_chain)
! Delete a whole chain tree (an assignment tree, or a single chain such as
! hna_chain): every chain node, its links and the counters shared by the
! tree, which new_root_chain allocates. The referenced parts are preserved.
   type(chaintree_node_t), pointer, intent(inout) :: root_chain

   if (DEBUG_TESTS) then
      ! Only the root owns the shared counters: freeing them from another
      ! node would leave the rest of the tree pointing to freed memory
      if (root_chain%global_idx /= 1) then
         error stop 'delete_chain_tree: root_chain is not the root of its tree'
      end if
   end if

   call delete_chain_children(root_chain)

   deallocate(root_chain%total_chains)
   deallocate(root_chain%total_links)
   deallocate(root_chain%total_partrefs)

   call delete_chain(root_chain)
end subroutine

recursive subroutine delete_chain_children(parent_chain)
! Delete all descendants of a chain node (not the shared counters)
   type(chaintree_node_t), pointer, intent(in) :: parent_chain
   type(chaintree_node_t), pointer :: child_chain, next_child

   child_chain => parent_chain%first_child_chain
   do while (associated(child_chain))
      next_child => child_chain%next_sibling_chain
      call delete_chain_children(child_chain)
      call delete_chain(child_chain)
      child_chain => next_child
   end do

   parent_chain%first_child_chain => null()
   parent_chain%last_child_chain => null()
   parent_chain%n_children = 0
end subroutine

subroutine delete_link(link)
! Delete a link and its part references, but not the parts. The vertex
! directory, if any, is freed with the link.
   type(chain_node_t), pointer, intent(inout) :: link
   type(partref_node_t), pointer :: partref, nextref

   partref => link%first_partref
   do while (associated(partref))
      nextref => partref%nextref
      deallocate(partref)
      partref => nextref
   end do

   deallocate(link)
   link => null()
end subroutine

subroutine delete_part_tree(partition_tree)
! Delete a whole part tree and its counters
   type(partition_node_t), pointer, intent(inout) :: partition_tree

   if (DEBUG_TESTS) then
      ! Only the root owns the shared counters: freeing them from another
      ! part would leave the rest of the tree pointing to freed memory
      if (associated(partition_tree%parent_part)) then
         error stop 'delete_part_tree: partition_tree is not the root of its tree'
      end if
   end if

   call delete_part_children(partition_tree)

   deallocate(partition_tree%total_parts)
   deallocate(partition_tree%total_items1)
   deallocate(partition_tree%total_items2)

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

function new_root_chain(n_atoms1, n_atoms2) result(chain)
! Root of a chain tree. n_atoms1 and n_atoms2 size the vertex directories
! of its level links (new_chain_link).
   integer(IK), intent(in) :: n_atoms1, n_atoms2
   type(chaintree_node_t), pointer :: chain

   allocate(chain)
   chain%global_idx = 1
   chain%n_atoms1 = n_atoms1
   chain%n_atoms2 = n_atoms2

   ! Counters shared by the whole tree
   allocate(chain%total_chains)
   allocate(chain%total_links)
   allocate(chain%total_partrefs)
   chain%total_chains = 1
   chain%total_links = 0
   chain%total_partrefs = 0
end function

function new_bare_link() result(link)
! Link outside any chain, used as a candidate list (see add_branch_part)
   type(chain_node_t), pointer :: link

   allocate(link)
end function

subroutine add_link(chain)
! Append a new link, without vertex directory, to chain. The links of
! assignment tree nodes are of this kind: they only list the parts refined
! at each level, which the searches replay on the array form.
   type(chaintree_node_t), target, intent(inout) :: chain
   type(chain_node_t), pointer :: link

   allocate(link)
   link%total_partrefs => chain%total_partrefs

   chain%total_links = chain%total_links + 1

   if (.not. associated(chain%first_link)) then
      chain%first_link => link
   else
      chain%last_link%next_link => link
   end if
   chain%last_link => link
   chain%n_links = chain%n_links + 1
end subroutine

function new_chain_link(chain) result(link)
! Append a new level link, with an empty vertex directory, to the root
! chain chain (e.g. hna_chain)
   type(chaintree_node_t), target, intent(inout) :: chain
   type(chain_node_t), pointer :: link

   if (DEBUG_TESTS) then
      ! Only root chains hold the atom counts that size the directory; any
      ! other chain would get empty directories, written out of bounds
      if (chain%global_idx /= 1) then
         error stop 'new_chain_link: level links belong to root chains only'
      end if
   end if

   call add_link(chain)
   link => chain%last_link

   ! Every entry starts null (default initialization of part_nodeptr_t)
   allocate(link%itemdir1(chain%n_atoms1))
   allocate(link%itemdir2(chain%n_atoms2))
end function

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
! Chain whose first link holds the parts of partition (typically the atom
! types), as children of a new part tree, with a complete vertex directory.
! partition_tree returns the root of that part tree: the caller owns it
! and must delete it with delete_part_tree, after the chain.
   type(partition_t), intent(in) :: partition
   type(partition_node_t), pointer, intent(out) :: partition_tree
   ! Local variables
   type(chaintree_node_t), pointer :: chain
   type(chain_node_t), pointer :: first_link
   type(partition_node_t), pointer :: new_part
   integer(IK) :: i, j

   partition_tree => new_root_part()
   chain => new_root_chain(size(partition%itemdir1), size(partition%itemdir2))
   first_link => new_chain_link(chain)

   do i = 1, partition%n_parts
      new_part => new_child_part(partition_tree)

      do j = 1, partition%parts(i)%n_items1
         call add_new_item1(new_part, partition%parts(i)%items1(j))
      end do

      do j = 1, partition%parts(i)%n_items2
         call add_new_item2(new_part, partition%parts(i)%items2(j))
      end do

      call link_part(first_link, new_part)
      call update_itemdir(first_link, new_part)
   end do
end function

function new_child_chain(chain, split_part) result(new_chain)
! New assignment tree node below chain that individualizes split_part
   type(chaintree_node_t), pointer, intent(inout) :: chain
   type(partition_node_t), pointer, intent(in) :: split_part
   type(chaintree_node_t), pointer :: new_chain

   allocate(new_chain)
   new_chain%split_part => split_part

   ! Share the tree counters
   new_chain%total_chains => chain%total_chains
   new_chain%total_links => chain%total_links
   new_chain%total_partrefs => chain%total_partrefs

   new_chain%total_chains = new_chain%total_chains + 1
   new_chain%global_idx = new_chain%total_chains

   ! Append to the children of the parent
   if (.not. associated(chain%first_child_chain)) then
      chain%first_child_chain => new_chain
   else
      chain%last_child_chain%next_sibling_chain => new_chain
   end if
   chain%last_child_chain => new_chain

   chain%n_children = chain%n_children + 1
end function

subroutine add_branch_part(link, part)
! Insert a reference to part in link, keeping the list sorted by increasing
! size, so that the smallest parts are individualized first. Parts with a
! single pair need no individualization and are skipped. Used for
! candidate lists only, so the global partref counter is not updated.
   type(chain_node_t), target, intent(inout) :: link
   type(partition_node_t), target, intent(in) :: part
   type(partref_node_t), pointer :: partref, prevref, newref

   if (part%n_items1 < 2) return

   allocate(newref)
   newref%part => part

   ! Insert before the first part that is not smaller (at the end if
   ! there is none, which covers the empty list)
   partref => link%first_partref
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
      link%first_partref => newref
   end if

   if (.not. associated(partref)) then
      link%last_partref => newref
   end if

   link%n_parts = link%n_parts + 1
end subroutine

subroutine update_itemdir(link, part)
! Point the vertex directory of link to part for all atoms of part
   type(chain_node_t), target, intent(inout) :: link
   type(partition_node_t), target, intent(in) :: part
   type(item_node_t), pointer :: item

   item => part%first_item1
   do while (associated(item))
      link%itemdir1(item%idx)%ptr => part
      item => item%next_item
   end do

   item => part%first_item2
   do while (associated(item))
      link%itemdir2(item%idx)%ptr => part
      item => item%next_item
   end do
end subroutine

function is_partition_uneven(link) result(uneven)
! Whether some part of link holds different numbers of atoms of each molecule
   type(chain_node_t), pointer, intent(in) :: link
   logical(LK) :: uneven
   type(partref_node_t), pointer :: partref

   uneven = .FALSE.
   partref => link%first_partref
   do while (associated(partref))
      if (partref%part%n_items1 /= partref%part%n_items2) then
         uneven = .TRUE.
         return
      end if
      partref => partref%nextref
   end do
end function

end module
