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

module refinement
! Hierarchical Neighborhood of Atoms (HNA) partitioning of two molecules and
! construction of the assignment tree (Pseudocodes S1 and S2 of
! J. Chem. Theory Comput., doi:10.1021/acs.jctc.6c00545).
!
! The partition is kept as a part tree: refining a leaf part turns it into
! a branch whose children group its atoms by signature. Refinement levels
! are recorded in a level chain (hna_chain); each level lists the parts of
! that level and holds the vertex directory (itemdir) of the atoms placed
! at that level. Assignment tree nodes have links that list the parts
! refined at each level after the individualization of their split part,
! so the search can replay the refinement; they need no vertex directory,
! because the searches keep their own (indexed_list_types).
!
! Each split part is individualized by pairing its first atom of molecule 1
! with one atom of molecule 2, the partner. The atoms of a self-consistent
! part need not all be equivalent under automorphisms (e.g. in regular
! graphs, or rings of different sizes whose atoms have the same
! neighborhoods), so a partner can make the partition uneven although the
! graphs are isomorphic. The tree is then rebuilt from scratch with the next
! partner (build_cache_arrays): the partners of the splits, in the order the
! builder makes them, form a choice list that is searched depth first, the
! first atom of every split part being tried first. Choosing the partners
! along an isomorphism keeps the partition even, so isomorphic graphs are
! only rejected if MAX_TREE_BUILDS builds are not enough. The builder is
! deterministic, so a split is always made on the same part as long as the
! choices before it are the same. With USE_TOPOLOGY_CLASSES the refinement
! starts from the atom types split by topological invariants
! (topology_classes), which separates many such atoms from the start.
!
! Partners are given by their position in the part, the part being left in
! the order it was built: the searches replay a part in the order of its
! parent's atoms, which is that order, so the partner used to build a node
! is the one at the same position in the search, and the searches try every
! position (assignment_tree).
use parameters
use common_types
use sorting
use adjacency
use linked_list_types
use indexed_list_types
use error_codes
use topology_classes
implicit none
private
public refine_hna_partition
public build_cache_arrays
public delete_hna_chain
public MAX_NEST_COMBINATIONS

! Stereo nesting (build_cache_arrays with nest_tags; Alternative A of the
! stereo design note). A tagged center of molecule 1 whose members (the
! center and its neighbours) would be fixed in sibling subtrees is an open
! center, which the plain search cannot check. With nesting, after the path
! of a split part has been built (split_dependent_parts), every part that is
! still a leaf in the candidate list being processed, or in a list that
! encloses it, and that holds a member of a center with a member among the
! atoms moved by that path, is added to the candidates of the path. It is
! then built inside the subtree of the path instead of as its sibling; the
! enclosing loops skip it because it is no longer a leaf. Applied at every
! level, this puts the members of every center on one root-to-node path, so
! the search only needs to check each center at the node that fixes its
! last member (assignment_nested). A part nested here multiplies the
! choices of its subtree by those of the path above it, so the product of
! the sizes of the parts nested after one path is capped at
! MAX_NEST_COMBINATIONS; parts beyond the cap stay siblings and their
! centers are left to the post-search repair.
integer(IK), parameter :: MAX_NEST_COMBINATIONS = 4096

type :: nest_t
   logical(LK) :: on = .FALSE.
   ! Tags of molecule 1 (nonzero for centers)
   integer(IK), dimension(:), allocatable :: tags1
   ! Parts nested, and parts left as siblings by the cap
   integer(IK) :: n_nested = 0, n_capped = 0
end type

! Pointer to a candidate list, for the stack of enclosing lists
type :: list_ptr_t
   type(part_list_t), pointer :: p => null()
end type

! Builds of the assignment tree tried by build_cache_arrays before the
! graphs are reported not isomorphic. Graphs whose first build succeeds,
! which are the vast majority, are built once.
integer(IK), parameter :: MAX_TREE_BUILDS = 1000

! Partner choices of one build of the assignment tree (see the module
! header). choice(k) is the position, in its split part, of the partner of
! molecule 2 of the k-th split; n_option(k) is the size of that part, as
! recorded by the last build that reached the split. n_split counts the
! splits of the current build and failed_split is the split after which the
! partition became uneven, 0 if none.
type :: build_choices_t
   integer(IK), dimension(:), allocatable :: choice, n_option
   integer(IK) :: n_split = 0
   integer(IK) :: failed_split = 0
end type

contains

function hna_signature(adjc, itemdir) result(signature)
! Signature of an atom (SIG in the paper): one edge_code per neighbor with a
! part in itemdir, combining the part index and the bond type. Signatures
! are compared as multisets; they are returned sorted so that equal
! multisets are equal arrays (see linked_list_types::signature_equivalence).
! Neighbors without a part in itemdir are left out, as in
! assignment_tree::update_hna_part.
   type(adjc_t), intent(in) :: adjc
   type(part_nodeptr_t), dimension(:), intent(in) :: itemdir
   integer(IK), dimension(:), allocatable :: signature
   ! Local variables
   integer(IK) :: codes(MAX_COORDNUM)
   integer(IK) :: n_code, j
   type(partition_node_t), pointer :: neighbor_part

   n_code = 0
   do j = 1, adjc%n_adj
      neighbor_part => itemdir(adjc%list(j))%ptr
      if (associated(neighbor_part)) then
         n_code = n_code + 1
         codes(n_code) = edge_code(neighbor_part%global_idx, adjc%bondtype(j))
      end if
   end do

   call insertion_sort(codes(:n_code))
   signature = codes(:n_code)
end function

subroutine refine_hna_part(adjcs1, adjcs2, itemdir1, itemdir2, part, level)
! Subdivide the leaf part `part` by signature (Pseudocode S1): one child per
! distinct signature, added to level, and every atom placed in its child and
! in the vertex directory of level. A part whose atoms share one signature
! gets a single child.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(part_nodeptr_t), dimension(:), intent(in) :: itemdir1, itemdir2
   type(partition_node_t), pointer, intent(inout) :: part
   type(level_t), intent(inout) :: level
   ! Local variables
   type(item_node_t), pointer :: item
   type(partition_node_t), pointer :: child_part
   integer(IK), dimension(:), allocatable :: signature

   if (RUN_DEBUG_TESTS) then
      ! Existing children would be matched by signature and receive atoms
      ! a second time
      if (part%n_child /= 0) then
         error stop 'refine_hna_part: part is not a leaf'
      end if
   end if

   ! Atoms of molecule 1
   item => part%first_item1
   do while (associated(item))
      signature = hna_signature(adjcs1(item%idx), itemdir1)
      child_part => find_child_part(part, signature)
      if (.not. associated(child_part)) then
         child_part => new_child_part(part)
         child_part%signature = signature
         call link_part(level%parts, child_part)
      end if
      call add_new_item1(child_part, item%idx)
      level%itemdir1(item%idx)%ptr => child_part
      item => item%next_item
   end do

   ! Atoms of molecule 2
   item => part%first_item2
   do while (associated(item))
      signature = hna_signature(adjcs2(item%idx), itemdir2)
      child_part => find_child_part(part, signature)
      if (.not. associated(child_part)) then
         child_part => new_child_part(part)
         child_part%signature = signature
         call link_part(level%parts, child_part)
      end if
      call add_new_item2(child_part, item%idx)
      level%itemdir2(item%idx)%ptr => child_part
      item => item%next_item
   end do
end subroutine

subroutine refine_hna_partition(adjcs1, adjcs2, hna_chain, n_split)
! One refinement step of the whole partition: every part of the last level
! of hna_chain is subdivided into a new level. n_split is the number of
! parts gained, zero once the partition is self-consistent.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(level_chain_t), pointer, intent(inout) :: hna_chain
   integer(IK), intent(out) :: n_split
   ! Local variables
   type(level_t), pointer :: level, new_level
   type(partref_node_t), pointer :: partref

   n_split = 0

   level => hna_chain%last_level
   new_level => add_level(hna_chain)

   partref => level%parts%first_partref
   do while (associated(partref))
      call refine_hna_part(adjcs1, adjcs2, level%itemdir1, level%itemdir2, partref%part, new_level)
      n_split = n_split + partref%part%n_child - 1
      partref => partref%nextref
   end do
end subroutine

subroutine build_schna_chain(adjcs1, adjcs2, atomtypes, hna_chain, hna_tree, error_code)
! Self-consistent HNA partition of both molecules: starting from the atom
! types, refine until no part splits. The result is the last level of
! hna_chain. Fails with ERROR_NOT_CONFORMERS when a part holds
! different numbers of atoms of each molecule (non-isomorphic graphs).
!
! hna_chain and hna_tree (the part tree its levels refer to) are returned
! on success and on error; the caller owns both and must free them with
! delete_hna_chain.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(partition_t), intent(in) :: atomtypes
   type(level_chain_t), pointer, intent(out) :: hna_chain
   type(partition_node_t), pointer, intent(out) :: hna_tree
   integer(IK), intent(out) :: error_code
   ! Local variables
   integer(IK) :: n_split

   error_code = SUCCESS

   hna_chain => chain_from_partition( atomtypes, hna_tree)

   do
      call refine_hna_partition(adjcs1, adjcs2, hna_chain, n_split)
      if (n_split == 0) exit
   end do

   if (is_partition_uneven(hna_chain%last_level%parts)) then
      error_code = ERROR_NOT_CONFORMERS
      return
   end if
end subroutine

subroutine delete_hna_chain(hna_chain, hna_tree)
! Free what chain_from_partition or build_schna_chain returns: the chain
! first (its levels refer to the parts), then the part tree. Both are
! always associated, also when build_schna_chain fails.
   type(level_chain_t), pointer, intent(inout) :: hna_chain
   type(partition_node_t), pointer, intent(inout) :: hna_tree

   call delete_level_chain(hna_chain)
   call delete_part_tree(hna_tree)
end subroutine

function would_part_split(adjcs1, adjcs2, itemdir1, itemdir2, part) result(would_split)
! Whether the atoms of part have more than one signature under itemdir
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(part_nodeptr_t), dimension(:), intent(in) :: itemdir1, itemdir2
   type(partition_node_t), pointer, intent(inout) :: part
   ! Local variables
   logical(LK) :: would_split
   type(item_node_t), pointer :: item1, item2
   integer(IK), dimension(:), allocatable :: signature, reference

   would_split = .FALSE.
   item1 => part%first_item1
   item2 => part%first_item2

   ! Reference signature from the first atom. Parts are never empty, but
   ! before the evenness check a part can hold atoms of molecule 2 only:
   ! non-isomorphic graphs can pass the self-consistent check and become
   ! uneven after an individualization.
   if (associated(item1)) then
      reference = hna_signature(adjcs1(item1%idx), itemdir1)
      item1 => item1%next_item
   else
      reference = hna_signature(adjcs2(item2%idx), itemdir2)
      item2 => item2%next_item
   end if

   ! Compare the remaining atoms of both molecules
   do while (associated(item1))
      signature = hna_signature(adjcs1(item1%idx), itemdir1)
      if (.not. (signature .equiv. reference)) then
         would_split = .TRUE.
         return
      end if
      item1 => item1%next_item
   end do

   do while (associated(item2))
      signature = hna_signature(adjcs2(item2%idx), itemdir2)
      if (.not. (signature .equiv. reference)) then
         would_split = .TRUE.
         return
      end if
      item2 => item2%next_item
   end do
end function

subroutine refine_branched_hna_partition(adjcs1, adjcs2, hna_chain, branch, branch_parts, n_split)
! Refinement step during assignment tree construction (Pseudocode S2, lines
! 10-12). Unlike refine_hna_partition, only parts that actually split are
! subdivided; the others are carried over to the new level without
! entering its vertex directory. Each part that splits is recorded in the
! current link of the node `branch`, so the search can replay the step, and
! its children are added to branch_parts as candidates for later
! individualization. n_split is the number of parts that split.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(level_chain_t), pointer, intent(inout) :: hna_chain
   type(assignment_node_t), pointer, intent(inout) :: branch
   type(part_list_t), intent(inout) :: branch_parts
   integer(IK), intent(out) :: n_split
   ! Local variables
   type(level_t), pointer :: level, next_level
   type(partref_node_t), pointer :: partref
   type(partition_node_t), pointer :: child_part
   logical(LK), dimension(:), allocatable :: will_split
   integer(IK) :: i

   n_split = 0

   level => hna_chain%last_level
   allocate(will_split(level%parts%n_part))

   ! Find the parts that split
   partref => level%parts%first_partref
   do i = 1, level%parts%n_part
      will_split(i) = would_part_split(adjcs1, adjcs2, level%itemdir1, level%itemdir2, &
            partref%part)
      partref => partref%nextref
   end do

   ! New levels and links are only created when some part splits
   if (.not. any(will_split)) return

   next_level => add_level(hna_chain)

   partref => level%parts%first_partref
   do i = 1, level%parts%n_part
      if (will_split(i)) then
         call refine_hna_part(adjcs1, adjcs2, level%itemdir1, level%itemdir2, &
               partref%part, next_level)
         call link_part(branch%last_link%parts, partref%part)
         child_part => partref%part%first_child_part
         do while (associated(child_part))
            call add_branch_part(branch_parts, child_part)
            child_part => child_part%next_sibling_part
         end do
         n_split = n_split + 1
      else
         call link_part(next_level%parts, partref%part)
      end if

      partref => partref%nextref
   end do
   call add_link(branch)
end subroutine

subroutine split_part_first(part, level, partner_pos)
! Individualize a pair of part (Pseudocode S2, lines 8-9): its first atom of
! molecule 1 and its atom of molecule 2 at position partner_pos go to a new
! first child and the rest to a second child, both added to level and to
! its vertex directory. The order of the atoms of part is not changed.
   type(partition_node_t), pointer, intent(inout) :: part
   type(level_t), intent(inout) :: level
   integer(IK), intent(in) :: partner_pos
   ! Local variables
   type(partition_node_t), pointer :: child_part
   type(item_node_t), pointer :: item1, item2, partner
   integer(IK) :: pos

   if (RUN_DEBUG_TESTS) then
      ! The searches expect exactly two children, the pair and the rest
      if (part%n_child /= 0) then
         error stop 'split_part_first: part is not a leaf'
      end if
      ! An uneven part would give uneven children, and a single pair would
      ! leave an empty second child
      if (part%n_item1 /= part%n_item2 .or. part%n_item1 < 2) then
         error stop 'split_part_first: part is uneven or has a single pair'
      end if
      if (partner_pos < 1 .or. partner_pos > part%n_item2) then
         error stop 'split_part_first: partner position out of range'
      end if
   end if

   ! Partner of the first atom of molecule 1
   partner => part%first_item2
   do pos = 2, partner_pos
      partner => partner%next_item
   end do

   ! Individualized pair
   child_part => new_child_part(part)
   call link_part(level%parts, child_part)
   call add_new_item1(child_part, part%first_item1%idx)
   call add_new_item2(child_part, partner%idx)
   level%itemdir1(part%first_item1%idx)%ptr => child_part
   level%itemdir2(partner%idx)%ptr => child_part

   ! Remaining atoms. Each molecule is walked on its own, so that a part
   ! with more atoms of one molecule neither drops atoms of molecule 2 nor
   ! reads past the end of the list of molecule 2.
   child_part => new_child_part(part)
   call link_part(level%parts, child_part)

   item1 => part%first_item1%next_item
   do while (associated(item1))
      call add_new_item1(child_part, item1%idx)
      level%itemdir1(item1%idx)%ptr => child_part
      item1 => item1%next_item
   end do

   item2 => part%first_item2
   do while (associated(item2))
      if (.not. associated(item2, partner)) then
         call add_new_item2(child_part, item2%idx)
         level%itemdir2(item2%idx)%ptr => child_part
      end if
      item2 => item2%next_item
   end do
end subroutine

recursive subroutine split_dependent_parts(adjcs1, adjcs2, hna_chain, branch, branch_parts, &
      branching_part, part_to_split, choices, error_code)
! Create a child node of branch for part_to_split, individualize its first
! pair and refine to self-consistency (Pseudocode S2, lines 6-14). While a
! part with several pairs descending from branching_part remains, it is
! split in turn under a new nested node, so the degeneracy of branching_part
! is resolved along a single path of nodes. On return branch points to the
! deepest node of that path, and branch_parts holds the children of all
! parts that split on the way. The partner of each split is taken from
! choices; when a split makes the partition uneven, its number is left in
! choices%failed_split (see build_cache_arrays).
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(level_chain_t), pointer, intent(inout) :: hna_chain
   type(assignment_node_t), pointer, intent(inout) :: branch
   type(part_list_t), intent(inout) :: branch_parts
   type(partition_node_t), pointer, intent(in) :: branching_part
   type(partition_node_t), pointer, intent(inout) :: part_to_split
   type(build_choices_t), intent(inout) :: choices
   integer(IK), intent(out) :: error_code
   ! Local variables
   type(partref_node_t), pointer :: partref
   type(partition_node_t), pointer :: next_part_to_split
   type(level_t), pointer :: level, next_level
   type(partition_node_t), pointer :: child_part
   integer(IK) :: n_split, k

   error_code = SUCCESS

   level => hna_chain%last_level
   next_level => add_level(hna_chain)

   ! New assignment tree node for this split part
   branch => new_child_node(branch, part_to_split)
   call add_link(branch)

   ! Carry the other parts over to the new level
   partref => level%parts%first_partref
   do while (associated(partref))
      if (.not. associated(partref%part, part_to_split)) then
         call link_part(next_level%parts, partref%part)
      end if
      partref => partref%nextref
   end do

   ! Partner of this split (each split individualizes a pair, so there are
   ! fewer splits than atoms)
   choices%n_split = choices%n_split + 1
   k = choices%n_split
   choices%n_option(k) = part_to_split%n_item2
   call split_part_first(part_to_split, next_level, choices%choice(k))

   child_part => part_to_split%first_child_part
   do while (associated(child_part))
      call add_branch_part(branch_parts, child_part)
      child_part => child_part%next_sibling_part
   end do

   ! Refine to self-consistency
   do
      call refine_branched_hna_partition(adjcs1, adjcs2, hna_chain, branch, branch_parts, n_split)
      if (n_split == 0) exit
   end do

   if (is_partition_uneven(hna_chain%last_level%parts)) then
      choices%failed_split = k
      error_code = ERROR_NOT_CONFORMERS
      return
   end if

   ! Next degenerate part descending from branching_part
   next_part_to_split => null()
   partref => hna_chain%last_level%parts%first_partref
   do while (associated(partref) .and. .not. associated(next_part_to_split))
      if (partref%part%n_item1 >= 2) then
         if (isdescendant(partref%part, branching_part)) then
            next_part_to_split => partref%part
         end if
      end if
      partref => partref%nextref
   end do

   if (associated(next_part_to_split)) then
      call split_dependent_parts(adjcs1, adjcs2, hna_chain, branch, branch_parts, branching_part, &
            next_part_to_split, choices, error_code)
   end if
end subroutine

recursive subroutine split_independent_parts(adjcs1, adjcs2, hna_chain, branch, branch_parts, &
      choices, error_code, nest, outer_lists)
! Build the subtrees of the independent parts in branch_parts (outer loop
! and recursion of Pseudocode S2). Each part that is still a leaf (not
! subdivided by earlier individualizations) starts a path of nodes below
! branch; the parts split along that path are then processed recursively
! below its deepest node. branch_parts is sorted by part size, so the
! smallest parts are individualized first.
! With nest%on, parts coupled by a tagged center to the atoms moved by a
! path are nested inside its subtree (see nest_t); outer_lists are the
! candidate lists that enclose branch_parts, which may hold such parts.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(level_chain_t), pointer, intent(inout) :: hna_chain
   type(assignment_node_t), pointer, intent(inout) :: branch
   type(part_list_t), target, intent(in) :: branch_parts
   type(build_choices_t), intent(inout) :: choices
   integer(IK), intent(out) :: error_code
   type(nest_t), intent(inout) :: nest
   type(list_ptr_t), dimension(:), intent(in) :: outer_lists
   ! Local variables
   type(part_list_t), target :: new_branch_parts
   type(assignment_node_t), pointer :: new_branch
   type(partref_node_t), pointer :: partref
   type(list_ptr_t), dimension(size(outer_lists) + 1) :: lists
   integer(IK), dimension(:), allocatable :: leaf_before

   error_code = SUCCESS

   lists(:size(outer_lists)) = outer_lists
   lists(size(lists))%p => branch_parts

   partref => branch_parts%first_partref
   do while (associated(partref))
      if (partref%part%n_child == 0) then
         new_branch => branch
         if (nest%on) call leaf_parts_of_atoms(hna_chain, leaf_before)
         ! Candidate list for this subtree only: emptied once it is processed
         call split_dependent_parts(adjcs1, adjcs2, hna_chain, new_branch, new_branch_parts, &
               partref%part, partref%part, choices, error_code)
         if (error_code == SUCCESS) then
            if (nest%on) call nest_coupled_parts(adjcs1, hna_chain, nest, leaf_before, lists, &
                  new_branch_parts)
            call split_independent_parts(adjcs1, adjcs2, hna_chain, new_branch, new_branch_parts, &
                  choices, error_code, nest, lists)
         end if
         call clear_part_list(new_branch_parts)
         if (error_code /= SUCCESS) return
      end if
      partref => partref%nextref
   end do
end subroutine

subroutine leaf_parts_of_atoms(hna_chain, leaf)
! Index of the current (leaf) part of every atom of molecule 1: the parts of
! the last level of hna_chain, which always form the whole partition
   type(level_chain_t), pointer, intent(in) :: hna_chain
   integer(IK), dimension(:), allocatable, intent(inout) :: leaf
   type(partref_node_t), pointer :: partref
   type(item_node_t), pointer :: item

   if (.not. allocated(leaf)) allocate (leaf(hna_chain%n_atom1))
   leaf = 0
   partref => hna_chain%last_level%parts%first_partref
   do while (associated(partref))
      item => partref%part%first_item1
      do while (associated(item))
         leaf(item%idx) = partref%part%global_idx
         item => item%next_item
      end do
      partref => partref%nextref
   end do
end subroutine

subroutine nest_coupled_parts(adjcs1, hna_chain, nest, leaf_before, lists, new_branch_parts)
! Add to new_branch_parts (the candidates of the path just built) every part
! that is still a leaf in lists and holds a member of a tagged center with a
! member among the atoms the path moved (those whose part changed since
! leaf_before), as long as the product of the sizes of the parts added stays
! within MAX_NEST_COMBINATIONS (see nest_t)
   type(adjc_t), dimension(:), intent(in) :: adjcs1
   type(level_chain_t), pointer, intent(in) :: hna_chain
   type(nest_t), intent(inout) :: nest
   integer(IK), dimension(:), intent(in) :: leaf_before
   type(list_ptr_t), dimension(:), intent(in) :: lists
   type(part_list_t), intent(inout) :: new_branch_parts
   ! Local variables
   integer(IK), dimension(:), allocatable :: leaf_after
   logical(LK), dimension(size(adjcs1)) :: marked
   type(partref_node_t), pointer :: partref
   type(partition_node_t), pointer :: part
   integer(IK) :: a, j, l, product

   call leaf_parts_of_atoms(hna_chain, leaf_after)

   ! Centers with a member moved by the path
   marked = .FALSE.
   do a = 1, size(adjcs1)
      if (leaf_after(a) == leaf_before(a)) cycle
      if (nest%tags1(a) /= 0) marked(a) = .TRUE.
      do j = 1, adjcs1(a)%n_adj
         if (nest%tags1(adjcs1(a)%list(j)) /= 0) marked(adjcs1(a)%list(j)) = .TRUE.
      end do
   end do
   if (.not. any(marked)) return

   ! Leaf parts holding a member of one of them, innermost list first
   product = 1
   do l = size(lists), 1, -1
      partref => lists(l)%p%first_partref
      do while (associated(partref))
         part => partref%part
         if (part%n_child == 0) then
            if (holds_member(part) .and. .not. in_list(new_branch_parts, part)) then
               if (product*part%n_item1 > MAX_NEST_COMBINATIONS) then
                  nest%n_capped = nest%n_capped + 1
               else
                  product = product*part%n_item1
                  call add_branch_part(new_branch_parts, part)
                  nest%n_nested = nest%n_nested + 1
               end if
            end if
         end if
         partref => partref%nextref
      end do
   end do

contains

   function holds_member(part) result(holds)
   ! Whether part holds a marked center or a neighbour of one
      type(partition_node_t), intent(in) :: part
      logical(LK) :: holds
      type(item_node_t), pointer :: item
      integer(IK) :: q, k

      holds = .TRUE.
      item => part%first_item1
      do while (associated(item))
         q = item%idx
         if (marked(q)) return
         do k = 1, adjcs1(q)%n_adj
            if (marked(adjcs1(q)%list(k))) return
         end do
         item => item%next_item
      end do
      holds = .FALSE.
   end function

   function in_list(list, part) result(found)
      type(part_list_t), intent(in) :: list
      type(partition_node_t), target, intent(in) :: part
      logical(LK) :: found
      type(partref_node_t), pointer :: ref

      found = .TRUE.
      ref => list%first_partref
      do while (associated(ref))
         if (associated(ref%part, part)) return
         ref => ref%nextref
      end do
      found = .FALSE.
   end function

end subroutine

subroutine build_cache_arrays(adjcs1, adjcs2, atomtypes, cache_arrays, error_code, nest_tags, n_nested, n_capped)
! Self-consistent HNA partition (build_schna_chain) and assignment tree
! (build_assignment_tree) of both molecules, in the array form used by the
! searches (assignment_tree and the search modules). The linked lists are
! only used while building and are freed before returning, on success and
! on error. Fails
! with ERROR_NOT_CONFORMERS when the bond graphs are found not to
! be isomorphic.
!
! When a partner makes the partition uneven, the tree is rebuilt with the
! next choice list in depth-first order (see the module header): the partner
! of the failed split is advanced, the later splits go back to their first
! atom, and when the failed split has no partner left, the split before it
! is advanced instead. The graphs are reported not isomorphic when every
! choice list has failed or after MAX_TREE_BUILDS builds. The
! self-consistent partition is built once: only its unevenness is a proof
! that the graphs are not isomorphic. With USE_TOPOLOGY_CLASSES it starts
! from the atom types split by topological invariants (topology_classes),
! which are the same in isomorphic graphs.
! With nest_tags (the stereo tags of molecule 1), parts coupled by a tagged
! center are nested (see nest_t); n_nested and n_capped return how many
! parts the last build nested and how many the cap left as siblings.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(partition_t), intent(in) :: atomtypes
   type(array_trees_t), intent(out) :: cache_arrays
   integer(IK), intent(out) :: error_code
   integer(IK), dimension(:), intent(in), optional :: nest_tags
   integer(IK), intent(out), optional :: n_nested, n_capped
   ! Local variables
   type(level_chain_t), pointer :: hna_chain
   type(partition_node_t), pointer :: hna_tree
   type(build_choices_t) :: choices
   type(partition_t) :: start_classes
   type(nest_t) :: nest
   integer(IK) :: n_build, k

   if (present(nest_tags)) then
      nest%on = .TRUE.
      nest%tags1 = nest_tags
   end if

   if (USE_TOPOLOGY_CLASSES) then
      call split_by_topology(adjcs1, adjcs2, atomtypes, start_classes)
      call build_schna_chain(adjcs1, adjcs2, start_classes, hna_chain, hna_tree, error_code)
   else
      call build_schna_chain(adjcs1, adjcs2, atomtypes, hna_chain, hna_tree, error_code)
   end if

   if (error_code == SUCCESS) then
      ! Every split individualizes a pair of atoms
      allocate (choices%choice(size(adjcs1)), choices%n_option(size(adjcs1)))
      choices%choice = 1
      choices%n_option = 0

      do n_build = 1, MAX_TREE_BUILDS
         choices%n_split = 0
         choices%failed_split = 0
         nest%n_nested = 0
         nest%n_capped = 0
         call build_assignment_tree(adjcs1, adjcs2, hna_chain%last_level, choices, &
               cache_arrays, error_code, nest)
         if (error_code /= ERROR_NOT_CONFORMERS) exit
         if (choices%failed_split == 0) exit

         ! Next choice list: advance the last split that has a partner left,
         ! from the failed one back
         k = choices%failed_split
         choices%choice(k + 1:) = 1
         do while (k >= 1)
            if (choices%choice(k) < choices%n_option(k)) exit
            choices%choice(k) = 1
            k = k - 1
         end do
         ! Every choice list failed: the graphs are not isomorphic
         if (k == 0) exit
         choices%choice(k) = choices%choice(k) + 1
      end do
   end if

   call delete_hna_chain(hna_chain, hna_tree)
   if (present(n_nested)) n_nested = nest%n_nested
   if (present(n_capped)) n_capped = nest%n_capped
end subroutine

subroutine build_assignment_tree( adjcs1, adjcs2, hna_level, choices, cache_arrays, error_code, nest)
! Build the assignment tree from the self-consistent HNA partition hna_level
! (Pseudocode S2) and store it, together with the partition tree and the
! adjacency lists, in the fixed-size arrays used by the searches. The
! partition is rebuilt under a fresh root with one child per part of
! hna_level; all parts with several pairs are the initial candidates for
! individualization. The partners of the splits are taken from choices (see
! build_cache_arrays); hna_level is not modified, so the tree can be
! rebuilt from it.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(level_t), intent(in) :: hna_level
   type(build_choices_t), intent(inout) :: choices
   type(array_trees_t), intent(out) :: cache_arrays
   integer(IK), intent(out) :: error_code
   type(nest_t), intent(inout) :: nest
   ! Local variables
   type(list_ptr_t), dimension(0) :: no_lists
   type(partition_node_t), pointer :: partition_tree
   type(assignment_node_t), pointer :: assignment_tree
   type(level_chain_t), pointer :: hna_chain
   type(part_list_t), target :: branch_parts
   type(partition_node_t), pointer :: child_part
   type(level_t), pointer :: first_level
   type(partref_node_t), pointer :: partref

   error_code = SUCCESS

   partition_tree => new_root_part()
   assignment_tree => new_root_node()
   hna_chain => new_level_chain( size(hna_level%itemdir1), size(hna_level%itemdir2))
   first_level => add_level( hna_chain)

   partref => hna_level%parts%first_partref
   do while (associated( partref))
      child_part => new_child_part( partition_tree)
      call link_part(first_level%parts, child_part)
      call copy_part_items( partref%part, child_part)
      call add_branch_part( branch_parts, child_part)
      partref => partref%nextref
   end do

   call split_independent_parts( adjcs1, adjcs2, hna_chain, assignment_tree, branch_parts, &
         choices, error_code, nest, no_lists)

   if (error_code == SUCCESS) then
      ! Array representation for the searches
      call cache_trees( partition_tree, assignment_tree, adjcs1, adjcs2, cache_arrays)
   end if

   ! The searches only use cache_arrays: free the linked lists, on success
   ! and on error. Levels, nodes and candidate lists refer to the parts, so
   ! they go first and the part tree last.
   call clear_part_list( branch_parts)
   call delete_level_chain( hna_chain)
   call delete_assignment_tree( assignment_tree)
   call delete_part_tree( partition_tree)
end subroutine

end module
