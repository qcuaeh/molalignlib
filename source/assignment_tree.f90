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
! (assignment_local, assignment_pruned and assignment_global):
! individualization of a pair of a split part, replay of the refinement
! recorded in the links of a node, export of the result, and the stereo
! checks of keepstereo_flag (stereo_checks_t).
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
! in molecule 2 do), which the stereo checks rely on.
!
! Stereo checks (keepstereo_flag). A tagged center (see stereo_tags) can be
! checked once the images of all its members (the center and its
! neighbours) are known. With keepstereo_flag the tree is built with nesting
! (refinement::nest_t), which puts the members of every center on one
! root-to-node path, so each center is checked at the node that fixes its
! last member, on the images of the pairs fixed on the path
! (stereo_checks_t%images). The checks depend only on the path, so the
! children of a node stay independent and the searches rank the choices of
! each child by inverted centers, then distance. Every tagged center is
! checked: a center whose members are not on one path means the tree was
! not built with nesting on these tags, which build_stereo_checks treats as
! an internal error.
!
! The atoms of a self-consistent part need not all be equivalent under
! automorphisms (e.g. in regular graphs, or rings of different sizes whose
! atoms have the same neighborhoods), and then some partners of the first
! atom cannot be paired with it: the replay of the refinement gives an
! atom a signature that no child has, or more atoms than a child holds.
! assign_node_atoms then reports the pair choice as infeasible and the
! searches skip it. No such choice extends to an isomorphism: two partners
! that both extend to one are related by an automorphism of molecule 2
! that fixes the pairs already chosen, so they replay identically. The
! partner the tree was built with is feasible, and it need not be the first
! atom of molecule 2 (see refinement).
!
! All procedures work on the array representation of the trees
! (array_trees_t). The per-link vertex directories (itemdir1/2_entries) are
! rewritten while a pair choice is explored and cleared afterwards.
use parameters
use bond_types
use common_types
use permutation
use sorting
use adjacency
use indexed_list_types
use stereo_tags
implicit none
private
public get_mapping
public collect_leaf_assignments
public assign_node_atoms
public clear_node_dirs
public MAPDIST_TOL
public stereo_checks_t
public build_stereo_checks
public count_checked
public count_checked_all

! Tagged centers checked at each node of the tree (see the module header),
! the tags they are checked with, and the images of the pairs fixed on the
! current path of a search (0 elsewhere)
type :: stereo_checks_t
   integer(IK) :: n_center = 0
   type(int_list), dimension(:), allocatable :: checked
   integer(IK), dimension(:), allocatable :: tags1, tags2
   integer(IK), dimension(:), allocatable :: images
end type

! Tolerance of the assignment searches for sums of squared distances
! (mapdist): slack added to the distance budget of the pruned search, and
! rounding allowed when debug checks compare accumulated distances
real(RK), parameter :: MAPDIST_TOL = 1E-6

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
! signature of no child: 0 is returned and the pair choice is infeasible
! (see update_hna_part), so every child must be compared. If the
! signatures match but the counts do not, update_hna_part catches the
! overflow.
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

   child_relative_idx = 0
end function

subroutine get_mapping(cache_arrays, atom_map, mapping1)
! Export a complete atom_map as a permutation array. Once a search is over
! every atom of the tree has been assigned, so every entry of
! atom_map%mapping is defined and it can be copied as it is (see
! permutation::partmap_t). A full subset means a complete map because
! submap_add rejects repeated atoms under RUN_DEBUG_TESTS.
! Under RUN_DEBUG_TESTS the map must also be an isomorphism of the bond graphs
! of cache_arrays, bond types included. The searches combine the choices of
! independent subtrees freely, which is only sure to give an isomorphism
! when the atoms of every split part are equivalent under automorphisms;
! the feasibility checks of assign_node_atoms do not prove it otherwise.
   type(array_trees_t), intent(in) :: cache_arrays
   type(partmap_t), intent(in) :: atom_map
   integer(IK), dimension(:), allocatable, intent(out) :: mapping1

   if (RUN_DEBUG_TESTS) then
      if (atom_map%n_assigned /= size(atom_map%mapping)) then
         error stop 'get_mapping: assignment is incomplete'
      end if
   end if

   mapping1 = atom_map%mapping

   if (RUN_DEBUG_TESTS) then
      if (.not. is_permutation(mapping1)) then
         error stop 'get_mapping: assignment is not a permutation'
      end if
      if (adjacencydiff(mapping1, cache_arrays%adjcs1, cache_arrays%adjcs2) /= 0) then
         error stop 'get_mapping: assignment is not an isomorphism'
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

subroutine update_hna_part(cache_arrays, part_idx, read_link_idx, write_link_idx, atom_map, feasible)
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
! so a part can have any number of children.
! feasible is false when the current pair choices cannot be refined like
! the tree: an atom whose signature matches no child, or a child that would
! receive more atoms than it holds (writing it would overwrite the atoms of
! the next part). Both happen when the atoms of a part are not all
! equivalent under automorphisms (see the module header). The part is then
! left partly refined and no pair is added to atom_map; the caller must
! abandon the pair choice and clear the vertex directories of its node.
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: part_idx, read_link_idx, write_link_idx
   type(partmap_t), intent(inout) :: atom_map
   logical(LK), intent(out) :: feasible
   integer(IK) :: n_filled(cache_arrays%parts(part_idx)%n_child)
   integer(IK) :: signature_size, signature(MAX_COORDNUM)
   integer(IK) :: child_pos, child_idx, item_idx, part_ref_idx
   integer(IK) :: adj_atom
   integer(IK) :: i, j

   feasible = .FALSE.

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
      if (child_pos == 0) return
      child_idx = cache_arrays%parts(part_idx)%first_child_idx + child_pos - 1
      n_filled(child_pos) = n_filled(child_pos) + 1
      ! A replay whose signatures match but whose counts do not would
      ! overwrite the segment of the next part
      if (n_filled(child_pos) > cache_arrays%parts(child_idx)%n_item) return
      cache_arrays%atomidcs1(cache_arrays%parts(child_idx)%items_offset + n_filled(child_pos)) = item_idx

      if (RUN_DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir1_entries(item_idx, write_link_idx))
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
      if (child_pos == 0) return
      child_idx = cache_arrays%parts(part_idx)%first_child_idx + child_pos - 1
      n_filled(child_pos) = n_filled(child_pos) + 1
      if (n_filled(child_pos) > cache_arrays%parts(child_idx)%n_item) return
      cache_arrays%atomidcs2(cache_arrays%parts(child_idx)%items_offset + n_filled(child_pos)) = item_idx

      if (RUN_DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir2_entries(item_idx, write_link_idx))
      cache_arrays%itemdir2_entries(item_idx, write_link_idx) = child_idx
   end do

   ! Both molecules filled every child exactly (equal totals, no overflow)
   call collect_leaf_assignments(cache_arrays, part_idx, atom_map)
   feasible = .TRUE.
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
   if (RUN_DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir1_entries(chosen_item1, first_link_idx))
   if (RUN_DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir2_entries(chosen_item2, first_link_idx))
   cache_arrays%itemdir1_entries(chosen_item1, first_link_idx) = child_part1
   cache_arrays%itemdir2_entries(chosen_item2, first_link_idx) = child_part1

   ! Remaining atoms to the second child
   target_idx = cache_arrays%parts(child_part2)%items_offset
   do i = 1, n_item
      if (i /= chosen_item1_idx) then
         item_idx = cache_arrays%atomidcs1(items_offset + i)
         target_idx = target_idx + 1
         cache_arrays%atomidcs1(target_idx) = item_idx
         if (RUN_DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir1_entries(item_idx, first_link_idx))
         cache_arrays%itemdir1_entries(item_idx, first_link_idx) = child_part2
      end if
   end do

   target_idx = cache_arrays%parts(child_part2)%items_offset
   do i = 1, n_item
      if (i /= chosen_item2_idx) then
         item_idx = cache_arrays%atomidcs2(items_offset + i)
         target_idx = target_idx + 1
         cache_arrays%atomidcs2(target_idx) = item_idx
         if (RUN_DEBUG_TESTS) call check_dir_unset(cache_arrays%itemdir2_entries(item_idx, first_link_idx))
         cache_arrays%itemdir2_entries(item_idx, first_link_idx) = child_part2
      end if
   end do

   call collect_leaf_assignments(cache_arrays, split_part_idx, atom_map)
end subroutine

subroutine check_dir_unset(entry)
! RUN_DEBUG_TESTS: every atom is placed once per link, and the links of a node
! are cleared after every pair choice, so a vertex directory entry is still
! 0 when it is written. A nonzero entry means a missed clear, links that
! overlap, or an atom repeated in a part; its stale part would silently
! enter the signatures of the neighbors.
   integer(IK), intent(in) :: entry

   if (entry /= 0) then
      error stop 'Vertex directory entry written twice'
   end if
end subroutine

subroutine assign_node_atoms(cache_arrays, node_idx, chosen_item1_idx, chosen_item2_idx, atom_map, feasible)
! Assign one pair of the split part of node node_idx and propagate it
! through the links of the node (Pseudocode S3, lines 9-12): the pair goes
! to the vertex directory of the first link, then the parts listed in link
! i are refined reading the vertex directory of link i and writing that of
! link i+1. Every pair fixed on the way is added to atom_map. The
! directories written are cleared with clear_node_dirs.
! feasible is false when the pair choice cannot be refined like the tree
! (see update_hna_part): the propagation stops there and atom_map holds only
! part of the pairs of the choice. The caller must drop them (pairs are only
! appended, so restoring atom_map%n_assigned is enough), clear the
! directories with clear_node_dirs as after any choice, and not search the
! subtree of the node for this choice.
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   integer(IK), intent(in) :: chosen_item1_idx, chosen_item2_idx
   type(partmap_t), intent(inout) :: atom_map
   logical(LK), intent(out) :: feasible
   integer(IK) :: link_idx, part_idx, first_link, last_link
   integer(IK) :: j

   if (RUN_DEBUG_TESTS) then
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

   if (RUN_DEBUG_TESTS) then
      ! The searches only clear links first_link..last_link, so the last link
      ! must have no parts, or its writes to the next link would survive the
      ! reset
      if (cache_arrays%links(last_link)%last_partref >= cache_arrays%links(last_link)%first_partref) then
         error stop 'Last link of the branch has parts to update'
      end if
   end if

   feasible = .TRUE.
   do link_idx = first_link, last_link
      do j = cache_arrays%links(link_idx)%first_partref, cache_arrays%links(link_idx)%last_partref
         part_idx = cache_arrays%partref_entries(j)
         call update_hna_part(cache_arrays, part_idx, link_idx, link_idx + 1, atom_map, feasible)
         ! Parts refined later read the atoms of this one
         if (.not. feasible) return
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

recursive subroutine find_fix_nodes(cache_arrays, node_idx, dry_map, fix_node, feasible)
! Dry descent of the subtree of node node_idx: fix_node(atom) is set to the
! node whose pair choice fixes atom of molecule 1, which does not depend on
! the choice (see the module header). The partners of each split part are
! tried in order, backtracking when a choice leaves a node below with no
! feasible partner. feasible is false when some child has no feasible
! choice; the partners the tree was built with are feasible, so the descent
! from the root is.
   type(array_trees_t), intent(inout) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   type(partmap_t), intent(inout) :: dry_map
   integer(IK), dimension(:), intent(inout) :: fix_node
   logical(LK), intent(out) :: feasible
   integer(IK) :: i, j, child_node_idx, n_before

   feasible = .TRUE.

   do i = 1, size(cache_arrays%nodes(node_idx)%child_indices)
      child_node_idx = cache_arrays%nodes(node_idx)%child_indices(i)
      n_before = dry_map%n_assigned
      do j = 1, cache_arrays%parts(cache_arrays%nodes(child_node_idx)%split_part_idx)%n_item
         call assign_node_atoms(cache_arrays, child_node_idx, 1, j, dry_map, feasible)
         if (feasible) then
            fix_node(dry_map%subset(n_before+1:dry_map%n_assigned)) = child_node_idx
            call find_fix_nodes(cache_arrays, child_node_idx, dry_map, fix_node, feasible)
         end if
         call clear_node_dirs(cache_arrays, child_node_idx)
         if (feasible) exit
         dry_map%n_assigned = n_before
      end do
      if (.not. feasible) return
   end do
end subroutine

subroutine build_stereo_checks(cache_arrays, stereo, checks)
! Node at which each tagged center of molecule 1 is checked: the deepest
! fixing node of its members, whose fixing nodes are all its ancestors on a
! tree built with nesting on stereo%tags1 (see the module header). stereo
! must hold the tags of the bond graphs of cache_arrays.
   type(array_trees_t), intent(inout) :: cache_arrays
   type(stereo_t), intent(in) :: stereo
   type(stereo_checks_t), intent(out) :: checks
   ! Local variables
   integer(IK), dimension(:), allocatable :: parent, depth, fix_node
   integer(IK) :: member_nodes(MAX_COORDNUM + 1)
   integer(IK) :: n_node, n_member, u, i, a, deepest, w
   logical(LK) :: feasible, on_path
   type(partmap_t) :: dry_map

   n_node = size(cache_arrays%nodes)

   ! Parent and depth of every node (preorder: a parent comes first)
   allocate (parent(n_node), depth(n_node))
   parent = 0
   do u = 1, n_node
      do i = 1, size(cache_arrays%nodes(u)%child_indices)
         parent(cache_arrays%nodes(u)%child_indices(i)) = u
      end do
   end do
   depth(1) = 0
   do u = 2, n_node
      depth(u) = depth(parent(u)) + 1
   end do

   ! Fixing node of every atom (1 for the pairs fixed by the partition)
   allocate (fix_node(cache_arrays%n_atom))
   fix_node = 0
   call submap_init(dry_map, cache_arrays%n_atom)
   call collect_leaf_assignments(cache_arrays, 1, dry_map)
   fix_node(dry_map%subset(:dry_map%n_assigned)) = 1
   call find_fix_nodes(cache_arrays, 1, dry_map, fix_node, feasible)
   if (.not. feasible) error stop 'build_stereo_checks: no feasible pair choice'

   checks%tags1 = stereo%tags1
   checks%tags2 = stereo%tags2
   allocate (checks%images(cache_arrays%n_atom))
   checks%images = 0
   allocate (checks%checked(n_node))
   do u = 1, n_node
      allocate (checks%checked(u)%u(0))
   end do

   do a = 1, cache_arrays%n_atom
      if (stereo%tags1(a) == 0) cycle

      n_member = cache_arrays%adjcs1(a)%n_adj + 1
      member_nodes(1) = fix_node(a)
      member_nodes(2:n_member) = fix_node(cache_arrays%adjcs1(a)%list(:n_member-1))

      deepest = member_nodes(1)
      do i = 2, n_member
         if (depth(member_nodes(i)) > depth(deepest)) deepest = member_nodes(i)
      end do

      ! Every member must be fixed on the path to the deepest one
      on_path = .TRUE.
      do i = 1, n_member
         w = deepest
         do while (depth(w) > depth(member_nodes(i)))
            w = parent(w)
         end do
         if (w /= member_nodes(i)) on_path = .FALSE.
      end do

      if (.not. on_path) error stop 'build_stereo_checks: a center is not on one path (tree not nested on these tags)'

      checks%n_center = checks%n_center + 1
      checks%checked(deepest)%u = [checks%checked(deepest)%u, a]
   end do
end subroutine

function count_checked(checks, cache_arrays, node_idx) result(n_inverted)
! Number of inverted centers among those checked at node node_idx, on the
! images of the current path
   type(stereo_checks_t), intent(in) :: checks
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), intent(in) :: node_idx
   integer(IK) :: n_inverted
   integer(IK) :: i

   n_inverted = 0
   do i = 1, size(checks%checked(node_idx)%u)
      if (is_inverted(checks%checked(node_idx)%u(i), cache_arrays%adjcs1, cache_arrays%adjcs2, &
            checks%tags1, checks%tags2, checks%images)) n_inverted = n_inverted + 1
   end do
end function

function count_checked_all(checks, cache_arrays, mapping1) result(n_inverted)
! Number of inverted centers among all those the searches check, for a
! complete mapping (e.g. one not found by a search, such as the greedy one)
   type(stereo_checks_t), intent(in) :: checks
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), dimension(:), intent(in) :: mapping1
   integer(IK) :: n_inverted
   integer(IK) :: u, i

   n_inverted = 0
   do u = 1, size(checks%checked)
      do i = 1, size(checks%checked(u)%u)
         if (is_inverted(checks%checked(u)%u(i), cache_arrays%adjcs1, cache_arrays%adjcs2, &
               checks%tags1, checks%tags2, mapping1)) n_inverted = n_inverted + 1
      end do
   end do
end function

end module
