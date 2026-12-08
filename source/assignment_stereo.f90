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

module assignment_stereo
! Stereo-preserving symmetry-corrected assignment at a fixed relative
! orientation (keepstereo_flag): the assignment that inverts the fewest
! tagged centers (see stereo_tags) and, among those, minimizes the sum of
! squared distances. It is the search of assignment_local with each subtree
! returning a small table instead of a single best assignment.
!
! Where a center is resolved. The atoms of molecule 1 that a node fixes do
! not depend on the pair choices (see assignment_tree), so every atom has a
! fixing node, found once by a dry descent (build_stereo_plan). A center
! depends on the fixing nodes of itself and its neighbours (its members);
! it is resolved at the lowest node R whose subtree, together with the path
! from the root to R, holds all of them. Two cases:
!  - path center: no member is fixed below R. All its images are known once
!    the pair of R is chosen; a nested chain such as the 3 -> 2 hydrogens of
!    a methyl group, or the methyl groups of a tert-butyl carbon, ends here.
!  - open center: members are fixed in two or more child subtrees of R,
!    which the search solves independently, e.g. a CH2 on a mirror plane
!    (propane), where the two hydrogens and the two neighbours belong to
!    sibling subtrees. Its parity is the product of the parities of the
!    subtrees, so each subtree reports the best assignment for each parity.
! Centers whose own image is only chosen below R cannot be split this way;
! they are counted in n_unsupported and left to the caller (e.g. the
! post-hoc repair of stereo_tags::fix_inverted_centers).
!
! Tables. A table holds, for each key, the best partial assignment of a
! subtree (fewest inverted centers, then lowest distance). Bit p - 1 of a
! key at a node is the parity of the images of the members of the p-th open
! center tracked at the node (plan%tracked) known so far
! (stereo_tags::neighbour_parity). Within one table the members covered and
! the sets of their images are the same for all entries (siblings are
! independent), so the final parity of a center is its key bit plus a
! constant, and entries with the same key can be compared. Keys are
! recomputed from the concrete pairs of each candidate rather than
! combined, so they are always exact.
!
! Early checks. The children of a node are combined one at a time, and a
! center resolved at the node is checked on the concrete pairs
! (stereo_tags::is_inverted) as soon as the last child holding one of its
! members has been combined (plan%stage; 0, before any child, for path
! centers). Its bit is then cleared, so entries that differ only in its
! parity merge at once and a chain of coupled siblings keeps one or two
! live bits instead of all of them.
!
! Direct index. A table at a node with k tracked centers is an array of 2**k
! entries indexed by key, with a list of the keys in use, so a candidate
! finds its entry in one step. k is 0 for most nodes and rarely more than 1
! or 2; at most MAX_TRACKED centers are tracked at one node.
!
! There is no branch-and-bound version: per-parity distance budgets would be
! needed, so keepstereo_flag and prune_flag are incompatible.
use parameters
use common_types
use permutation
use euclidean
use indexed_list_types
use stereo_tags
use adjacency
use assignment_tree
implicit none
private
public stereo_plan_t
public build_stereo_plan
public assign_atoms_stereo

! Maximum number of open centers tracked at one node (tables of up to
! 2**MAX_TRACKED entries); open centers that would exceed it are left
! unsupported
integer(IK), parameter :: MAX_TRACKED = 12

! Where each tagged center of molecule 1 is resolved (see the module header)
type :: stereo_plan_t
   integer(IK) :: n_center = 0
   ! Atom of molecule 1 of each center, and the child of its resolution
   ! node after which it is checked (position in child_indices; 0 for path
   ! centers, which are checked before any child)
   integer(IK), dimension(:), allocatable :: center, stage
   ! Per node: centers (indices into center) resolved at the node, and open
   ! centers whose parity is tracked in the keys of its tables (those
   ! resolved at the node or above with members in its subtree)
   type(int_list), dimension(:), allocatable :: resolved, tracked
   ! Open centers (tracked in keys) and tagged centers the search cannot
   ! handle
   integer(IK) :: n_open = 0, n_unsupported = 0
end type

! Best partial assignment of a subtree for one key: its pairs, the number of
! centers it inverts among those resolved in the subtree (-1 for an unused
! entry), and its sum of squared distances
type :: entry_t
   integer(IK) :: n_inverted = -1
   real(RK) :: dist = 0
   integer(IK), dimension(:), allocatable :: atoms1, atoms2
end type

! Entries indexed by key + 1, and the indices in use (in order of first use)
type :: table_t
   integer(IK) :: n = 0
   integer(IK), dimension(:), allocatable :: used
   type(entry_t), dimension(:), allocatable :: e
end type

contains

pure function better(n_a, dist_a, n_b, dist_b) result(is_better)
! Whether (n_a, dist_a) ranks before (n_b, dist_b): fewer inverted centers,
! then lower distance
   integer(IK), intent(in) :: n_a, n_b
   real(RK), intent(in) :: dist_a, dist_b
   logical(LK) :: is_better

   is_better = n_a < n_b .or. (n_a == n_b .and. dist_a < dist_b)
end function

subroutine table_init(table, n_bits)
! Empty table for keys of n_bits bits, reusing the storage of table when it
! has the right size
   type(table_t), intent(inout) :: table
   integer(IK), intent(in) :: n_bits
   integer(IK) :: i, n_entry

   n_entry = 2**n_bits

   if (allocated(table%e)) then
      if (size(table%e) == n_entry) then
         do i = 1, table%n
            table%e(table%used(i))%n_inverted = -1
         end do
         table%n = 0
         return
      end if
      deallocate (table%e, table%used)
   end if

   allocate (table%e(n_entry), table%used(n_entry))
   table%n = 0
end subroutine

subroutine swap_tables(a, b)
   type(table_t), intent(inout) :: a, b
   type(table_t) :: tmp

   call move_alloc(a%e, tmp%e)
   call move_alloc(b%e, a%e)
   call move_alloc(tmp%e, b%e)
   call move_alloc(a%used, tmp%used)
   call move_alloc(b%used, a%used)
   call move_alloc(tmp%used, b%used)
   tmp%n = a%n
   a%n = b%n
   b%n = tmp%n
end subroutine

subroutine offer(table, key, n_inverted, dist, atoms1, atoms2)
! Keep (atoms1, atoms2) as the entry of key if key is new or it ranks
! before the current entry (ties keep the earlier one)
   type(table_t), intent(inout) :: table
   integer(IK), intent(in) :: key
   integer(IK), intent(in) :: n_inverted
   real(RK), intent(in) :: dist
   integer(IK), dimension(:), intent(in) :: atoms1, atoms2
   integer(IK) :: k

   k = key + 1

   if (table%e(k)%n_inverted < 0) then
      table%n = table%n + 1
      table%used(table%n) = k
   else if (.not. better(n_inverted, dist, table%e(k)%n_inverted, table%e(k)%dist)) then
      return
   end if

   table%e(k)%n_inverted = n_inverted
   table%e(k)%dist = dist
   table%e(k)%atoms1 = atoms1
   table%e(k)%atoms2 = atoms2
end subroutine

function tracked_key(plan, cache_arrays, images, node_idx) result(key)
! Key of the assignment given by images for the open centers tracked at
! node node_idx: bit p - 1 for the p-th of them
   type(stereo_plan_t), intent(in) :: plan
   type(array_trees_t), intent(in) :: cache_arrays
   integer(IK), dimension(:), intent(in) :: images
   integer(IK), intent(in) :: node_idx
   integer(IK) :: key
   integer(IK) :: p, c

   key = 0
   do p = 1, size(plan%tracked(node_idx)%u)
      c = plan%tracked(node_idx)%u(p)
      if (neighbour_parity(plan%center(c), cache_arrays%adjcs1, cache_arrays%adjcs2, images) == 1) then
         key = ibset(key, p - 1)
      end if
   end do
end function

function count_inverted_at(plan, cache_arrays, stereo, images, node_idx, stage) result(n_inverted)
! Number of inverted centers among those resolved at node node_idx and
! checked at stage (see the module header), whose images are all in images
   type(stereo_plan_t), intent(in) :: plan
   type(array_trees_t), intent(in) :: cache_arrays
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), intent(in) :: images
   integer(IK), intent(in) :: node_idx, stage
   integer(IK) :: n_inverted
   integer(IK) :: i, k

   n_inverted = 0
   do i = 1, size(plan%resolved(node_idx)%u)
      k = plan%resolved(node_idx)%u(i)
      if (plan%stage(k) /= stage) cycle
      if (is_inverted(plan%center(k), cache_arrays%adjcs1, cache_arrays%adjcs2, &
            stereo%tags1, stereo%tags2, images)) then
         n_inverted = n_inverted + 1
      end if
   end do
end function

subroutine append(list, value)
   type(int_list), intent(inout) :: list
   integer(IK), intent(in) :: value

   list%u = [list%u, value]
end subroutine

recursive subroutine record_fix_nodes(cache_arrays, node_idx, dry_map, fix_node, feasible)
! Dry descent of the subtree of node node_idx: fix_node(atom) is the node
! whose pair choice fixes atom of molecule 1, which does not depend on the
! choice, so any complete feasible choice gives the same fix_node. The
! partners of each split part are tried in order, backtracking when a
! choice leaves a node below with no feasible partner (see
! assignment_tree::assign_node_atoms). The children of a node are
! independent, so each one is solved under the same choice of the node.
! feasible is false when some child has no feasible choice; the partners
! the tree was built with (refinement) are a feasible choice, so the
! descent from the root is.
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
            call record_fix_nodes(cache_arrays, child_node_idx, dry_map, fix_node, feasible)
         end if
         call clear_node_dirs(cache_arrays, child_node_idx)
         if (feasible) exit
         ! Pairs are only appended, so the size is enough to roll back
         dry_map%n_assigned = n_before
      end do
      if (.not. feasible) return
   end do
end subroutine

subroutine build_stereo_plan(cache_arrays, stereo, plan)
! Resolution node of every tagged center of molecule 1, and the open centers
! tracked at every node (see the module header). stereo must hold the tags
! of the bond graphs of cache_arrays.
   type(array_trees_t), intent(inout) :: cache_arrays
   type(stereo_t), intent(in) :: stereo
   type(stereo_plan_t), intent(out) :: plan
   ! Local variables
   integer(IK), dimension(:), allocatable :: parent, depth, fix_node, path_nodes
   integer(IK) :: members(MAX_COORDNUM + 1), member_nodes(MAX_COORDNUM + 1)
   integer(IK) :: n_node, n_atom, n_member, n_path, u, i, k, a, r, f, v, idx, stage
   logical(LK) :: is_open, is_maximal, is_full, feasible
   logical(LK), dimension(:), allocatable :: on_path
   type(partmap_t) :: dry_map

   n_node = size(cache_arrays%nodes)
   n_atom = cache_arrays%n_atom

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

   ! Fixing node of every atom of molecule 1 (1 for the pairs fixed by the
   ! self-consistent partition)
   allocate (fix_node(n_atom))
   fix_node = 0
   call submap_init(dry_map, n_atom)
   call collect_leaf_assignments(cache_arrays, 1, dry_map)
   fix_node(dry_map%subset(:dry_map%n_assigned)) = 1
   call record_fix_nodes(cache_arrays, 1, dry_map, fix_node, feasible)
   if (.not. feasible) error stop 'build_stereo_plan: no feasible pair choice'

   if (RUN_DEBUG_TESTS) then
      if (any(fix_node == 0)) error stop 'build_stereo_plan: some atom is never fixed'
   end if

   allocate (plan%resolved(n_node), plan%tracked(n_node))
   do u = 1, n_node
      allocate (plan%resolved(u)%u(0), plan%tracked(u)%u(0))
   end do
   allocate (plan%center(n_atom), plan%stage(n_atom))
   allocate (path_nodes(n_node), on_path(n_node))
   on_path = .FALSE.

   do a = 1, n_atom
      if (stereo%tags1(a) == 0) cycle

      n_member = cache_arrays%adjcs1(a)%n_adj + 1
      members(1) = a
      members(2:n_member) = cache_arrays%adjcs1(a)%list(:n_member-1)
      member_nodes(:n_member) = fix_node(members(:n_member))

      ! Resolution node: lowest common ancestor of the fixing nodes that are
      ! not proper ancestors of other fixing nodes
      r = 0
      do k = 1, n_member
         is_maximal = .TRUE.
         do i = 1, n_member
            if (member_nodes(i) /= member_nodes(k) .and. is_ancestor(member_nodes(k), member_nodes(i))) then
               is_maximal = .FALSE.
               exit
            end if
         end do
         if (.not. is_maximal) cycle
         if (r == 0) then
            r = member_nodes(k)
         else
            r = common_ancestor(r, member_nodes(k))
         end if
      end do

      ! The image of the center must be known where it is resolved
      if (.not. is_ancestor(member_nodes(1), r)) then
         plan%n_unsupported = plan%n_unsupported + 1
         cycle
      end if

      is_open = .FALSE.
      do k = 2, n_member
         if (member_nodes(k) /= r .and. is_ancestor(r, member_nodes(k))) is_open = .TRUE.
      end do

      ! Nodes that track an open center: those from each member fixed below
      ! r up to r. It is checked after the last child of r on these paths.
      n_path = 0
      stage = 0
      if (is_open) then
         do k = 2, n_member
            f = member_nodes(k)
            if (f == r .or. .not. is_ancestor(r, f)) cycle
            v = f
            do
               if (.not. on_path(v)) then
                  on_path(v) = .TRUE.
                  n_path = n_path + 1
                  path_nodes(n_path) = v
               end if
               if (v == r) exit
               if (parent(v) == r) stage = max(stage, child_position(r, v))
               v = parent(v)
            end do
         end do
         on_path(path_nodes(:n_path)) = .FALSE.

         is_full = .FALSE.
         do i = 1, n_path
            if (size(plan%tracked(path_nodes(i))%u) >= MAX_TRACKED) is_full = .TRUE.
         end do
         if (is_full) then
            plan%n_unsupported = plan%n_unsupported + 1
            cycle
         end if
      end if

      plan%n_center = plan%n_center + 1
      idx = plan%n_center
      plan%center(idx) = a
      plan%stage(idx) = stage
      call append(plan%resolved(r), idx)

      if (is_open) then
         plan%n_open = plan%n_open + 1
         do i = 1, n_path
            call append(plan%tracked(path_nodes(i)), idx)
         end do
      end if
   end do

contains

   function is_ancestor(x, y) result(is_anc)
   ! Whether node x is node y or one of its ancestors
      integer(IK), intent(in) :: x, y
      logical(LK) :: is_anc
      integer(IK) :: w

      w = y
      do while (depth(w) > depth(x))
         w = parent(w)
      end do
      is_anc = w == x
   end function

   function child_position(x, y) result(pos)
   ! Position of node y among the children of node x
      integer(IK), intent(in) :: x, y
      integer(IK) :: pos

      do pos = 1, size(cache_arrays%nodes(x)%child_indices)
         if (cache_arrays%nodes(x)%child_indices(pos) == y) return
      end do
      error stop 'build_stereo_plan: node is not a child'
   end function

   function common_ancestor(x, y) result(z)
   ! Lowest common ancestor of nodes x and y
      integer(IK), intent(in) :: x, y
      integer(IK) :: z, w

      z = x
      w = y
      do while (depth(z) > depth(w))
         z = parent(z)
      end do
      do while (depth(w) > depth(z))
         w = parent(w)
      end do
      do while (z /= w)
         z = parent(z)
         w = parent(w)
      end do
   end function

end subroutine

recursive subroutine solve_unit(coords1, coords2, cache_arrays, plan, stereo, images, node_idx, unit_table)
! Table of the best assignments of node node_idx and its subtree, keyed by
! the open centers tracked at the node and resolved above it. For the root
! (node 1) the pairs fixed by the partition play the role of the pair
! choice, and the table has a single entry. images holds the pairs fixed on
! the path from the root (0 elsewhere); it is restored on return.
! Pair choices that the tree cannot refine (see
! assignment_tree::assign_node_atoms) are skipped, and a choice whose child
! has an empty table offers nothing, so the table of a node with no feasible
! choice is empty.
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   type(stereo_plan_t), intent(in) :: plan
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), intent(inout) :: images
   integer(IK), intent(in) :: node_idx
   type(table_t), intent(out) :: unit_table
   ! Local variables
   type(partmap_t) :: level_map
   type(table_t) :: acc, next, child_table
   integer(IK), dimension(:), allocatable :: own1, own2, done_mask
   integer(IK) :: no_atoms(0)
   integer(IK) :: n_choice, n_child, n_bits, n_inverted, i, j, k, p, ia, ic, ea, ec
   integer(IK) :: child_node_idx, key
   real(RK) :: own_dist
   logical(LK) :: feasible

   if (node_idx == 1) then
      n_choice = 1
   else
      n_choice = cache_arrays%parts(cache_arrays%nodes(node_idx)%split_part_idx)%n_item
   end if
   n_child = size(cache_arrays%nodes(node_idx)%child_indices)
   n_bits = size(plan%tracked(node_idx)%u)

   ! done_mask(i): key bits of the open centers resolved here and checked
   ! once i children are combined, cleared from then on
   allocate (done_mask(0:n_child))
   done_mask = 0
   do i = 1, size(plan%resolved(node_idx)%u)
      k = plan%resolved(node_idx)%u(i)
      do p = 1, n_bits
         if (plan%tracked(node_idx)%u(p) == k) then
            done_mask(plan%stage(k):) = ibset(done_mask(plan%stage(k):), p - 1)
         end if
      end do
   end do

   call submap_init(level_map, cache_arrays%n_atom)
   call table_init(unit_table, n_bits)

   ! Pair the first atom of molecule 1 with each atom of molecule 2
   do j = 1, n_choice
      level_map%n_assigned = 0
      if (node_idx == 1) then
         call collect_leaf_assignments(cache_arrays, 1, level_map)
      else
         call assign_node_atoms(cache_arrays, node_idx, 1, j, level_map, feasible)
         if (.not. feasible) then
            call clear_node_dirs(cache_arrays, node_idx)
            cycle
         end if
      end if
      own1 = level_map%subset(:level_map%n_assigned)
      own2 = level_map%mapping(own1)
      own_dist = sqdistsum(own1, level_map%mapping, coords1, coords2)

      ! The pairs of this choice are known to the subtrees below, and they
      ! complete the path centers resolved here
      images(own1) = own2

      call table_init(acc, n_bits)
      n_inverted = count_inverted_at(plan, cache_arrays, stereo, images, node_idx, 0)
      key = iand(tracked_key(plan, cache_arrays, images, node_idx), not(done_mask(0)))
      call offer(acc, key, n_inverted, own_dist, no_atoms, no_atoms)

      ! Combine the tables of the children, one at a time, checking the
      ! centers whose last member is in the child just combined
      do i = 1, n_child
         child_node_idx = cache_arrays%nodes(node_idx)%child_indices(i)
         call solve_unit(coords1, coords2, cache_arrays, plan, stereo, images, child_node_idx, child_table)

         call table_init(next, n_bits)
         do ia = 1, acc%n
            ea = acc%used(ia)
            images(acc%e(ea)%atoms1) = acc%e(ea)%atoms2
            do ic = 1, child_table%n
               ec = child_table%used(ic)
               images(child_table%e(ec)%atoms1) = child_table%e(ec)%atoms2

               n_inverted = acc%e(ea)%n_inverted + child_table%e(ec)%n_inverted &
                     + count_inverted_at(plan, cache_arrays, stereo, images, node_idx, i)
               key = iand(tracked_key(plan, cache_arrays, images, node_idx), not(done_mask(i)))

               images(child_table%e(ec)%atoms1) = 0

               call offer(next, key, n_inverted, &
                     acc%e(ea)%dist + child_table%e(ec)%dist, &
                     [acc%e(ea)%atoms1, child_table%e(ec)%atoms1], &
                     [acc%e(ea)%atoms2, child_table%e(ec)%atoms2])
            end do
            images(acc%e(ea)%atoms1) = 0
         end do

         call swap_tables(acc, next)
      end do

      ! Every center resolved here is checked: add the pairs of this choice
      do ia = 1, acc%n
         ea = acc%used(ia)
         call offer(unit_table, ea - 1, acc%e(ea)%n_inverted, acc%e(ea)%dist, &
               [own1, acc%e(ea)%atoms1], [own2, acc%e(ea)%atoms2])
      end do

      images(own1) = 0
      if (node_idx /= 1) call clear_node_dirs(cache_arrays, node_idx)
   end do
end subroutine

subroutine assign_atoms_stereo(coords1, coords2, cache_arrays, plan, stereo, mapping1, mapdist, n_inverted)
! Assignment at fixed orientation that inverts the fewest centers resolved
! by plan (n_inverted) and, among those, has the lowest sum of squared
! distances (mapdist). plan comes from build_stereo_plan with the same
! cache_arrays and stereo.
   real(RK), intent(in) :: coords1(:,:), coords2(:,:)
   type(array_trees_t), intent(inout) :: cache_arrays
   type(stereo_plan_t), intent(in) :: plan
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), allocatable, intent(out) :: mapping1
   real(RK), intent(out) :: mapdist
   integer(IK), intent(out) :: n_inverted
   ! Local variables
   integer(IK), dimension(:), allocatable :: images
   integer(IK) :: best
   type(table_t) :: root_table

   allocate (images(cache_arrays%n_atom))
   images = 0

   call solve_unit(coords1, coords2, cache_arrays, plan, stereo, images, 1, root_table)

   ! Every open center is resolved at the root or below, so the root table
   ! has a single key. It has an entry because the pair choices the tree
   ! was built with are feasible (see assignment_tree::assign_node_atoms).
   if (root_table%n == 0) error stop 'assign_atoms_stereo: no feasible assignment'
   if (root_table%n /= 1) error stop 'assign_atoms_stereo: the root table has more than one entry'
   best = root_table%used(1)

   allocate (mapping1(cache_arrays%n_atom))
   mapping1 = 0
   mapping1(root_table%e(best)%atoms1) = root_table%e(best)%atoms2
   mapdist = root_table%e(best)%dist
   n_inverted = root_table%e(best)%n_inverted

   if (RUN_DEBUG_TESTS) then
   block
      integer(IK) :: k, n_check
      if (.not. is_permutation(mapping1)) then
         error stop 'assign_atoms_stereo: assignment is not a permutation'
      end if
      ! See assignment_tree::get_mapping
      if (adjacencydiff(mapping1, cache_arrays%adjcs1, cache_arrays%adjcs2) /= 0) then
         error stop 'assign_atoms_stereo: assignment is not an isomorphism'
      end if
      if (abs(mapdist - sqdistsum(mapping1, coords1, coords2)) > MAPDIST_TOL) then
         error stop 'assign_atoms_stereo: accumulated distance does not match the assignment'
      end if
      n_check = 0
      do k = 1, plan%n_center
         if (is_inverted(plan%center(k), cache_arrays%adjcs1, cache_arrays%adjcs2, &
               stereo%tags1, stereo%tags2, mapping1)) n_check = n_check + 1
      end do
      if (n_check /= n_inverted) then
         error stop 'assign_atoms_stereo: counted inversions do not match the assignment'
      end if
   end block
   end if
end subroutine

end module
