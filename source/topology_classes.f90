! MolAlignLib
! Copyright (C) 2026 José M. Vásquez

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

module topology_classes
! Starting classes of the HNA refinement of the conformer searches
! (refinement::build_cache_arrays): the atom types split by two
! isomorphism invariants of each atom, computed from the bond graph up to
! TOPOLOGY_DEPTH bonds away:
!  - the size of the smallest ring through the atom, if it has at most
!    2*TOPOLOGY_DEPTH + 1 atoms (0 otherwise);
!  - the number of atoms at each bond distance 1..TOPOLOGY_DEPTH.
! Colour refinement cannot separate atoms that only differ in these (e.g.
! the atoms of rings of different sizes whose atoms have the same
! neighborhoods, or the three kinds of carbon of cuneane); starting from
! separate classes, the assignment tree no longer has to split such atoms
! apart by trial (see refinement), and it is smaller. Bond types are not
! used: the HNA refinement takes them into account.
!
! Both invariants come from one breadth-first search per atom, cut off at
! TOPOLOGY_DEPTH, so the cost grows with the number of atoms times the size
! of a neighborhood of that radius. The smallest ring through atom v is the
! smallest d(x) + d(y) + 1 over the bonds x-y between atoms reached through
! different neighbors of v (different branches of the search); a bond
! between two atoms at depth TOPOLOGY_DEPTH closes a ring of
! 2*TOPOLOGY_DEPTH + 1 atoms, so every ring up to that size is found.
use parameters
use common_types
use adjacency
implicit none
private
public split_by_topology

contains

subroutine atom_invariants(adjcs, v, dist, branch, queue, invariants)
! Invariants of atom v: [smallest ring, atoms at distance 1, ...,
! atoms at distance TOPOLOGY_DEPTH]. dist must be -1 for every atom on entry
! and is left so; branch and queue are work arrays of size(adjcs).
   type(adjc_t), dimension(:), intent(in) :: adjcs
   integer(IK), intent(in) :: v
   integer(IK), dimension(:), intent(inout) :: dist, branch, queue
   integer(IK), dimension(0:TOPOLOGY_DEPTH), intent(out) :: invariants
   integer(IK) :: head, tail, u, w, j, ring

   invariants = 0
   ring = huge(ring)

   dist(v) = 0
   branch(v) = 0
   queue(1) = v
   head = 1
   tail = 1

   do while (head <= tail)
      u = queue(head)
      head = head + 1
      do j = 1, adjcs(u)%n_adj
         w = adjcs(u)%list(j)
         if (dist(w) < 0) then
            ! Atoms beyond the cutoff are not visited
            if (dist(u) < TOPOLOGY_DEPTH) then
               dist(w) = dist(u) + 1
               ! The neighbors of v start their own branch
               if (u == v) then
                  branch(w) = w
               else
                  branch(w) = branch(u)
               end if
               tail = tail + 1
               queue(tail) = w
               invariants(dist(w)) = invariants(dist(w)) + 1
            end if
         else if (u /= v .and. w /= v) then
            ! A bond between two branches closes a ring through v
            if (branch(u) /= branch(w)) ring = min(ring, dist(u) + dist(w) + 1)
         end if
      end do
   end do

   if (ring /= huge(ring)) invariants(0) = ring

   ! Leave dist as on entry
   dist(queue(:tail)) = -1
end subroutine

subroutine split_by_topology(adjcs1, adjcs2, atomtypes, classes)
! classes: every part of atomtypes split by the invariants of its atoms
! (atom_invariants), the new parts of a type in the order their invariants
! first appear, molecule 1 first. Atoms of the two molecules with equal
! invariants go to the same part; a part with different numbers of atoms of
! each molecule means that the graphs are not isomorphic, which
! refinement::build_schna_chain reports.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(partition_t), intent(in) :: atomtypes
   type(partition_t), intent(out) :: classes
   ! Local variables
   integer(IK), dimension(:,:), allocatable :: invariants1, invariants2, distinct
   integer(IK), dimension(:), allocatable :: dist, branch, queue
   integer(IK), dimension(:), allocatable :: class1, class2
   type(partition_part_t), dimension(:), allocatable :: parts
   integer(IK) :: i, j, k, atom, n_distinct, n_part, max_atoms

   ! Invariants of every atom of both molecules
   max_atoms = max(size(adjcs1), size(adjcs2))
   allocate (dist(max_atoms), branch(max_atoms), queue(max_atoms))
   dist = -1
   allocate (invariants1(0:TOPOLOGY_DEPTH, size(adjcs1)))
   allocate (invariants2(0:TOPOLOGY_DEPTH, size(adjcs2)))
   do atom = 1, size(adjcs1)
      call atom_invariants(adjcs1, atom, dist, branch, queue, invariants1(:, atom))
   end do
   do atom = 1, size(adjcs2)
      call atom_invariants(adjcs2, atom, dist, branch, queue, invariants2(:, atom))
   end do

   ! Every class is a nonempty part of at most one type, so there are at
   ! most as many classes as atoms
   allocate (parts(size(adjcs1) + size(adjcs2)))
   allocate (distinct(0:TOPOLOGY_DEPTH, size(adjcs1) + size(adjcs2)))
   allocate (class1(size(adjcs1)), class2(size(adjcs2)))
   n_part = 0

   do i = 1, atomtypes%n_part
      ! Class of each atom of the type, numbered after the previous types
      n_distinct = 0
      do j = 1, atomtypes%parts(i)%n_item1
         atom = atomtypes%parts(i)%items1(j)
         class1(atom) = n_part + class_index(invariants1(:, atom))
      end do
      do j = 1, atomtypes%parts(i)%n_item2
         atom = atomtypes%parts(i)%items2(j)
         class2(atom) = n_part + class_index(invariants2(:, atom))
      end do

      ! Sizes of the new parts, then their atoms in the order of the type
      do k = n_part + 1, n_part + n_distinct
         parts(k)%elnum = atomtypes%parts(i)%elnum
         parts(k)%n_item1 = 0
         parts(k)%n_item2 = 0
      end do
      do j = 1, atomtypes%parts(i)%n_item1
         k = class1(atomtypes%parts(i)%items1(j))
         parts(k)%n_item1 = parts(k)%n_item1 + 1
      end do
      do j = 1, atomtypes%parts(i)%n_item2
         k = class2(atomtypes%parts(i)%items2(j))
         parts(k)%n_item2 = parts(k)%n_item2 + 1
      end do
      do k = n_part + 1, n_part + n_distinct
         allocate (parts(k)%items1(parts(k)%n_item1), parts(k)%items2(parts(k)%n_item2))
         parts(k)%n_item1 = 0
         parts(k)%n_item2 = 0
      end do
      do j = 1, atomtypes%parts(i)%n_item1
         atom = atomtypes%parts(i)%items1(j)
         k = class1(atom)
         parts(k)%n_item1 = parts(k)%n_item1 + 1
         parts(k)%items1(parts(k)%n_item1) = atom
      end do
      do j = 1, atomtypes%parts(i)%n_item2
         atom = atomtypes%parts(i)%items2(j)
         k = class2(atom)
         parts(k)%n_item2 = parts(k)%n_item2 + 1
         parts(k)%items2(parts(k)%n_item2) = atom
      end do

      n_part = n_part + n_distinct
   end do

   classes%n_part = n_part
   classes%parts = parts(:n_part)
   classes%itemdir1 = class1
   classes%itemdir2 = class2

contains

   function class_index(atom_invariants) result(idx)
   ! Position of atom_invariants among the distinct invariants of the
   ! current type, added if new
      integer(IK), dimension(0:), intent(in) :: atom_invariants
      integer(IK) :: idx

      do idx = 1, n_distinct
         if (all(distinct(:, idx) == atom_invariants)) return
      end do
      n_distinct = n_distinct + 1
      distinct(:, n_distinct) = atom_invariants
      idx = n_distinct
   end function

end subroutine

end module
