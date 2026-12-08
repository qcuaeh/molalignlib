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

module stereo_tags
! Local stereochemistry of atom mappings (keepstereo_flag).
!
! A mapping can match the bond graphs and still describe a path that a
! double-ended interpolation cannot follow at low energy: when the images
! of the substituents of an sp3 center are an improper permutation of them
! (e.g. two hydrogens of a methyl group exchanged), going from one
! structure to the other inverts that center through a planar geometry.
! Bond graphs carry no stereo information, so the handedness of every
! center is read once from the coordinates and stored as a tag relative to
! the order of its adjacency list; the searches then compare tags with
! integer arithmetic only.
!
! Tag of center c with neighbours (a1..ak) in adjacency-list order, from the
! unit bond vectors u_i of c to a_i:
!   k = 4:  V = det[u2 - u1, u3 - u1, u4 - u1] / IDEAL_VOLUME4
!   k = 3:  V = det[u1, u2, u3] / IDEAL_VOLUME3   (the lone pair is a fixed
!           fourth substituent)
!   tag = sign(V), or 0 (no constraint) when |V| < PYRAMIDAL_TOL.
! V is the signed volume of the simplex of the substituent directions, which
! changes sign under every odd permutation of them in any geometry, so the
! test below is exact, not only for tetrahedral centers. The IDEAL volumes
! are those of a regular tetrahedron, so |V| is 1 for an ideal sp3 center
! and 0 for a planar one.
!
! A mapping keeps the handedness of center c with image c' when
!   tag1(c) == sgn(pi) * tag2(c')
! where pi sends the position of each neighbour of c in its adjacency list
! to the position of its image in the adjacency list of c'; sgn(pi) is the
! parity of the number of inversions of that sequence. Centers with a zero
! tag in either molecule, or whose image is not bonded to the images of all
! its neighbours, are not constrained.
!
! Coordinates must be unweighted (mass weights scale atoms differently and
! can change the sign); with mirror_flag pass the reflected coordinates of
! molecule 2, which compares with the reflected structure. Rotations and
! translations do not change the tags.
use parameters
use bond_types
use adjacency
use molecule, only: bond_t
implicit none
private
public stereo_t
public compute_stereo_tags
public neighbour_parity
public is_inverted
public count_inverted_centers
public fix_inverted_centers
public untyped_adjcs

! Tags of the atoms of both molecules (+1, -1, or 0 for no constraint),
! relative to the adjacency lists they were computed from
type :: stereo_t
   integer(IK), dimension(:), allocatable :: tags1, tags2
end type

! Smallest number of bonds of a tagged center: 4 tags sp3 centers (CH3,
! CH2, CF3, NH3+, quaternary C, ...); 3 also tags pyramidal centers with a
! lone pair, such as amine N (low inversion barrier), P and S(=O)
integer(IK), parameter :: MIN_CENTER_BONDS = 4

! Smallest |V| (1 for an ideal tetrahedral center, 0 for a planar one) for a
! center to be tagged
real(RK), parameter :: PYRAMIDAL_TOL = 0.3_RK

! det[u2-u1, u3-u1, u4-u1] and det[u1, u2, u3] for unit vectors pointing to
! the vertices of a regular tetrahedron: 16/(3*sqrt(3)) and 4/(3*sqrt(3))
real(RK), parameter :: IDEAL_VOLUME4 = 3.0792014356780038_RK
real(RK), parameter :: IDEAL_VOLUME3 = 0.7698003589195010_RK

contains

pure function cross(a, b) result(c)
   real(RK), intent(in) :: a(3), b(3)
   real(RK) :: c(3)

   c(1) = a(2)*b(3) - a(3)*b(2)
   c(2) = a(3)*b(1) - a(1)*b(3)
   c(3) = a(1)*b(2) - a(2)*b(1)
end function

pure function det3(a, b, c) result(d)
   real(RK), intent(in) :: a(3), b(3), c(3)
   real(RK) :: d

   d = dot_product(a, cross(b, c))
end function

pure function unit_bond(coords, center, atom) result(u)
! Unit vector from center to atom
   real(RK), dimension(:,:), intent(in) :: coords
   integer(IK), intent(in) :: center, atom
   real(RK) :: u(3), length

   u = coords(:, atom) - coords(:, center)
   length = norm2(u)
   if (length > 0) u = u/length
end function

function same_neighbours(adjc, ref_adjc) result(same)
! Whether two adjacency lists of the same atom hold the same neighbours
! through bonds of the same types (in any order)
   type(adjc_t), intent(in) :: adjc, ref_adjc
   logical(LK) :: same
   integer(IK) :: j, p
   logical(LK) :: found

   same = .FALSE.
   if (adjc%n_adj /= ref_adjc%n_adj) return

   do j = 1, adjc%n_adj
      found = .FALSE.
      do p = 1, ref_adjc%n_adj
         if (ref_adjc%list(p) == adjc%list(j)) then
            found = ref_adjc%bondtype(p) == adjc%bondtype(j)
            exit
         end if
      end do
      if (.not. found) return
   end do

   same = .TRUE.
end function

subroutine compute_stereo_tags(adjcs, coords, tags, ref_adjcs)
! Tags of every atom of one molecule, relative to the order of adjcs (see
! the module header). With ref_adjcs (the unedited bond graph, when adjcs
! is a graph edited to agree with the graph of the other molecule) atoms
! whose bonds were edited get no tag: their substituents are not those of
! the structure, so their handedness means nothing.
   type(adjc_t), dimension(:), intent(in) :: adjcs
   real(RK), dimension(:,:), intent(in) :: coords
   integer(IK), dimension(:), allocatable, intent(out) :: tags
   type(adjc_t), dimension(:), intent(in), optional :: ref_adjcs
   integer(IK) :: i, n
   real(RK) :: u(3, 4), volume

   allocate (tags(size(adjcs)))
   tags = 0

   do i = 1, size(adjcs)
      n = adjcs(i)%n_adj
      if (n < MIN_CENTER_BONDS .or. n > 4) cycle
      if (present(ref_adjcs)) then
         if (.not. same_neighbours(adjcs(i), ref_adjcs(i))) cycle
      end if

      u(:, 1) = unit_bond(coords, i, adjcs(i)%list(1))
      u(:, 2) = unit_bond(coords, i, adjcs(i)%list(2))
      u(:, 3) = unit_bond(coords, i, adjcs(i)%list(3))
      if (n == 4) then
         u(:, 4) = unit_bond(coords, i, adjcs(i)%list(4))
         volume = det3(u(:, 2) - u(:, 1), u(:, 3) - u(:, 1), u(:, 4) - u(:, 1))/IDEAL_VOLUME4
      else
         volume = det3(u(:, 1), u(:, 2), u(:, 3))/IDEAL_VOLUME3
      end if

      if (volume >= PYRAMIDAL_TOL) then
         tags(i) = 1
      else if (volume <= -PYRAMIDAL_TOL) then
         tags(i) = -1
      end if
   end do
end subroutine

pure function position_in(adjc, atom) result(pos)
! Position of atom in the adjacency list adjc, 0 if absent
   type(adjc_t), intent(in) :: adjc
   integer(IK), intent(in) :: atom
   integer(IK) :: pos
   integer(IK) :: p

   pos = 0
   do p = 1, adjc%n_adj
      if (adjc%list(p) == atom) then
         pos = p
         return
      end if
   end do
end function

function neighbour_parity(center, adjcs1, adjcs2, images) result(parity)
! Parity (0 or 1) of the number of inversions of the positions, in the
! adjacency list of the image of center, of the images of those neighbours
! of center whose image is known (images(atom) /= 0), taken in the order of
! the adjacency list of center. images maps atoms of molecule 1 to atoms of
! molecule 2 and must give the image of center; without it the parity is 0.
! Neighbours whose image is not bonded to the image of center are skipped.
   integer(IK), intent(in) :: center
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   integer(IK), dimension(:), intent(in) :: images
   integer(IK) :: parity
   integer(IK) :: pos(MAX_COORDNUM)
   integer(IK) :: image, n_pos, j, k, p

   parity = 0
   image = images(center)
   if (image == 0) return

   n_pos = 0
   do j = 1, adjcs1(center)%n_adj
      if (images(adjcs1(center)%list(j)) == 0) cycle
      p = position_in(adjcs2(image), images(adjcs1(center)%list(j)))
      if (p == 0) cycle
      n_pos = n_pos + 1
      pos(n_pos) = p
   end do

   do j = 1, n_pos - 1
      do k = j + 1, n_pos
         if (pos(j) > pos(k)) parity = 1 - parity
      end do
   end do
end function

function is_inverted(center, adjcs1, adjcs2, tags1, tags2, images) result(inverted)
! Whether the mapping given by images (atom of molecule 1 -> atom of
! molecule 2) reverses the handedness of center (see the module header).
! images must give center and all its neighbours; centers with a zero tag,
! or whose image is not bonded to the images of all its neighbours, are
! never inverted.
   integer(IK), intent(in) :: center
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   integer(IK), dimension(:), intent(in) :: tags1, tags2, images
   logical(LK) :: inverted
   integer(IK) :: image, j, sgn

   inverted = .FALSE.
   image = images(center)
   if (image == 0) return
   if (tags1(center) == 0 .or. tags2(image) == 0) return
   if (adjcs1(center)%n_adj /= adjcs2(image)%n_adj) return

   do j = 1, adjcs1(center)%n_adj
      if (images(adjcs1(center)%list(j)) == 0) return
      if (position_in(adjcs2(image), images(adjcs1(center)%list(j))) == 0) return
   end do

   sgn = 1 - 2*neighbour_parity(center, adjcs1, adjcs2, images)
   inverted = tags1(center) /= sgn*tags2(image)
end function

function count_inverted_centers(adjcs1, adjcs2, tags1, tags2, mapping1) result(n_inverted)
! Number of centers that the complete mapping mapping1 inverts
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   integer(IK), dimension(:), intent(in) :: tags1, tags2, mapping1
   integer(IK) :: n_inverted
   integer(IK) :: i

   n_inverted = 0
   do i = 1, size(adjcs1)
      if (tags1(i) == 0) cycle
      if (is_inverted(i, adjcs1, adjcs2, tags1, tags2, mapping1)) n_inverted = n_inverted + 1
   end do
end function

subroutine fix_inverted_centers(types1, adjcs1, adjcs2, tags1, tags2, coords1, coords2, &
      mapping1, n_fixed, n_left)
! Repair, after a search, the centers that the complete mapping mapping1
! inverts by exchanging the images of two equivalent terminal substituents:
! same type in types1, same bond type to the center, and no other bond in
! either structure, e.g. two hydrogens of a methyl or methylene group. The
! exchange is a transposition, so it reverses the parity of the center and
! cures it, and it changes no bond, so the adjacency difference is kept.
! Among the possible exchanges the one that adds the least squared distance
! between coords1 and coords2 is taken, so they should be superposed under
! mapping1. Terminal atoms are bonded to their center only, so the repairs
! of different centers are independent. n_left is the number of inverted
! centers left: those without such a pair (e.g. a tert-butyl carbon whose
! methyl groups are permuted oddly, which needs whole branches exchanged,
! as the search does by nesting the coupled parts; see assignment_tree).
   integer(IK), dimension(:), intent(in) :: types1
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   integer(IK), dimension(:), intent(in) :: tags1, tags2
   real(RK), dimension(:,:), intent(in) :: coords1, coords2
   integer(IK), dimension(:), intent(inout) :: mapping1
   integer(IK), intent(out) :: n_fixed, n_left
   integer(IK) :: i, j, k, p, q, mp, mq, best_p, best_q
   real(RK) :: cost, best_cost

   n_fixed = 0
   n_left = 0

   do i = 1, size(adjcs1)
      if (tags1(i) == 0) cycle
      if (.not. is_inverted(i, adjcs1, adjcs2, tags1, tags2, mapping1)) cycle

      best_p = 0
      best_q = 0
      best_cost = huge(best_cost)

      do j = 1, adjcs1(i)%n_adj - 1
         p = adjcs1(i)%list(j)
         if (adjcs1(p)%n_adj /= 1) cycle
         do k = j + 1, adjcs1(i)%n_adj
            q = adjcs1(i)%list(k)
            if (adjcs1(q)%n_adj /= 1) cycle
            if (types1(p) /= types1(q)) cycle
            if (adjcs1(i)%bondtype(j) /= adjcs1(i)%bondtype(k)) cycle
            mp = mapping1(p)
            mq = mapping1(q)
            if (adjcs2(mp)%n_adj /= 1 .or. adjcs2(mq)%n_adj /= 1) cycle

            cost = sum((coords1(:, p) - coords2(:, mq))**2) &
                 + sum((coords1(:, q) - coords2(:, mp))**2) &
                 - sum((coords1(:, p) - coords2(:, mp))**2) &
                 - sum((coords1(:, q) - coords2(:, mq))**2)
            if (cost < best_cost) then
               best_cost = cost
               best_p = p
               best_q = q
            end if
         end do
      end do

      if (best_p > 0) then
         mp = mapping1(best_p)
         mapping1(best_p) = mapping1(best_q)
         mapping1(best_q) = mp
         n_fixed = n_fixed + 1
         if (RUN_DEBUG_TESTS) then
            if (is_inverted(i, adjcs1, adjcs2, tags1, tags2, mapping1)) then
               error stop 'fix_inverted_centers: a transposition did not cure the center'
            end if
         end if
      else
         n_left = n_left + 1
      end if
   end do
end subroutine

subroutine untyped_adjcs(n_atom, bonds, adjcs)
! Adjacency lists of all n_atom atoms (full indices, padding included) with
! every bond of UNDEFINED_BOND_TYPE. Used to tag and repair the atoms
! excluded from the search (dummy atoms, and hydrogens with heavy_flag),
! which only needs connectivity; bond types to excluded atoms were never
! validated.
   integer(IK), intent(in) :: n_atom
   type(bond_t), dimension(:), intent(in) :: bonds
   type(adjc_t), dimension(:), allocatable, intent(out) :: adjcs
   integer(IK), dimension(:,:), allocatable :: adjmat
   integer(IK) :: i

   allocate (adjmat(n_atom, n_atom))
   adjmat = NO_BOND
   do i = 1, size(bonds)
      adjmat(bonds(i)%atomidx1, bonds(i)%atomidx2) = UNDEFINED_BOND_TYPE
      adjmat(bonds(i)%atomidx2, bonds(i)%atomidx1) = UNDEFINED_BOND_TYPE
   end do

   call adjmat_to_adjcs(adjmat, adjcs)
end subroutine

end module
