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

module stereo_repair
! Search over the symmetries of molecule 1 for a mapping with the same
! adjacency difference (keepstereo_flag: the repair of inverted centers;
! without align_flag: the pairing of every result in the frame where the
! RMSD is computed).
!
! If sigma is an automorphism of the bond graph of molecule 1 (it keeps the
! atom types and the bonds, with their types), the mapping M o sigma, which
! sends atom i to M(sigma(i)), sends the bonds of molecule 1 to the same set
! of images as M, so it has the same adjacency difference.
!
! The automorphisms are the isomorphisms of molecule 1 with itself, which
! the assignment tree enumerates (refinement::build_cache_arrays on
! adjcs1 against itself), so the search is one conformer assignment search
! at fixed orientation of molecule 1 onto a copy of itself that carries
! molecule 2 pulled back through M:
!   coordinates  copy(j) = coords2(M(j))
!   tags         copy(j) = sgn(pi_j) * tags2(M(j)), where pi_j sends the
!                position of each neighbour of j in adjcs1(j) to that of its
!                image in adjcs2(M(j)); 0 if M does not keep the bonds of j
! so that the check of center c under sigma is the check of c under
! M o sigma (the parities of the two neighbour permutations multiply). The
! tree is built with nesting on the tags of molecule 1, so every center is
! checked (see assignment_tree), and the result inverts the fewest centers
! of all the mappings M o sigma and, among those, has the least weighted
! sum of squared distances to coords2. sigma = identity is a feasible
! assignment, so its cost is the budget of the pruned search.
!
! With fixed (atoms whose image must not change, such as the atoms included
! in the search when the excluded ones are paired), those atoms get types
! of their own, so sigma fixes them; centers whose cure would need a fixed
! atom moved stay inverted and are counted in n_left.
use parameters
use common_types
use error_codes
use adjacency
use euclidean
use stereo_tags
use indexed_list_types
use refinement
use assignment_tree
use assignment_pruned
implicit none
private
public repair_by_symmetry

contains

subroutine repair_by_symmetry(types1, adjcs1, adjcs2, tags1, tags2, coords1, coords2, &
      mapping1, n_fixed, n_left, fixed, weights, always)
! Replace mapping1 by the mapping mapping1 o sigma that inverts the fewest
! centers and then has the least sum of squared distances, weighted by
! weights (of molecule 1) if given (see the module header). types1 are the
! atom types of molecule 1 (equal types may be exchanged); coords2 must be
! in the frame of coords1 in which the distances count. Without always, a
! mapping that inverts no center is returned unchanged; with always it is
! searched too (all-zero tags: a search on distance only). n_fixed is the
! number of inverted centers removed and n_left the number left.
   integer(IK), dimension(:), intent(in) :: types1
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   integer(IK), dimension(:), intent(in) :: tags1, tags2
   real(RK), dimension(:,:), intent(in) :: coords1, coords2
   integer(IK), dimension(:), intent(inout) :: mapping1
   integer(IK), intent(out) :: n_fixed, n_left
   logical(LK), dimension(:), intent(in), optional :: fixed
   real(RK), dimension(:), intent(in), optional :: weights
   logical(LK), intent(in), optional :: always
   ! Local variables
   integer(IK) :: n_atom, n_before, budget_inv, i, error_code
   integer(IK), dimension(:), allocatable :: self_types, sigma, identity
   real(RK), dimension(:,:), allocatable :: wcoords1, wcoords2p
   real(RK) :: budget_dist
   type(stereo_t) :: pulled
   type(partition_t) :: self_parts
   type(array_trees_t) :: cache_arrays
   type(stereo_checks_t) :: checks
   logical(LK) :: search_always

   n_atom = size(adjcs1)
   n_before = count_inverted_centers(adjcs1, adjcs2, tags1, tags2, mapping1)
   n_fixed = 0
   n_left = n_before
   search_always = .FALSE.
   if (present(always)) search_always = always
   if (n_before == 0 .and. .not. search_always) return

   ! Types of the copy: those of molecule 1, and one of its own for every
   ! atom that must keep its image
   self_types = types1
   if (present(fixed)) then
      do i = 1, n_atom
         if (fixed(i)) self_types(i) = maxval(types1) + i
      end do
   end if
   call self_partition(self_types, self_parts)

   ! Molecule 2 pulled back through mapping1, and the weights: sigma keeps
   ! the types, so an atom and its image under sigma have the same weight
   ! and scaling both sides by its square root weights the distances
   wcoords1 = coords1
   wcoords2p = coords2(:, mapping1)
   if (present(weights)) then
      do i = 1, n_atom
         wcoords1(:, i) = sqrt(weights(i))*wcoords1(:, i)
         wcoords2p(:, i) = sqrt(weights(i))*wcoords2p(:, i)
      end do
   end if
   pulled%tags1 = tags1
   allocate (pulled%tags2(n_atom))
   do i = 1, n_atom
      pulled%tags2(i) = pulled_tag(i)
   end do

   ! Automorphism tree of molecule 1, nested on its tags
   call build_cache_arrays(adjcs1, adjcs1, self_parts, cache_arrays, error_code, tags1)
   if (error_code /= SUCCESS) error stop 'repair_by_symmetry: no assignment tree of a molecule with itself'
   call build_stereo_checks(cache_arrays, pulled, checks)

   ! sigma = identity bounds the search
   identity = [(i, i = 1, n_atom)]
   budget_inv = count_checked_all(checks, cache_arrays, identity)
   budget_dist = sqdistsum(identity, wcoords1, wcoords2p)
   call assign_atoms_local_pruned(wcoords1, wcoords2p, cache_arrays, sigma, budget_dist, &
         checks, budget_inv)

   if (RUN_DEBUG_TESTS) then
      if (adjacencydiff(mapping1(sigma), adjcs1, adjcs2) /= adjacencydiff(mapping1, adjcs1, adjcs2)) then
         error stop 'repair_by_symmetry: the search changed the adjacency difference'
      end if
      if (count_inverted_centers(adjcs1, adjcs2, tags1, tags2, mapping1(sigma)) /= budget_inv) then
         error stop 'repair_by_symmetry: counted inversions do not match the mapping'
      end if
      if (budget_inv > n_before) error stop 'repair_by_symmetry: the search inverted more centers'
   end if

   mapping1 = mapping1(sigma)
   n_left = budget_inv
   n_fixed = n_before - n_left

contains

   integer(IK) function pulled_tag(j)
   ! Tag of atom j of the copy: that of its image, in the order of adjcs1(j)
      integer(IK), intent(in) :: j
      integer(IK) :: image, k, m
      logical(LK) :: bonded

      pulled_tag = 0
      image = mapping1(j)
      if (tags2(image) == 0) return
      if (adjcs1(j)%n_adj /= adjcs2(image)%n_adj) return
      do k = 1, adjcs1(j)%n_adj
         bonded = .FALSE.
         do m = 1, adjcs2(image)%n_adj
            if (adjcs2(image)%list(m) == mapping1(adjcs1(j)%list(k))) bonded = .TRUE.
         end do
         if (.not. bonded) return
      end do
      pulled_tag = (1 - 2*neighbour_parity(j, adjcs1, adjcs2, mapping1))*tags2(image)
   end function

end subroutine

subroutine self_partition(types, parts)
! Flat partition of the atoms of one molecule by type, with the same atoms
! on both sides (for the isomorphisms of a molecule with itself)
   integer(IK), dimension(:), intent(in) :: types
   type(partition_t), intent(out) :: parts
   integer(IK), dimension(:), allocatable :: part_of_type, n_item
   integer(IK) :: i, p

   allocate (part_of_type(minval(types):maxval(types)))
   part_of_type = 0
   parts%n_part = 0
   allocate (parts%itemdir1(size(types)))
   do i = 1, size(types)
      if (part_of_type(types(i)) == 0) then
         parts%n_part = parts%n_part + 1
         part_of_type(types(i)) = parts%n_part
      end if
      parts%itemdir1(i) = part_of_type(types(i))
   end do
   parts%itemdir2 = parts%itemdir1

   allocate (n_item(parts%n_part))
   n_item = 0
   do i = 1, size(types)
      n_item(parts%itemdir1(i)) = n_item(parts%itemdir1(i)) + 1
   end do

   allocate (parts%parts(parts%n_part))
   do p = 1, parts%n_part
      parts%parts(p)%elnum = 0
      parts%parts(p)%n_item1 = n_item(p)
      parts%parts(p)%n_item2 = n_item(p)
      allocate (parts%parts(p)%items1(n_item(p)), parts%parts(p)%items2(n_item(p)))
   end do

   n_item = 0
   do i = 1, size(types)
      p = parts%itemdir1(i)
      n_item(p) = n_item(p) + 1
      parts%parts(p)%items1(n_item(p)) = i
      parts%parts(p)%items2(n_item(p)) = i
   end do
end subroutine

end module
