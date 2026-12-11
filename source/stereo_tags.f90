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
! Local stereochemistry of atom mappings (keepstereo_flag): the
! configuration of tetrahedral centers, polyhedral centers and, with
! usebondlabel_flag (only bond types tell which bonds are double or
! hindered), two-ended units: double bonds, cumulenes and hindered axes.
!
! A mapping can match the bond graphs and still describe a path that a
! double-ended interpolation cannot follow at low energy, because it
! changes the configuration of a stereo element: it inverts an sp3 center
! (e.g. two hydrogens of a methyl group exchanged), turns a double bond by
! 180 degrees (e.g. the hydrogens of a =CH2 group exchanged), reverses a
! chiral axis, or exchanges ligands of a metal center that no rotation of
! the center exchanges (e.g. cis and trans positions). Bond graphs carry no
! stereo information, so the configuration of every element is read once
! from the coordinates and stored relative to the order of the adjacency
! lists; the searches then compare configurations with integer arithmetic
! only.
!
! Which atoms form two-ended units, and which neighbour lies along their
! axis, depends on the bond graph only (stereo_units); whether an atom is a
! tetrahedral or a polyhedral center, its tag and the vertices of its
! ligands depend on the coordinates (compute_stereo_tags). Units are thus
! mapped onto units by every automorphism of the graph, which
! stereo_repair relies on.
!
! Kinds (kind1/kind2):
!
! KIND_TETRA. Tag of center c with neighbours (a1..ak) in adjacency-list
! order, from the unit bond vectors u_i of c to a_i:
!   k = 4:  V = det[u2 - u1, u3 - u1, u4 - u1] / IDEAL_VOLUME4
!   k = 3:  V = det[u1, u2, u3] / IDEAL_VOLUME3   (the lone pair, or the one
!           neighbour excluded from the search, is a fixed
!           fourth substituent)
!   tag = sign(V), or 0 (no constraint) when |V| < PYRAMIDAL_TOL.
! V is the signed volume of the simplex of the substituent directions, which
! changes sign under every odd permutation of them in any geometry. The
! IDEAL volumes are those of a regular tetrahedron, so |V| is 1 for an
! ideal sp3 center and 0 for a planar one. A mapping keeps the handedness
! of center c with image c' when
!   tag1(c) == sgn(pi) * tag2(c')
! where pi sends the position of each neighbour of c in its adjacency list
! to the position of its image in the adjacency list of c'; sgn(pi) is the
! parity of the number of inversions of that sequence.
!
! KIND_SHAPE + s (TAG_POLYHEDRA). Centers of 5 or 6 ligands, or of 4 whose
! simplex is too flat for a tetrahedral tag, none of them excluded from the
! search, whose bond directions fit an ideal shape s: square planar SP-4,
! seesaw SS-4, trigonal
! bipyramid TBP-5, square pyramid SPY-5, octahedron OC-6 or trigonal prism
! TPR-6 (e.g. metal centers). The fit of an assignment of the ligands to
! the vertices is the least mean squared distance between the unit bond
! vectors and the vertices over proper rotations. The best assignment is
! stored as the vertex of each ligand (vertex1/vertex2, in adjacency-list
! order) with tag 1, if it fits within SHAPE_TOL and both every assignment
! of another configuration and every other shape fit worse by SHAPE_MARGIN
! (distorted, fluxional or intermediate geometries get no tag). The proper
! rotations of a shape permute its vertices: they form its rotation group
! G, computed once from the ideal vertices. A mapping keeps the
! configuration of center c with image c' when some g in G sends the
! vertex of every ligand of c to the vertex of its image at c' (for a
! tetrahedron G would hold the even permutations: the parity test).
!
! KIND_PLANAR and KIND_AXIAL: two-ended units. Between two ends A and B,
! each with one or two other neighbours (its sides), lies either
!  - a chain of n bonds of a type in PLANAR_BOND_LABELS (double bonds)
!    whose inner atoms have only those two bonds: a double bond (n = 1) or
!    a cumulene. With n odd the sides of A and B are coplanar (E/Z,
!    KIND_PLANAR); with n even they are perpendicular (a chiral axis, as in
!    allenes, KIND_AXIAL);
!  - or one bond of a type in AXIAL_BOND_LABELS: a single bond whose
!    rotation is hindered (atropisomeric biaryls, KIND_AXIAL). Its barrier
!    cannot be read from the graph, so the input must label it.
! partner(A) = B and partner(B) = A; axis(A) is the neighbour of A towards
! B (B itself, or the first atom of the chain); 0 for every other atom. An
! atom is the end of one unit at most. With a1 and b1 the first sides of A
! and B in adjacency-list order, and the dihedral a1-A-B-b1 about the axis
! A->B,
!   tag(A) = tag(B) = sign(cos(dihedral))  for KIND_PLANAR (+1 cis)
!                     sign(sin(dihedral))  for KIND_AXIAL
! or 0 when not clear (see AXIS_TOL). Every pair of sides is checked: the
! second side of an end must lie across the axis from the first, as at an
! sp2 atom, or the unit gets no tag (a strongly bent or twisted end, where
! the relation of the other sides would not follow from the first pair).
! A mapping keeps unit A-B with images A' and B' when B' is the partner of
! A', the axis neighbours map onto each other, and
!   tag1(A) == sA * sB * tag2(A')
! where sA is +1 if the image of a1 is the first side of A' and -1
! otherwise, and sB likewise. A unit is checked and counted once, at its
! lower end (stereo_anchor).
!
! All kinds are checked through image_relation, the configuration of the
! images of the substituents of an atom in molecule 2, in the order of the
! atom: sgn(pi) * tag2(c') for a tetrahedral center, sA * sB * tag2(A') for
! a unit, +1 or -1 for a polyhedral center (whose tag1 is 1) as some g in G
! does or does not relate the vertices, and 0 when not constrained; a
! mapping inverts the atom when that relation is nonzero and differs from
! tag1.
!
! Coordinates must be unweighted (mass weights scale atoms differently and
! can change the sign); with mirror_flag pass the reflected coordinates of
! molecule 2, which compares with the reflected structure. Rotations and
! translations do not change the configurations.
use parameters
use bond_types
use adjacency
use euclidean, only: least_sqdistsum
use file_utils, only: bondtype_code
use molecule, only: bond_t
implicit none
private
public stereo_t
public stereo_units
public compute_stereo_tags
public empty_stereo
public pull_back_stereo
public stereo_anchor
public stereo_members
public image_relation
public is_inverted
public count_inverted_stereo
public untyped_adjcs

! Configuration of the atoms of both molecules (see the module header),
! relative to the adjacency lists it was computed from: tag (+1, -1, or 0
! for no constraint), kind, partner and axis neighbour of the ends of
! two-ended units (0 elsewhere), and the vertex of each ligand of
! polyhedral centers (0 elsewhere)
type :: stereo_t
   integer(IK), dimension(:), allocatable :: tags1, tags2
   integer(IK), dimension(:), allocatable :: partner1, partner2
   integer(IK), dimension(:), allocatable :: axis1, axis2
   integer(IK), dimension(:), allocatable :: kind1, kind2
   integer(IK), dimension(:,:), allocatable :: vertex1, vertex2
end type

integer(IK), parameter :: KIND_NONE = 0
integer(IK), parameter :: KIND_TETRA = 1
integer(IK), parameter :: KIND_PLANAR = 2
integer(IK), parameter :: KIND_AXIAL = 3
! Polyhedral centers: KIND_SHAPE + the shape index
integer(IK), parameter :: KIND_SHAPE = 10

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

! Bond type labels of double bonds, which make E/Z units and cumulenes: 2
! (MOL/SDF and MOL2 files) and am (amide C-N bond, MOL2).
! Bond type labels of single bonds with hindered rotation (atropisomers),
! which make axial units: ax, a label of this library that the input must
! use for those bonds. Labels are compared literally; edit to taste.
character(2), dimension(*), parameter :: PLANAR_BOND_LABELS = [character(2) :: '2', 'am']
character(2), dimension(*), parameter :: AXIAL_BOND_LABELS = [character(2) :: 'ax']

! Smallest |cos| (KIND_PLANAR) or |sin| (KIND_AXIAL) of the dihedral of two
! sides of a unit: 0.5 accepts dihedrals within 60 degrees of the ideal
! ones (0 or 180, and 90 or 270)
real(RK), parameter :: AXIS_TOL = 0.5_RK

! Smallest sine of the angle between a side bond and the axis: a side
! closer to collinear (as the ends of an allene seen across one double
! bond) has no dihedral
real(RK), parameter :: COLLINEAR_TOL = 0.2_RK

! Polyhedral centers: whether they are tagged, the largest number of
! ligands, the shapes, and the tolerances of the fit (mean squared distance
! between unit vectors per ligand: 0.15 is about 22 degrees).
logical(LK), parameter :: TAG_POLYHEDRA = .TRUE.
integer(IK), parameter :: MAX_SHAPE_LIGANDS = 6
integer(IK), parameter :: SHAPE_SP4 = 1, SHAPE_SS4 = 2, SHAPE_TBP5 = 3, &
      SHAPE_SPY5 = 4, SHAPE_OC6 = 5, SHAPE_TPR6 = 6
integer(IK), parameter :: N_SHAPE = 6
real(RK), parameter :: SHAPE_TOL = 0.15_RK
real(RK), parameter :: SHAPE_MARGIN = 0.05_RK
! Tolerance of a proper rotation of a shape onto itself (rotation groups)
real(RK), parameter :: GROUP_TOL = 1E-6_RK

! Lists of permutations of 1..k, one per column
type :: perm_list_t
   integer(IK), dimension(:,:), allocatable :: perm
end type

! Ideal shapes, their rotation groups and all permutations of 1..k (set
! once, by init_shapes)
logical(LK) :: shapes_ready = .FALSE.
integer(IK) :: shape_size(N_SHAPE) = 0
real(RK) :: shape_vertices(3, MAX_SHAPE_LIGANDS, N_SHAPE) = 0
type(perm_list_t) :: shape_groups(N_SHAPE)
! One assignment of every configuration of each shape (right cosets of its
! rotation group): all assignments of a configuration fit equally well
type(perm_list_t) :: shape_configs(N_SHAPE)
type(perm_list_t) :: all_perms(MAX_SHAPE_LIGANDS)

contains

! ---------------------------------------------------------------------------
! Geometry
! ---------------------------------------------------------------------------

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

subroutine dihedral(coords, x, a, b, y, cosine, sine, defined)
! Cosine and sine of the dihedral x-a-b-y about the axis a->b (a and b need
! not be bonded); defined is false when x or y is close to collinear with
! the axis (COLLINEAR_TOL). The sine is the same for y-b-a-x.
   real(RK), dimension(:,:), intent(in) :: coords
   integer(IK), intent(in) :: x, a, b, y
   real(RK), intent(out) :: cosine, sine
   logical(LK), intent(out) :: defined
   real(RK) :: axis(3), p(3), q(3)

   cosine = 0
   sine = 0
   axis = unit_bond(coords, a, b)
   p = unit_bond(coords, a, x)
   q = unit_bond(coords, b, y)
   p = p - dot_product(p, axis)*axis
   q = q - dot_product(q, axis)*axis
   defined = norm2(p) >= COLLINEAR_TOL .and. norm2(q) >= COLLINEAR_TOL
   if (defined) then
      cosine = dot_product(p, q)/(norm2(p)*norm2(q))
      sine = dot_product(axis, cross(p, q))/(norm2(p)*norm2(q))
   end if
end subroutine

! ---------------------------------------------------------------------------
! Graph helpers
! ---------------------------------------------------------------------------

function has_label(bondtype, labels) result(found)
! Whether bondtype is the code of one of labels
   integer(IK), intent(in) :: bondtype
   character(*), dimension(:), intent(in) :: labels
   logical(LK) :: found
   integer(IK) :: i

   found = .FALSE.
   do i = 1, size(labels)
      if (bondtype == bondtype_code(labels(i))) then
         found = .TRUE.
         return
      end if
   end do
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

pure function first_other(adjc, excluded) result(atom)
! First neighbour in the adjacency list adjc other than excluded
   type(adjc_t), intent(in) :: adjc
   integer(IK), intent(in) :: excluded
   integer(IK) :: atom
   integer(IK) :: j

   atom = 0
   do j = 1, adjc%n_adj
      if (adjc%list(j) /= excluded) then
         atom = adjc%list(j)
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

function bonds_kept(atom, adjcs1, adjcs2, images) result(kept)
! Whether the image of atom is bonded exactly to the images of its
! neighbours, all of them known
   integer(IK), intent(in) :: atom
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   integer(IK), dimension(:), intent(in) :: images
   logical(LK) :: kept
   integer(IK) :: image, j

   kept = .FALSE.
   image = images(atom)
   if (image == 0) return
   if (adjcs1(atom)%n_adj /= adjcs2(image)%n_adj) return

   do j = 1, adjcs1(atom)%n_adj
      if (images(adjcs1(atom)%list(j)) == 0) return
      if (position_in(adjcs2(image), images(adjcs1(atom)%list(j))) == 0) return
   end do

   kept = .TRUE.
end function

! ---------------------------------------------------------------------------
! Polyhedral shapes
! ---------------------------------------------------------------------------

subroutine make_perms(k, perms)
! All permutations of 1..k, in lexicographic order, one per column
   integer(IK), intent(in) :: k
   integer(IK), dimension(:,:), allocatable, intent(out) :: perms
   integer(IK) :: p(k), n, i, j, l, tmp

   n = 1
   do i = 2, k
      n = n*i
   end do
   allocate (perms(k, n))
   do i = 1, k
      p(i) = i
   end do

   do l = 1, n
      perms(:, l) = p
      ! Next permutation
      i = k - 1
      do while (i >= 1)
         if (p(i) < p(i+1)) exit
         i = i - 1
      end do
      if (i < 1) exit
      j = k
      do while (p(j) <= p(i))
         j = j - 1
      end do
      tmp = p(i)
      p(i) = p(j)
      p(j) = tmp
      p(i+1:k) = p(k:i+1:-1)
   end do
end subroutine

subroutine set_vertex(s, v, x, y, z)
! Vertex v of shape s, normalized
   integer(IK), intent(in) :: s, v
   real(RK), intent(in) :: x, y, z

   shape_vertices(:, v, s) = [x, y, z]/norm2([x, y, z])
   shape_size(s) = max(shape_size(s), v)
end subroutine

subroutine init_shapes()
! Ideal vertices of the shapes (unit vectors from the center), all
! permutations of 1..MAX_SHAPE_LIGANDS ligands, and the rotation group of
! every shape: the permutations g of its vertices such that a proper
! rotation sends every vertex v to vertex g(v)
   real(RK) :: pi, h3, cz, sz, r, h
   integer(IK) :: s, k, l, c, g, n_group, q(MAX_SHAPE_LIGANDS)
   real(RK) :: gram(MAX_SHAPE_LIGANDS, MAX_SHAPE_LIGANDS)
   logical(LK), dimension(:), allocatable :: covered
   integer(IK), dimension(:,:), allocatable :: group

   if (shapes_ready) return

   pi = acos(-1.0_RK)
   h3 = sqrt(3.0_RK)/2

   call set_vertex(SHAPE_SP4, 1_IK, 1.0_RK, 0.0_RK, 0.0_RK)
   call set_vertex(SHAPE_SP4, 2_IK, 0.0_RK, 1.0_RK, 0.0_RK)
   call set_vertex(SHAPE_SP4, 3_IK, -1.0_RK, 0.0_RK, 0.0_RK)
   call set_vertex(SHAPE_SP4, 4_IK, 0.0_RK, -1.0_RK, 0.0_RK)

   ! Trigonal bipyramid with one equatorial vertex missing
   call set_vertex(SHAPE_SS4, 1_IK, 0.0_RK, 0.0_RK, 1.0_RK)
   call set_vertex(SHAPE_SS4, 2_IK, 0.0_RK, 0.0_RK, -1.0_RK)
   call set_vertex(SHAPE_SS4, 3_IK, 1.0_RK, 0.0_RK, 0.0_RK)
   call set_vertex(SHAPE_SS4, 4_IK, -0.5_RK, h3, 0.0_RK)

   call set_vertex(SHAPE_TBP5, 1_IK, 0.0_RK, 0.0_RK, 1.0_RK)
   call set_vertex(SHAPE_TBP5, 2_IK, 0.0_RK, 0.0_RK, -1.0_RK)
   call set_vertex(SHAPE_TBP5, 3_IK, 1.0_RK, 0.0_RK, 0.0_RK)
   call set_vertex(SHAPE_TBP5, 4_IK, -0.5_RK, h3, 0.0_RK)
   call set_vertex(SHAPE_TBP5, 5_IK, -0.5_RK, -h3, 0.0_RK)

   ! Square pyramid, basal ligands at 104 degrees from the apical one
   cz = cos(104*pi/180)
   sz = sin(104*pi/180)
   call set_vertex(SHAPE_SPY5, 1_IK, 0.0_RK, 0.0_RK, 1.0_RK)
   call set_vertex(SHAPE_SPY5, 2_IK, sz, 0.0_RK, cz)
   call set_vertex(SHAPE_SPY5, 3_IK, 0.0_RK, sz, cz)
   call set_vertex(SHAPE_SPY5, 4_IK, -sz, 0.0_RK, cz)
   call set_vertex(SHAPE_SPY5, 5_IK, 0.0_RK, -sz, cz)

   call set_vertex(SHAPE_OC6, 1_IK, 1.0_RK, 0.0_RK, 0.0_RK)
   call set_vertex(SHAPE_OC6, 2_IK, -1.0_RK, 0.0_RK, 0.0_RK)
   call set_vertex(SHAPE_OC6, 3_IK, 0.0_RK, 1.0_RK, 0.0_RK)
   call set_vertex(SHAPE_OC6, 4_IK, 0.0_RK, -1.0_RK, 0.0_RK)
   call set_vertex(SHAPE_OC6, 5_IK, 0.0_RK, 0.0_RK, 1.0_RK)
   call set_vertex(SHAPE_OC6, 6_IK, 0.0_RK, 0.0_RK, -1.0_RK)

   ! Eclipsed trigonal prism
   r = 0.8_RK
   h = 0.6_RK
   do l = 1, 3
      call set_vertex(SHAPE_TPR6, l, r*cos(2*pi*(l-1)/3), r*sin(2*pi*(l-1)/3), h)
      call set_vertex(SHAPE_TPR6, l + 3, r*cos(2*pi*(l-1)/3), r*sin(2*pi*(l-1)/3), -h)
   end do

   do k = 1, MAX_SHAPE_LIGANDS
      call make_perms(k, all_perms(k)%perm)
   end do

   do s = 1, N_SHAPE
      k = shape_size(s)
      gram = matmul(transpose(shape_vertices(:, 1:k, s)), shape_vertices(:, 1:k, s))
      ! Rotation group: permutations that keep every angle between vertices
      ! (cheap) and superpose the vertices by a proper rotation
      allocate (group(k, size(all_perms(k)%perm, 2)))
      n_group = 0
      do l = 1, size(all_perms(k)%perm, 2)
         q = all_perms(k)%perm(:, l)
         if (any(abs(gram(q(1:k), q(1:k)) - gram(1:k, 1:k)) > GROUP_TOL)) cycle
         if (least_sqdistsum(q(1:k), shape_vertices(:, 1:k, s), shape_vertices(:, 1:k, s)) < GROUP_TOL) then
            n_group = n_group + 1
            group(:, n_group) = q(1:k)
         end if
      end do
      shape_groups(s)%perm = group(:, 1:n_group)
      deallocate (group)

      ! One assignment per configuration: take the first assignment not yet
      ! covered, and cover its coset (all_perms is in lexicographic order, so
      ! perm_rank gives the column of a permutation)
      allocate (covered(size(all_perms(k)%perm, 2)))
      allocate (group(k, size(all_perms(k)%perm, 2)/n_group))
      covered = .FALSE.
      c = 0
      do l = 1, size(all_perms(k)%perm, 2)
         if (covered(l)) cycle
         c = c + 1
         group(:, c) = all_perms(k)%perm(:, l)
         do g = 1, n_group
            covered(perm_rank(all_perms(k)%perm(shape_groups(s)%perm(:, g), l))) = .TRUE.
         end do
      end do
      shape_configs(s)%perm = group
      deallocate (group, covered)
   end do

   shapes_ready = .TRUE.
end subroutine

pure function perm_rank(p) result(rank)
! Position of the permutation p of 1..k in lexicographic order (make_perms)
   integer(IK), dimension(:), intent(in) :: p
   integer(IK) :: rank
   integer(IK) :: i, j, k, smaller, fact

   k = size(p)
   rank = 1
   fact = 1
   do i = k - 1, 1, -1
      smaller = 0
      do j = i + 1, k
         if (p(j) < p(i)) smaller = smaller + 1
      end do
      rank = rank + smaller*fact
      fact = fact*(k - i + 1)
   end do
end function

subroutine fit_shape(u, s, best_fit, best_assignment, other_fit)
! Fit of the unit bond vectors u (one per ligand) to shape s: the best
! assignment (vertex v holds ligand best_assignment(v)), its fit (least
! mean squared distance over proper rotations), and the best fit of an
! assignment of another configuration
   real(RK), dimension(:,:), intent(in) :: u
   integer(IK), intent(in) :: s
   real(RK), intent(out) :: best_fit, other_fit
   integer(IK), dimension(:), intent(out) :: best_assignment
   real(RK), dimension(:), allocatable :: fits
   integer(IK) :: k, l, n, best_l

   k = shape_size(s)
   n = size(shape_configs(s)%perm, 2)
   allocate (fits(n))
   do l = 1, n
      fits(l) = least_sqdistsum(shape_configs(s)%perm(:, l), shape_vertices(:, 1:k, s), u)/k
   end do

   best_l = minloc(fits, 1)
   best_fit = fits(best_l)
   best_assignment(1:k) = shape_configs(s)%perm(:, best_l)
   fits(best_l) = huge(other_fit)
   other_fit = minval(fits)
end subroutine

subroutine center_tag(adjcs, coords, i, may_fit, tag, kind, vertex)
! Configuration of atom i as a center (see the module header), from the
! bond directions of its neighbours in adjcs: tetrahedral or, when may_fit
! (no neighbour excluded from the search), polyhedral
   type(adjc_t), dimension(:), intent(in) :: adjcs
   real(RK), dimension(:,:), intent(in) :: coords
   integer(IK), intent(in) :: i
   logical(LK), intent(in) :: may_fit
   integer(IK), intent(out) :: tag, kind
   integer(IK), dimension(:), intent(out) :: vertex
   real(RK) :: u(3, MAX_SHAPE_LIGANDS), shape_fits(N_SHAPE)
   real(RK) :: fit, other_fit, best_fit, best_other_fit, other_shapes_fit, volume
   integer(IK) :: trial_assignment(MAX_SHAPE_LIGANDS), best_assignment(MAX_SHAPE_LIGANDS)
   integer(IK) :: k, j, l, s, best_s, first_s, last_s

   tag = 0
   kind = KIND_NONE
   vertex = 0
   k = adjcs(i)%n_adj
   if (k < 4 .or. k > MAX_SHAPE_LIGANDS) return
   if (k > 4 .and. .not. (TAG_POLYHEDRA .and. may_fit)) return

   do j = 1, k
      u(:, j) = unit_bond(coords, i, adjcs(i)%list(j))
   end do

   if (k == 4) then
      ! Tetrahedral whenever the simplex has volume (any sp3 center,
      ! however strained, as without polyhedra); only flat centers are fitted
      call tetra_rule()
      if (tag /= 0 .or. .not. (TAG_POLYHEDRA .and. may_fit)) return
   end if

   call init_shapes()

   select case (k)
   case (4)
      first_s = SHAPE_SP4
      last_s = SHAPE_SS4
   case (5)
      first_s = SHAPE_TBP5
      last_s = SHAPE_SPY5
   case default
      first_s = SHAPE_OC6
      last_s = SHAPE_TPR6
   end select

   ! Best shape, the best fit of another configuration of it, and the best
   ! fit of the other shapes
   best_s = 0
   best_fit = huge(best_fit)
   best_other_fit = huge(best_fit)
   shape_fits = huge(best_fit)
   do s = first_s, last_s
      call fit_shape(u(:, 1:k), s, fit, trial_assignment, other_fit)
      shape_fits(s) = fit
      if (fit < best_fit) then
         best_s = s
         best_fit = fit
         best_other_fit = other_fit
         best_assignment = trial_assignment
      end if
   end do
   other_shapes_fit = huge(best_fit)
   do s = first_s, last_s
      if (s /= best_s) other_shapes_fit = min(other_shapes_fit, shape_fits(s))
   end do

   if (best_fit > SHAPE_TOL) return
   if (best_other_fit < best_fit + SHAPE_MARGIN) return
   if (other_shapes_fit < best_fit + SHAPE_MARGIN) return

   tag = 1
   kind = KIND_SHAPE + best_s
   do l = 1, k
      vertex(best_assignment(l)) = l
   end do

contains

   subroutine tetra_rule()
      volume = det3(u(:, 2) - u(:, 1), u(:, 3) - u(:, 1), u(:, 4) - u(:, 1))/IDEAL_VOLUME4
      if (volume >= PYRAMIDAL_TOL) then
         tag = 1
         kind = KIND_TETRA
      else if (volume <= -PYRAMIDAL_TOL) then
         tag = -1
         kind = KIND_TETRA
      end if
   end subroutine

end subroutine

function shape_kept(center, s, adjcs1, adjcs2, stereo, images) result(kept)
! Whether some proper rotation of shape s sends the vertex of every ligand
! of center to the vertex of its image at the image of center. The images
! of center and its neighbours must be known and bonded.
   integer(IK), intent(in) :: center, s
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), intent(in) :: images
   logical(LK) :: kept
   integer(IK) :: source(MAX_SHAPE_LIGANDS), target(MAX_SHAPE_LIGANDS)
   integer(IK) :: image, k, j, l

   image = images(center)
   k = adjcs1(center)%n_adj
   do j = 1, k
      source(j) = stereo%vertex1(j, center)
      target(j) = stereo%vertex2(position_in(adjcs2(image), images(adjcs1(center)%list(j))), image)
   end do

   do l = 1, size(shape_groups(s)%perm, 2)
      if (all(shape_groups(s)%perm(source(1:k), l) == target(1:k))) then
         kept = .TRUE.
         return
      end if
   end do
   kept = .FALSE.
end function

! ---------------------------------------------------------------------------
! Tagging
! ---------------------------------------------------------------------------

subroutine stereo_units(adjcs, partner, axis, kind, n_hidden)
! The two-ended units of a bond graph (see the module header), from its
! bonds only: partner, axis neighbour and kind (KIND_PLANAR or KIND_AXIAL)
! of their ends, 0 for every other atom. Both ends need one or two sides,
! counting with n_hidden the neighbours excluded from the search (so that a
! =CH2 end whose hydrogens are excluded is a unit too; compute_stereo_tags
! then drops units whose ends lack sides in the graph it tags); an atom
! that would end two units ends none. All 0 without bond types, when every
! bond is UNDEFINED_BOND_TYPE.
   type(adjc_t), dimension(:), intent(in) :: adjcs
   integer(IK), dimension(:), allocatable, intent(out) :: partner, axis, kind
   integer(IK), dimension(:), intent(in), optional :: n_hidden
   integer(IK), dimension(:), allocatable :: degree, n_unit
   logical(LK), dimension(:), allocatable :: inner, ax_end
   integer(IK) :: n, a, b, p, pass, axis_a, axis_b, unit_kind
   logical(LK) :: found

   n = size(adjcs)
   allocate (partner(n), axis(n), kind(n), degree(n), n_unit(n), inner(n), ax_end(n))
   partner = 0
   axis = 0
   kind = KIND_NONE
   n_unit = 0

   do a = 1, n
      degree(a) = adjcs(a)%n_adj
      if (present(n_hidden)) degree(a) = degree(a) + n_hidden(a)
      inner(a) = .FALSE.
      ax_end(a) = .FALSE.
      do p = 1, adjcs(a)%n_adj
         if (has_label(adjcs(a)%bondtype(p), AXIAL_BOND_LABELS)) ax_end(a) = .TRUE.
      end do
      if (degree(a) == 2 .and. adjcs(a)%n_adj == 2) then
         inner(a) = has_label(adjcs(a)%bondtype(1), PLANAR_BOND_LABELS) &
              .and. has_label(adjcs(a)%bondtype(2), PLANAR_BOND_LABELS)
      end if
   end do

   ! Count the units of every end, then keep those whose ends end one only
   do pass = 1, 2
      do a = 1, n
         if (inner(a)) cycle
         if (degree(a) < 2 .or. degree(a) > 3) cycle
         if (pass == 2 .and. n_unit(a) /= 1) cycle
         do p = 1, adjcs(a)%n_adj
            call follow_unit(a, p, b, axis_a, axis_b, unit_kind, found)
            if (.not. found) cycle
            if (b <= a) cycle
            if (degree(b) < 2 .or. degree(b) > 3) cycle
            if (pass == 1) then
               n_unit(a) = n_unit(a) + 1
               n_unit(b) = n_unit(b) + 1
            else if (n_unit(b) == 1) then
               partner(a) = b
               partner(b) = a
               axis(a) = axis_a
               axis(b) = axis_b
               kind(a) = unit_kind
               kind(b) = unit_kind
            end if
         end do
      end do
   end do

contains

   subroutine follow_unit(a, p, b, axis_a, axis_b, unit_kind, found)
   ! The unit, if any, that starts at end a through its p-th bond: along a
   ! chain of planar bonds through inner atoms, or across an axial bond
      integer(IK), intent(in) :: a, p
      integer(IK), intent(out) :: b, axis_a, axis_b, unit_kind
      logical(LK), intent(out) :: found
      integer(IK) :: prev, cur, next, n_bond

      found = .FALSE.
      b = 0
      axis_a = 0
      axis_b = 0
      unit_kind = KIND_NONE

      if (has_label(adjcs(a)%bondtype(p), PLANAR_BOND_LABELS)) then
         ! An end of a labelled axis (a Kekule ipso atom) ends that axis only
         if (ax_end(a)) return
         prev = a
         cur = adjcs(a)%list(p)
         n_bond = 1
         do while (inner(cur))
            if (adjcs(cur)%list(1) /= prev) then
               next = adjcs(cur)%list(1)
            else
               next = adjcs(cur)%list(2)
            end if
            if (next == a) return
            prev = cur
            cur = next
            n_bond = n_bond + 1
            if (n_bond > n) return
         end do
         if (ax_end(cur)) return
         b = cur
         axis_a = adjcs(a)%list(p)
         axis_b = prev
         if (mod(n_bond, 2_IK) == 1) then
            unit_kind = KIND_PLANAR
         else
            unit_kind = KIND_AXIAL
         end if
         found = .TRUE.
      else if (has_label(adjcs(a)%bondtype(p), AXIAL_BOND_LABELS)) then
         b = adjcs(a)%list(p)
         axis_a = b
         axis_b = a
         unit_kind = KIND_AXIAL
         found = .TRUE.
      end if
   end subroutine

end subroutine

function unit_tag(adjcs, coords, a, b, axis_a, axis_b, kind) result(tag)
! Tag of the unit a...b (see the module header), 0 when not clear: a side
! collinear with the axis, a dihedral far from the ideal ones, or a second
! side that is not across the axis from the first
   type(adjc_t), dimension(:), intent(in) :: adjcs
   real(RK), dimension(:,:), intent(in) :: coords
   integer(IK), intent(in) :: a, b, axis_a, axis_b, kind
   integer(IK) :: tag
   integer(IK) :: p, q, x, y, k_x, k_y, sgn
   real(RK) :: cosine, sine, value
   logical(LK) :: defined

   tag = 0
   ! Every pair of sides; the k-th side of an end alternates its side of
   ! the axis, so the sign expected from the first pair flips with k
   k_x = 0
   do p = 1, adjcs(a)%n_adj
      x = adjcs(a)%list(p)
      if (x == axis_a) cycle
      k_x = k_x + 1
      k_y = 0
      do q = 1, adjcs(b)%n_adj
         y = adjcs(b)%list(q)
         if (y == axis_b) cycle
         k_y = k_y + 1
         call dihedral(coords, x, a, b, y, cosine, sine, defined)
         if (kind == KIND_PLANAR) then
            value = cosine
         else
            value = sine
         end if
         if (.not. defined .or. abs(value) < AXIS_TOL) then
            tag = 0
            return
         end if
         sgn = merge(1_IK, -1_IK, value > 0)
         if (mod(k_x + k_y, 2_IK) /= 0) sgn = -sgn
         if (tag == 0) then
            tag = sgn
         else if (sgn /= tag) then
            tag = 0
            return
         end if
      end do
   end do
end function

subroutine compute_stereo_tags(adjcs, coords, stereo, which, ref_adjcs, n_hidden)
! Configuration of every atom of molecule which (1 or 2) of stereo,
! relative to the order of adjcs (see the module header). On entry the
! partner, axis and kind arrays of that molecule hold its candidate units
! (from stereo_units, possibly renumbered, or all 0); a unit whose ends do
! not both have one or two sides in adjcs is dropped.
! With ref_adjcs (the unedited bond graph, when adjcs is a graph edited to
! agree with the graph of the other molecule) atoms whose bonds were edited
! get no tag, and neither do units with such an end or axis neighbour:
! their substituents are not those of the structure, so their configuration
! means nothing.
! n_hidden is, for every atom of adjcs, its number of neighbours excluded
! from the search (hydrogens with heavy_flag, dummy atoms). An atom with
! three neighbours in adjcs and exactly one excluded (a CH or NH+ center
! seen without its hydrogen) is tagged as a three-substituent tetrahedral
! center, the excluded neighbour taking the place of the lone pair. Its
! image has the same single excluded neighbour, so the search can keep its
! handedness; centers with two or more excluded neighbours are left to the
! pairing of the excluded atoms, which can exchange them, and centers with
! any excluded neighbour are never polyhedral.
   type(adjc_t), dimension(:), intent(in) :: adjcs
   real(RK), dimension(:,:), intent(in) :: coords
   type(stereo_t), intent(inout) :: stereo
   integer(IK), intent(in) :: which
   type(adjc_t), dimension(:), intent(in), optional :: ref_adjcs
   integer(IK), dimension(:), intent(in), optional :: n_hidden
   integer(IK), dimension(:), allocatable :: tags, partner, axis, kind
   integer(IK), dimension(:,:), allocatable :: vertex
   logical(LK), dimension(:), allocatable :: unedited
   integer(IK) :: i, n, b
   real(RK) :: u(3, 3), volume
   logical(LK) :: hidden_fourth, may_fit

   n = size(adjcs)
   if (which == 1) then
      call move_alloc(stereo%partner1, partner)
      call move_alloc(stereo%axis1, axis)
      call move_alloc(stereo%kind1, kind)
   else
      call move_alloc(stereo%partner2, partner)
      call move_alloc(stereo%axis2, axis)
      call move_alloc(stereo%kind2, kind)
   end if
   allocate (tags(n), vertex(MAX_SHAPE_LIGANDS, n), unedited(n))
   tags = 0
   vertex = 0

   unedited = .TRUE.
   if (present(ref_adjcs)) then
      do i = 1, n
         unedited(i) = same_neighbours(adjcs(i), ref_adjcs(i))
      end do
   end if

   ! Units: both ends with one or two sides in adjcs
   do i = 1, n
      b = partner(i)
      if (b == 0) cycle
      if (adjcs(i)%n_adj < 2 .or. adjcs(i)%n_adj > 3 .or. adjcs(b)%n_adj < 2 .or. adjcs(b)%n_adj > 3) then
         partner(i) = 0
         partner(b) = 0
         axis(i) = 0
         axis(b) = 0
         kind(i) = KIND_NONE
         kind(b) = KIND_NONE
      end if
   end do

   do i = 1, n
      b = partner(i)
      if (b < i) cycle
      if (.not. (unedited(i) .and. unedited(b) .and. unedited(axis(i)) .and. unedited(axis(b)))) cycle
      tags(i) = unit_tag(adjcs, coords, i, b, axis(i), axis(b), kind(i))
      tags(b) = tags(i)
   end do

   ! Centers
   do i = 1, n
      if (partner(i) /= 0) cycle
      kind(i) = KIND_NONE
      if (.not. unedited(i)) cycle

      hidden_fourth = .FALSE.
      may_fit = .TRUE.
      if (present(n_hidden)) then
         hidden_fourth = adjcs(i)%n_adj == 3 .and. n_hidden(i) == 1
         may_fit = n_hidden(i) == 0
      end if

      if (adjcs(i)%n_adj == 3 .and. (MIN_CENTER_BONDS <= 3 .or. hidden_fourth)) then
         u(:, 1) = unit_bond(coords, i, adjcs(i)%list(1))
         u(:, 2) = unit_bond(coords, i, adjcs(i)%list(2))
         u(:, 3) = unit_bond(coords, i, adjcs(i)%list(3))
         volume = det3(u(:, 1), u(:, 2), u(:, 3))/IDEAL_VOLUME3
         if (volume >= PYRAMIDAL_TOL) then
            tags(i) = 1
            kind(i) = KIND_TETRA
         else if (volume <= -PYRAMIDAL_TOL) then
            tags(i) = -1
            kind(i) = KIND_TETRA
         end if
      else if (adjcs(i)%n_adj >= MIN_CENTER_BONDS) then
         call center_tag(adjcs, coords, i, may_fit, tags(i), kind(i), vertex(:, i))
      end if
   end do

   if (which == 1) then
      call move_alloc(tags, stereo%tags1)
      call move_alloc(partner, stereo%partner1)
      call move_alloc(axis, stereo%axis1)
      call move_alloc(kind, stereo%kind1)
      call move_alloc(vertex, stereo%vertex1)
   else
      call move_alloc(tags, stereo%tags2)
      call move_alloc(partner, stereo%partner2)
      call move_alloc(axis, stereo%axis2)
      call move_alloc(kind, stereo%kind2)
      call move_alloc(vertex, stereo%vertex2)
   end if
end subroutine

subroutine empty_stereo(n_atom, stereo)
! stereo of n_atom atoms in both molecules with no constraint
   integer(IK), intent(in) :: n_atom
   type(stereo_t), intent(out) :: stereo

   allocate (stereo%tags1(n_atom), stereo%tags2(n_atom), stereo%partner1(n_atom), &
         stereo%partner2(n_atom), stereo%axis1(n_atom), stereo%axis2(n_atom), &
         stereo%kind1(n_atom), stereo%kind2(n_atom), stereo%vertex1(MAX_SHAPE_LIGANDS, n_atom), &
         stereo%vertex2(MAX_SHAPE_LIGANDS, n_atom))
   stereo%tags1 = 0
   stereo%tags2 = 0
   stereo%partner1 = 0
   stereo%partner2 = 0
   stereo%axis1 = 0
   stereo%axis2 = 0
   stereo%kind1 = KIND_NONE
   stereo%kind2 = KIND_NONE
   stereo%vertex1 = 0
   stereo%vertex2 = 0
end subroutine

! ---------------------------------------------------------------------------
! Checks under a mapping
! ---------------------------------------------------------------------------

pure logical(LK) function stereo_anchor(atom, stereo)
! Whether atom of molecule 1 is checked and counted: a tagged center, or
! the lower end of a tagged unit
   integer(IK), intent(in) :: atom
   type(stereo_t), intent(in) :: stereo

   stereo_anchor = stereo%tags1(atom) /= 0 .and. &
         (stereo%partner1(atom) == 0 .or. atom < stereo%partner1(atom))
end function

pure function stereo_members(atom, adjcs, stereo) result(members)
! Atoms of molecule 1 whose images the check of atom needs: a center and
! its neighbours, or the ends A, B of a unit, their axis neighbours and
! their first sides a1, b1
   integer(IK), intent(in) :: atom
   type(adjc_t), dimension(:), intent(in) :: adjcs
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), allocatable :: members
   integer(IK) :: b

   b = stereo%partner1(atom)
   if (b == 0) then
      members = [atom, adjcs(atom)%list(:adjcs(atom)%n_adj)]
   else
      members = [atom, b, stereo%axis1(atom), stereo%axis1(b), &
            first_other(adjcs(atom), stereo%axis1(atom)), first_other(adjcs(b), stereo%axis1(b))]
   end if
end function

function image_relation(atom, adjcs1, adjcs2, stereo, images) result(relation)
! Configuration in molecule 2 of the images of the substituents of atom
! (see the module header): sgn(pi) * tag2(c') for a tetrahedral center,
! sA * sB * tag2(A') for a unit, +1 or -1 for a polyhedral center, or 0
! when it is not constrained (the image of a member unknown, the image not
! tagged or of another kind, or an image not bonded to the known images of
! the neighbours). images maps atoms of molecule 1 to atoms of molecule 2
! (0 when unknown).
   integer(IK), intent(in) :: atom
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), intent(in) :: images
   integer(IK) :: relation
   integer(IK) :: ia, b, ib, xa, xb, fa, fb, s

   relation = 0
   ia = images(atom)
   if (ia == 0) return
   if (stereo%tags2(ia) == 0) return
   if (stereo%kind2(ia) /= stereo%kind1(atom)) return
   if (.not. keeps_neighbours(atom, ia)) return

   b = stereo%partner1(atom)
   if (b == 0) then
      ! Center: every neighbour image needed
      if (any(images(adjcs1(atom)%list(:adjcs1(atom)%n_adj)) == 0)) return
      if (stereo%kind1(atom) == KIND_TETRA) then
         relation = (1 - 2*neighbour_parity(atom, adjcs1, adjcs2, images))*stereo%tags2(ia)
      else
         relation = merge(1_IK, -1_IK, shape_kept(atom, stereo%kind1(atom) - KIND_SHAPE, &
               adjcs1, adjcs2, stereo, images))
      end if
   else
      ! Unit: the image must be a unit of molecule 2 with the same axis
      ib = images(b)
      if (ib == 0 .or. stereo%partner2(ia) /= ib) return
      if (.not. keeps_neighbours(b, ib)) return
      xa = stereo%axis1(atom)
      xb = stereo%axis1(b)
      if (images(xa) == 0 .or. images(xb) == 0) return
      if (stereo%axis2(ia) /= images(xa) .or. stereo%axis2(ib) /= images(xb)) return
      fa = first_other(adjcs1(atom), xa)
      fb = first_other(adjcs1(b), xb)
      if (images(fa) == 0 .or. images(fb) == 0) return
      s = 1
      if (images(fa) /= first_other(adjcs2(ia), stereo%axis2(ia))) s = -s
      if (images(fb) /= first_other(adjcs2(ib), stereo%axis2(ib))) s = -s
      relation = s*stereo%tags2(ia)
   end if

contains

   logical(LK) function keeps_neighbours(x, image)
   ! Same number of neighbours, and every known image of a neighbour of x
   ! bonded to image
      integer(IK), intent(in) :: x, image
      integer(IK) :: j

      keeps_neighbours = .FALSE.
      if (adjcs1(x)%n_adj /= adjcs2(image)%n_adj) return
      do j = 1, adjcs1(x)%n_adj
         if (images(adjcs1(x)%list(j)) == 0) cycle
         if (position_in(adjcs2(image), images(adjcs1(x)%list(j))) == 0) return
      end do
      keeps_neighbours = .TRUE.
   end function

end function

function is_inverted(atom, adjcs1, adjcs2, stereo, images) result(inverted)
! Whether the mapping given by images changes the configuration of the
! center or unit of atom (see the module header); atoms with a zero tag,
! and elements whose images are not constrained, are never inverted
   integer(IK), intent(in) :: atom
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), intent(in) :: images
   logical(LK) :: inverted
   integer(IK) :: relation

   inverted = .FALSE.
   if (stereo%tags1(atom) == 0) return
   relation = image_relation(atom, adjcs1, adjcs2, stereo, images)
   inverted = relation /= 0 .and. relation /= stereo%tags1(atom)
end function

function count_inverted_stereo(adjcs1, adjcs2, stereo, mapping1) result(n_inverted)
! Number of centers and units that the complete mapping mapping1 inverts
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), intent(in) :: mapping1
   integer(IK) :: n_inverted
   integer(IK) :: i

   n_inverted = 0
   do i = 1, size(adjcs1)
      if (.not. stereo_anchor(i, stereo)) cycle
      if (is_inverted(i, adjcs1, adjcs2, stereo, mapping1)) n_inverted = n_inverted + 1
   end do
end function

subroutine pull_back_stereo(adjcs1, adjcs2, stereo, mapping1, pulled)
! Molecule 2 pulled back to the atoms of molecule 1 through the complete
! mapping mapping1 (M), as a second molecule with the bond graph adjcs1
! (stereo_repair): molecule 1 is kept, and the configuration of molecule 2
! at M(j) is expressed in the order of the adjacency list of atom j, so
! that, for every automorphism sigma of adjcs1, checking atom c under sigma
! against pulled is checking c under M o sigma against stereo:
!  - kind2(j) = kind2(M(j)); partner2(j) and axis2(j) are the atoms that M
!    sends to the partner and axis neighbour of M(j);
!  - tags2(j) = sgn(pi_M at j) * tags2(M(j)) for a tetrahedral center, sA
!    * sB * tags2(M(j)) for an end of a unit (the side signs under M, with
!    the pulled axes), and tags2(M(j)) for a polyhedral center, whose
!    vertex2(:, j) are the vertices at M(j) of the images of the
!    neighbours of j, in the order of j;
!  - tags2(j) = 0 where M does not keep the bonds of j (or of the other
!    end of its unit), which no automorphism changes.
! The signs of the substituent permutations of sigma and M multiply, and
! the vertices compose, so the relations agree for every kind.
   type(adjc_t), dimension(:), intent(in) :: adjcs1, adjcs2
   type(stereo_t), intent(in) :: stereo
   integer(IK), dimension(:), intent(in) :: mapping1
   type(stereo_t), intent(out) :: pulled
   integer(IK), dimension(:), allocatable :: inverse
   integer(IK) :: n, j, m, p, pb, s

   n = size(adjcs1)
   allocate (inverse(size(adjcs2)))
   inverse = 0
   inverse(mapping1) = [(j, j = 1, n)]

   pulled%tags1 = stereo%tags1
   pulled%partner1 = stereo%partner1
   pulled%axis1 = stereo%axis1
   pulled%kind1 = stereo%kind1
   pulled%vertex1 = stereo%vertex1
   allocate (pulled%tags2(n), pulled%partner2(n), pulled%axis2(n), pulled%kind2(n), &
         pulled%vertex2(MAX_SHAPE_LIGANDS, n))
   pulled%tags2 = 0
   pulled%vertex2 = 0

   do j = 1, n
      m = mapping1(j)
      pulled%kind2(j) = stereo%kind2(m)
      pulled%partner2(j) = 0
      pulled%axis2(j) = 0
      if (stereo%partner2(m) /= 0) pulled%partner2(j) = inverse(stereo%partner2(m))
      if (stereo%axis2(m) /= 0) pulled%axis2(j) = inverse(stereo%axis2(m))
   end do

   do j = 1, n
      m = mapping1(j)
      if (stereo%tags2(m) == 0) cycle
      if (.not. bonds_kept(j, adjcs1, adjcs2, mapping1)) cycle

      select case (stereo%kind2(m))
      case (KIND_TETRA)
         pulled%tags2(j) = (1 - 2*neighbour_parity(j, adjcs1, adjcs2, mapping1))*stereo%tags2(m)
      case (KIND_PLANAR, KIND_AXIAL)
         pb = pulled%partner2(j)
         if (.not. bonds_kept(pb, adjcs1, adjcs2, mapping1)) cycle
         s = 1
         if (mapping1(first_other(adjcs1(j), pulled%axis2(j))) /= first_other(adjcs2(m), stereo%axis2(m))) &
               s = -s
         if (mapping1(first_other(adjcs1(pb), pulled%axis2(pb))) &
               /= first_other(adjcs2(stereo%partner2(m)), stereo%axis2(stereo%partner2(m)))) s = -s
         pulled%tags2(j) = s*stereo%tags2(m)
      case default
         pulled%tags2(j) = stereo%tags2(m)
         do p = 1, adjcs1(j)%n_adj
            pulled%vertex2(p, j) = stereo%vertex2(position_in(adjcs2(m), mapping1(adjcs1(j)%list(p))), m)
         end do
      end select
   end do
end subroutine

subroutine untyped_adjcs(n_atom, bonds, adjcs)
! Adjacency lists of all n_atom atoms (full indices, padding included) with
! every bond of UNDEFINED_BOND_TYPE. Used to tag and repair the atoms
! excluded from the search (dummy atoms, and hydrogens with heavy_flag),
! which only needs connectivity; bond types to excluded atoms were never
! validated (the units of all atoms come from those of the included ones).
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
