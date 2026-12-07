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

module parameters
use, intrinsic :: iso_fortran_env, only: stdin => input_unit
use, intrinsic :: iso_fortran_env, only: stdout => output_unit
use, intrinsic :: iso_fortran_env, only: stderr => error_unit
use kinds

implicit none

! Enable internal consistency checks
logical(LK), parameter :: DEBUG_TESTS = .FALSE.

! Search strategy for conformer alignment. By default it is chosen from the
! ratio of total to partial assignment combinations of the assignment tree:
! stochastic fixed-orientation search when the ratio is high, exhaustive
! orientation-independent search when it is low. Setting one of these
! forces that strategy; if both are set, the exhaustive search wins.
logical(LK), parameter :: FORCE_EXHAUSTIVE = .FALSE.
logical(LK), parameter :: FORCE_STOCHASTIC = .FALSE.

! Starting classes of the HNA refinement of the conformer searches: the
! atom types split by the smallest ring through each atom and the number of
! atoms at each bond distance up to TOPOLOGY_DEPTH (see topology_classes).
! This separates atoms that colour refinement cannot, so the assignment
! tree is smaller and needs fewer rebuilds (see refinement). Rings of up to
! 2*TOPOLOGY_DEPTH + 1 atoms are detected.
logical(LK), parameter :: USE_TOPOLOGY_CLASSES = .TRUE.
integer(IK), parameter :: TOPOLOGY_DEPTH = 4

! Convergence tolerance of the Jacobi eigensolver (use 1E-6 in single
! precision)
real(RK), parameter :: CONV_TOL = 1E-10

! Slack added to the distance budget of the pruned assignment search
real(RK), parameter :: SQDIST_TOL = 1E-6

! Character string lengths
integer(IK), parameter :: WORD_LEN = 64
integer(IK), parameter :: LINE_LEN = 1024

! Maximum coordination number
integer(IK), parameter :: MAX_COORDNUM = 10

! Default bond perception tolerance (Angstrom): with -rebond two atoms are
! bonded when closer than the sum of their covalent radii plus this value
! (see molecule::bonds_from_atoms; changed with -bondtol)
real(RK), parameter :: BOND_TOL_DEFAULT = 0.4_RK

! Default maximum number of recorded solutions
integer(IK), parameter :: MAX_RECORDS_DEFAULT = 1
! Default maximum number of random trials
integer(IK), parameter :: MAX_TRIALS_DEFAULT = 10000

! Default maximum number of molecular fragments (connected components of
! the bond graph of the included atoms) allowed by conformsd
integer(IK), parameter :: MAX_FRAGS_DEFAULT = 1

! Default mapping frequencies
integer(IK), parameter :: ATO_FREQ_DEFAULT = 10
integer(IK), parameter :: CONFO_FREQ_DEFAULT = 100

! Displayed decimal places
integer(IK), parameter :: DECIMAL_PLACES = 6

end module
