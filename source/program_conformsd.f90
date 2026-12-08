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

!> @defgroup conformsd ConfoRMSD
!> @brief Program to calculate RMSDs between conformers
!> @{
program conformsd
use, intrinsic :: iso_fortran_env, only: error_unit
use parameters
use str_utils
use chemdata
use molecule
use adjacency
use euclidean
use permutation
use assorting
use registry
use alignment_conformer
use file_utils
use file_reading
use file_writing
use program_utils
use flags
use error_codes
use pair_setup
implicit none

character(:), allocatable :: title1, title2
character(:), allocatable :: arg
character(:), allocatable :: in_format1, in_format2, out_format
character(MAX_LINE_LEN) :: posargs(2)
type(atom_t), dimension(:), allocatable :: atoms1, atoms2
type(bond_t), dimension(:), allocatable :: bonds1, bonds2
type(molpair_t) :: pair
type(register_t) :: register
real(RK) :: rmsd
real(RK) :: rotquat(4)
real(RK), dimension(:,:), allocatable :: full_coords2r
integer(IK), dimension(:), allocatable :: mapping1, full_mapping1
integer(IK) :: max_records, max_trials, min_freq, max_frags
integer(IK) :: in_unit
integer(IK) :: error_code
integer(IK) :: i

! Set default options

heavy_flag = .FALSE.
mirror_flag = .FALSE.
align_flag = .FALSE.
remap_flag = .FALSE.
massweight_flag = .FALSE.
rebond_flag = .FALSE.
usebondtype_flag = .FALSE.
useatomlabel_flag = .FALSE.
random_flag = .FALSE.
printstats_flag = .FALSE.
printassigntree_flag = .FALSE.
keepstereo_flag = .FALSE.
prune_flag = .FALSE.
printmapping_flag = .FALSE.
coords_flag = .FALSE.

max_records = MAX_RECORDS_DEFAULT
min_freq = MIN_FREQ_CONFO_DEFAULT
max_trials = MAX_TRIALS_DEFAULT
max_frags = MAX_FRAGS_DEFAULT
bond_tol = BOND_TOL_DEFAULT

! Print the usage when no arguments are given

if (command_argument_count() == 0) then
   call print_usage()
   stop
end if

! Read command line options

call init_args()

do while (get_arg(arg))
   select case (lowercase(arg))
   case ('-align')
      align_flag = .TRUE.
   case ('-remap')
      remap_flag = .TRUE.
   case ('-rebond')
      rebond_flag = .TRUE.
   case ('-bondtol')
      call read_optarg( arg, bond_tol)
   case ('-usebondtype')
      usebondtype_flag = .TRUE.
   case ('-useatomlabel')
      useatomlabel_flag = .TRUE.
   case ('-heavy')
      heavy_flag = .TRUE.
   case ('-massweight')
      massweight_flag = .TRUE.
   case ('-mirror')
      mirror_flag = .TRUE.
   case ('-keepstereo')
      keepstereo_flag = .TRUE.
   case ('-prune')
      prune_flag = .TRUE.
   case ('-minfreq')
      call read_optarg( arg, min_freq, 1)
   case ('-maxtrials')
      call read_optarg( arg, max_trials, 1)
   case ('-maxfrags')
      call read_optarg( arg, max_frags, 1)
   case ('-maxrecords')
      call read_optarg( arg, max_records, 1)
   case ('-coords')
      coords_flag = .TRUE.
      call read_optarg( arg, out_format)
      call check_out_format( arg, out_format)
   case ('-printmapping')
      printmapping_flag = .TRUE.
   case ('-printassigntree')
      printassigntree_flag = .TRUE.
   case ('-printstats')
      printstats_flag = .TRUE.
   case ('-random')
      random_flag = .TRUE.
   case default
      call read_posarg( arg, posargs)
   end select
end do

select case (ipos)
case (0)
   write (error_unit, '(A)') 'File paths are missing'
   stop
case (1)
   write (error_unit, '(A)') 'Too few file paths'
   stop
case (2)
   call open2read( trim(posargs(1)), in_format1, in_unit)
   call read_file( in_unit, in_format1, title1, atoms1, bonds1)
   close (in_unit)
   call open2read( trim(posargs(2)), in_format2, in_unit)
   call read_file( in_unit, in_format2, title2, atoms2, bonds2)
   close (in_unit)
case default
   write (error_unit, '(A)') 'Too many file paths'
   stop
end select

! Bonds perceived from geometry (-rebond) are untyped, so -usebondtype has
! no effect with them
if (rebond_flag) usebondtype_flag = .FALSE.

! The stereo search has no branch-and-bound version
if (keepstereo_flag .and. prune_flag) then
   write (error_unit, '(A)') 'Options -keepstereo and -prune are incompatible'
   stop
end if

! Pad the smaller molecule, select the included atoms, collect their atom
! types and build their bond graphs. With -rebond, bonds are perceived from
! geometry instead of the files, with tolerance bond_tol (-bondtol,
! BOND_TOL_DEFAULT by default). With -usebondtype, invalid bond types
! between included atoms are rejected and the edges used by the refinement
! carry the bond types; without it only connectivity counts. The number of
! fragments is counted on the bond graph of the included atoms, which is
! what the search uses. From here on the comparison works on the included
! atoms only, in the compact numbering of mapping1 (see
! pair_setup::molpair_t); complete_pair_mapping turns mapping1 into
! full_mapping1 over all (padded) atoms. With -keepstereo (and -remap) the
! pair also gets the stereo tags of both molecules.
call prepare_bonded_pair( atoms1, atoms2, bonds1, bonds2, max_frags, pair, error_code)
call stop_on_pair_error( pair, error_code)

if (remap_flag) then

   if (align_flag) then

      call allocate_register( register, max_records)
      if (keepstereo_flag) then
         call optimize_mapping_conformer( pair%adjcs1, pair%adjcs2, pair%atomtypes, &
               pair%wcoords1, pair%wcoords2, min_freq, max_trials, register, error_code, &
               pair%stereo)
      else
         call optimize_mapping_conformer( pair%adjcs1, pair%adjcs2, pair%atomtypes, &
               pair%wcoords1, pair%wcoords2, min_freq, max_trials, register, error_code)
      end if
      if (error_code /= 0) then
         write (error_unit, '(A)') 'These molecules are not conformers'
         stop
      end if

      if (printstats_flag) call print_records( register)

      do i = 1, register%n_record
         mapping1 = register%records(i)%mapping1
         call repair_pair_mapping( pair, mapping1)
         call superpose_pair( pair, mapping1, rotquat, full_coords2r, rmsd)

         ! Pair the excluded atoms in the aligned frame
         call complete_pair_mapping( pair, mapping1, full_coords2r, full_mapping1)

         call report_result()
      end do

   else

      if (keepstereo_flag) then
         call assign_mapping_conformer( pair%adjcs1, pair%adjcs2, pair%atomtypes, &
               pair%wcoords1, pair%wcoords2, mapping1, error_code, pair%stereo)
      else
         call assign_mapping_conformer( pair%adjcs1, pair%adjcs2, pair%atomtypes, &
               pair%wcoords1, pair%wcoords2, mapping1, error_code)
      end if
      if (error_code /= 0) then
         write (error_unit, '(A)') 'These molecules are not conformers'
         stop
      end if
      call repair_pair_mapping( pair, mapping1)

      call superpose_pair( pair, mapping1, rotquat, full_coords2r, rmsd)
      call complete_pair_mapping( pair, mapping1, full_coords2r, full_mapping1)

      call report_result()

   end if

else

   ! Abort if atoms do not match
   call check_atom_order( pair, error_code)
   call stop_on_pair_error( pair, error_code)

   ! Maintain input atom order, both among the included atoms and in the
   ! full (padded) permutation
   call init_array( mapping1, size(pair%atomset1), identity)
   call init_array( full_mapping1, size(pair%atoms1), identity)

   ! Abort if bonds do not match
   if (adjacencydiff( mapping1, pair%adjcs1, pair%adjcs2) > 0) then
      write (error_unit, '(A)') 'Bonds do not match'
      stop
   end if

   call superpose_pair( pair, mapping1, rotquat, full_coords2r, rmsd)

   call report_result()

end if

contains

subroutine print_usage()
   character(4) :: bond_tol_str

   write (bond_tol_str, '(F4.2)') BOND_TOL_DEFAULT
   write (error_unit, '(A)') 'Usage: conformsd file1 file2 [options]'
   write (error_unit, '(A)') ''
   write (error_unit, '(A)') 'Calculate the symmetry-corrected RMSD between two molecular conformers.'
   write (error_unit, '(A)') ''
   write (error_unit, '(A)') 'Files are read by extension (.xyz, .mol, .sdf or .mol2); a path that is'
   write (error_unit, '(A)') 'just a format name (e.g. sdf) reads standard input. XYZ files have no'
   write (error_unit, '(A)') 'bonds, so use -rebond with them.'
   write (error_unit, '(A)') ''
   write (error_unit, '(A)') 'Options:'
   call print_option('-align', 'Align atoms to minimise the RMSD')
   call print_option('-remap', 'Remap atoms to minimise the RMSD')
   call print_option('-rebond', 'Derive connectivity from interatomic distances')
   call print_option('-bondtol TOL', 'Bond-detection tolerance of -rebond in Angstrom (default: ' &
         // bond_tol_str // ')')
   call print_option('-usebondtype', 'Also match bond types (no effect with -rebond)')
   call print_option('-useatomlabel', 'Only match atoms with the same label (e.g. C1, C2)')
   call print_option('-heavy', 'Ignore hydrogen atoms')
   call print_option('-massweight', 'Use mass-weighted coordinates')
   call print_option('-mirror', 'Reflect molecule 2 (x -> -x) before comparison')
   call print_option('-keepstereo', 'Keep the handedness of sp3 centers (e.g. no swapped CH3/CH2 hydrogens)')
   call print_option('-prune', 'Branch-and-bound pruning of the assignment search (not with -keepstereo)')
   call print_option('-minfreq N', 'Convergence threshold of the stochastic search (default: ' &
         // str(MIN_FREQ_CONFO_DEFAULT) // ')')
   call print_option('-maxtrials N', 'Stop after at most N random orientations (default: ' &
         // str(MAX_TRIALS_DEFAULT) // ')')
   call print_option('-maxfrags N', 'Maximum number of molecular fragments per molecule (default: ' &
         // str(MAX_FRAGS_DEFAULT) // ')')
   call print_option('-maxrecords N', 'Record the N lowest RMSDs found (default: ' &
         // str(MAX_RECORDS_DEFAULT) // ')')
   call print_option('-coords FORMAT', 'Write the coordinates of molecule 2 to stdout in FORMAT (xyz, sdf or mol2)')
   call print_option('-printmapping', 'Print the 1-based atom permutation after each RMSD')
   call print_option('-printassigntree', 'Print the assignment tree and its combination counts (needs -remap)')
   call print_option('-printstats', 'Print optimisation statistics (needs -align -remap)')
   call print_option('-random', 'Seed the random-number generator from the system clock')
end subroutine

subroutine report_result()
! Report the current result: the RMSD (and the atom mapping with
! -printmapping) or, with -coords, the coordinates of molecule 2 with the
! RMSD in the title (see file_writing::write_result)
   call write_result( pair, full_coords2r, full_mapping1, out_format, &
         'rmsd=' // str( rmsd), str( rmsd))
end subroutine

end program
!> @}
