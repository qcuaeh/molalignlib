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

!> @defgroup atormsd AtoRMSD
!> @brief Program to calculate RMSDs between atom clusters
!> @{
program atormsd
use parameters
use str_utils
use chemdata
use molecule
use euclidean
use permutation
use assorting
use pruning_atoms
use registry
use alignment_atoms
use file_utils
use file_reading
use file_writing
use arg_parsing
use flags
use error_codes
use pair_setup
implicit none

logical(LK) :: printmapping_flag
logical(LK) :: coords_flag
character(:), allocatable :: title1, title2
character(:), allocatable :: arg
character(:), allocatable :: in_format, out_format
character(LINE_LEN) :: posargs(2)
type(atom_t), dimension(:), allocatable :: atoms1, atoms2
type(bond_t), dimension(:), allocatable :: bonds1, bonds2
type(bool_matrix), dimension(:), allocatable :: prunes
type(molpair_t) :: pair
type(register_t) :: register
real(RK) :: rmsd
real(RK) :: rotquat(4)
real(RK), dimension(:,:), allocatable :: full_coords2r
integer(IK), dimension(:), allocatable :: mapping1, full_mapping1
integer(IK) :: max_records, max_trials, min_freq
integer(IK) :: in_unit
integer(IK) :: error_code
integer(IK) :: i

! Set default options

heavy_flag = .FALSE.
mirror_flag = .FALSE.
align_flag = .FALSE.
remap_flag = .FALSE.
massweight_flag = .FALSE.
useatomlabel_flag = .FALSE.
random_flag = .FALSE.
printstats_flag = .FALSE.
printmapping_flag = .FALSE.
coords_flag = .FALSE.

max_records = 1
min_freq = ATO_FREQ_DEFAULT
max_trials = MAX_TRIALS_DEFAULT
prune_procedure => prune_none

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
   case ('-prune')
      prune_procedure => prune_rd
      call read_optarg(arg, prune_tol)
   case ('-useatomlabel')
      useatomlabel_flag = .TRUE.
   case ('-heavy')
      heavy_flag = .TRUE.
   case ('-massweight')
      massweight_flag = .TRUE.
   case ('-mirror')
      mirror_flag = .TRUE.
   case ('-minfreq')
      call read_optarg(arg, min_freq, 1)
   case ('-maxtrials')
      call read_optarg( arg, max_trials, 1)
   case ('-maxrecords')
      call read_optarg( arg, max_records, 1)
   case ('-coords')
      coords_flag = .TRUE.
      call read_optarg( arg, out_format)
      call check_out_format( arg, out_format)
   case ('-printmapping')
      printmapping_flag = .TRUE.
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
   write (stderr, '(A)') 'File paths are missing'
   stop
case (1)
   write (stderr, '(A)') 'Too few file paths'
   stop
case (2)
   call open2read( trim(posargs(1)), in_format, in_unit)
   call read_file( in_unit, in_format, title1, atoms1, bonds1)
   close (in_unit)
   call open2read( trim(posargs(2)), in_format, in_unit)
   call read_file( in_unit, in_format, title2, atoms2, bonds2)
   close (in_unit)
case default
   write (stderr, '(A)') 'Too many file paths'
   stop
end select

! Pad the smaller cluster, select the included atoms and collect their atom
! types. From here on the comparison works on the included atoms only, in
! the compact numbering of mapping1 (see pair_setup::molpair_t);
! complete_pair_mapping turns mapping1 into full_mapping1 over all (padded)
! atoms.
call prepare_atom_pair( atoms1, atoms2, bonds1, bonds2, pair, error_code)
call stop_on_pair_error( pair, error_code)

if (remap_flag) then

   call prune_procedure( pair%atomtypes, pair%coords1, pair%coords2, prunes)

   if (align_flag) then

      call allocate_register( register, max_records)
      call optimize_mapping_atoms( pair%atomtypes, prunes, &
            pair%wcoords1, pair%wcoords2, min_freq, max_trials, register, error_code)
      if (error_code /= 0) then
         write (stderr, '(A)') 'Error: Assignment failed'
         stop
      end if

      if (printstats_flag) call print_records( register)

      do i = 1, register%n_records
         mapping1 = register%records(i)%mapping1
         call superpose_pair( pair, mapping1, rotquat, full_coords2r, rmsd)

         ! Pair the excluded atoms in the aligned frame (bonds, if the input
         ! format had any, are used as in conformsd)
         call complete_pair_mapping( pair, mapping1, full_coords2r, full_mapping1)

         call report_result()
      end do

   else

      allocate (mapping1(size(pair%atomset1)))
      call assign_atoms_pruned( pair%atomtypes, pair%wcoords1, pair%wcoords2, prunes, &
            mapping1, error_code)
      if (error_code /= 0) then
         write (stderr, '(A)') 'Error: Assignment failed'
         stop
      end if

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

   call superpose_pair( pair, mapping1, rotquat, full_coords2r, rmsd)

   call report_result()

end if

contains

subroutine print_usage()
   write (stderr, '(A)') 'Usage: atormsd file1 file2 [options]'
   write (stderr, '(A)') ''
   write (stderr, '(A)') 'Calculate the RMSD between two atom clusters.'
   write (stderr, '(A)') ''
   write (stderr, '(A)') 'Files are read by extension (.xyz, .mol, .sdf or .mol2); a path that is'
   write (stderr, '(A)') 'just a format name (e.g. xyz) reads standard input.'
   write (stderr, '(A)') ''
   write (stderr, '(A)') 'Options:'
   call print_option('-align', 'Align atoms to minimise the RMSD')
   call print_option('-remap', 'Remap atoms to minimise the RMSD')
   call print_option('-prune TOL', 'Prune atom pairs with tolerance TOL (Angstrom)')
   call print_option('-useatomlabel', 'Only match atoms with the same label (e.g. C1, C2)')
   call print_option('-heavy', 'Ignore hydrogen atoms')
   call print_option('-massweight', 'Use mass-weighted coordinates')
   call print_option('-mirror', 'Reflect cluster 2 (x -> -x) before comparison')
   call print_option('-minfreq N', 'Stop once the best solution is found N times (default: ' &
         // str(ATO_FREQ_DEFAULT) // ')')
   call print_option('-maxtrials N', 'Stop after at most N random orientations (default: ' &
         // str(MAX_TRIALS_DEFAULT) // ')')
   call print_option('-maxrecords N', 'Record the N lowest RMSDs found (default: 1)')
   call print_option('-coords FORMAT', 'Write the coordinates of cluster 2 to stdout in FORMAT (xyz, sdf or mol2)')
   call print_option('-printmapping', 'Print the 1-based atom permutation after each RMSD')
   call print_option('-printstats', 'Print optimisation statistics (needs -align -remap)')
   call print_option('-random', 'Seed the random-number generator from the system clock')
end subroutine

subroutine report_result()
! Report the current result. Without -coords, print the RMSD (and the atom mapping with -printmapping).
! With -coords, the coordinates of molecule 2 (as aligned, if at all, and
! reordered) are written in the -coords format with the RMSD in the title
! to standard output instead of the RMSD line.

   if (coords_flag) call set_coords( pair%atoms2, full_coords2r)

   if (coords_flag) then
      call write_file( int(stdout, IK), out_format, 'rmsd=' // str( rmsd), &
            pair%atoms2, pair%bonds2, full_mapping1)
   else
      write (stdout,'(A)',advance='no') str( rmsd)
      if (printmapping_flag) then
         write (stdout,'(1X)',advance='no')
         call print_permutation( full_mapping1)
      end if
      write (stdout,*)
   end if
end subroutine

subroutine print_option(head, desc)
! One line of the option list: the option and its argument, then the
! description.
   character(*), intent(in) :: head, desc
   character(18) :: column

   column = head
   write (stderr, '(2X,A,1X,A)') column, desc
end subroutine

end program
!> @}
