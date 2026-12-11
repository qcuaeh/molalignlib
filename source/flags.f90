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

module flags
use parameters
implicit none

! Global run options, set by the programs and C bindings
logical(LK) :: rebond_flag
logical(LK) :: usebondlabel_flag
logical(LK) :: random_flag
logical(LK) :: mirror_flag
logical(LK) :: useatomlabel_flag
logical(LK) :: heavy_flag
logical(LK) :: massweight_flag
logical(LK) :: align_flag
logical(LK) :: remap_flag
logical(LK) :: printstats_flag
logical(LK) :: printassigntree_flag
! Branch-and-bound pruning of the conformer assignment search (-prune; see
! assignment_pruned). Off by default.
logical(LK) :: prune_flag = .FALSE.
! Keep the configuration of stereo elements in the atom mappings
! (-keepstereo; see stereo_tags, refinement::nest_t and assignment_tree):
! tetrahedral and polyhedral centers, and with usebondlabel_flag double
! bonds (E/Z), cumulenes and hindered axes
logical(LK) :: keepstereo_flag = .FALSE.

end module
