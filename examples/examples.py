#!/usr/bin/env python3
## Built from examples.ipynb by nbtopy ##

# %% [markdown]
# # MolAlignLib examples
#
# These examples use the Python bindings of MolAlignLib and two sets of data files in this folder:
#
# * `clusters/`: atom clusters of Ar₂₄Cl₂ (no bonds), one per file in `Ar24Cl2_1.xyz` … `Ar24Cl2_3.xyz`, and all together in the multi-frame file `Ar24Cl2_all.xyz`.
# * `conformers/`: conformers of C₈₄H₁₁₄Cl₂N₈O₁₇SSi₂ (with bonds), one per file in `CID168301727_1.sdf` … `CID168301727_3.sdf`, and all together in the multi-frame file `CID168301727_all.sdf`.
#
# Comparisons of two structures read them from the single-structure files with `Molecule.from_file`; the RMSD matrices read every frame of the `_all` file with `read_frames`.
#
# There are two ways to compare two structures, one per algorithm:
#
# * `mol0.atormsd(mol1, ...)` compares them as **unstructured atom clusters**: bonds are ignored.
# * `mol0.conformsd(mol1, ...)` compares them as **conformers**: atom assignments always respect the bond graph.
#
# In both, `mol0` is the reference: it stays fixed, and `mol1` is aligned and reordered onto it.

# %%
import numpy as np

from molalignlib import (
    Molecule, read_frames, bond_type_code, bond_type_label, BOND_TOL_DEFAULT,
)

# %% [markdown]
# ## 1. Symmetry-corrected RMSD of two conformers
#
# The most common use: read two conformers of a molecule and compare them with `conformsd`. `Molecule.from_file` reads one structure from a file (the first frame, or the frame given by `frame_idx`), and names the molecule after the file. `align=True` superposes them, and `remap=True` finds the atom order that gives the lowest RMSD within the symmetry of the bond graph.

# %%
# Example 1 - RMSD between two conformers

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')
print(mol0)
print(mol1)

result = mol0.conformsd(mol1, align=True, remap=True)
print(f'RMSD = {result.rmsd:.4f} Å')

# %% [markdown]
# ## 2. RMSD of two atom clusters
#
# For metal clusters, nanoparticles and other systems where bonds are absent or irrelevant, `atormsd` matches atoms by element and position only.

# %%
# Example 2 - RMSD between two atom clusters

mol0 = Molecule.from_file('clusters/Ar24Cl2_1.xyz')
mol1 = Molecule.from_file('clusters/Ar24Cl2_2.xyz')

result = mol0.atormsd(mol1, align=True, remap=True)
print(f'RMSD = {result.rmsd:.4f} Å')

# %% [markdown]
# ## 3. What `align` and `remap` do
#
# * Neither: the RMSD of the coordinates as they are, in the input atom order. Without `remap`, both molecules must list the same atoms in the same order (and, for conformers, the same bonds); otherwise a `ValueError` is raised.
# * `align=True`: `mol1` is rotated and translated onto `mol0`, keeping the atom order.
# * `remap=True`: the atom order is optimised (within the symmetry of the bond graph), keeping the coordinates.
# * Both: the symmetry-corrected RMSD, usually what you want.

# %%
# Example 3 - RMSD with and without alignment and remapping

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')

for align in (False, True):
    for remap in (False, True):
        try:
            result = mol0.conformsd(mol1, align=align, remap=remap)
            print(f'align={align!s:5}  remap={remap!s:5}  RMSD = {result.rmsd:.4f}')
        except ValueError as error:   # without remap, the atom orders must agree
            print(f'align={align!s:5}  remap={remap!s:5}  ValueError: {error}')

# %% [markdown]
# ## 4. The best solution in detail, and the aligned structure
#
# An `RMSDResult` holds the RMSD, the atom permutation (`mapping`, 0-based: entry `j` is the atom of `mol1` placed on line `j` of `mol0`) and the 4×4 matrix that moves `mol1` onto `mol0`. `apply_to` applies both and returns a new `Molecule` whose bonds are renumbered, so it can be written with connectivity.

# %%
# Example 4 - Inspect the best solution and save the aligned structure

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')
result = mol0.conformsd(mol1, align=True, remap=True)

print(result)
print('Mapping:', result.mapping)
print('Transform:')
print(np.round(result.transform, 4))

# Line j of `aligned` is atom result.mapping[j] of mol1, moved into the frame of mol0
aligned = result.apply_to(mol1)
aligned.write('CID168301727_2_aligned.sdf', comment=f'rmsd={result.rmsd:.6f}')

# The RMSD can be recomputed from the aligned coordinates
rmsd = np.sqrt(np.mean(np.sum((aligned.coords - mol0.coords)**2, axis=1)))
print(f'Recomputed RMSD = {rmsd:.6f}')

# %% [markdown]
# ## 5. RMSD matrix over all conformer pairs
#
# `read_frames` without `frames` returns every frame of a multi-frame file as a list, named `<file stem>_<frame index>` (0-based). With `frames=(i, j, ...)` it returns only those frames, as a tuple: `read_frames('conformers/CID168301727_all.sdf', frames=(0, 1))` gives the same two conformers as the `_1` and `_2` files.

# %%
# Example 5 - RMSD matrix over all conformer pairs

conformers = read_frames('conformers/CID168301727_all.sdf')   # read all frames

for mol0 in conformers:
    for mol1 in conformers:
        result = mol0.conformsd(mol1, remap=True, align=True)
        print(f'{result.rmsd:.4f}', end=2*' ')
    print()

# %% [markdown]
# ## 6. RMSD matrix with NumPy, and removing duplicate conformers
#
# With `align=True, remap=True` the RMSD is symmetric, so only half of the pairs need to be computed. A common use of the matrix is to keep one representative of each group of conformers closer than a threshold.

# %%
# Example 6 - Symmetric RMSD matrix and duplicate removal

conformers = read_frames('conformers/CID168301727_all.sdf')
n = len(conformers)

matrix = np.zeros((n, n))
for i in range(n):
    for j in range(i + 1, n):
        rmsd = conformers[i].conformsd(conformers[j], align=True, remap=True).rmsd
        matrix[i, j] = matrix[j, i] = rmsd

np.set_printoptions(precision=3, suppress=True)
print(matrix)

threshold = 0.5   # Å
unique = []
for i in range(n):
    if all(matrix[i, k] > threshold for k in unique):
        unique.append(i)
print(f'Kept {len(unique)} of {n} conformers, all more than {threshold} Å apart:',
      [conformers[k].name for k in unique])

# %% [markdown]
# ## 7. Heavy atoms only, and mass weighting
#
# `heavy_only=True` leaves hydrogens out of the RMSD (they are still paired afterwards, so the mapping covers every atom). `mass_weight=True` weights each atom by its atomic mass.

# %%
# Example 7 - Hydrogens and mass weighting

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')

for heavy_only in (False, True):
    for mass_weight in (False, True):
        result = mol0.conformsd(mol1, align=True, remap=True,
                                 heavy_only=heavy_only, mass_weight=mass_weight)
        print(f'heavy_only={heavy_only!s:5}  mass_weight={mass_weight!s:5}  RMSD = {result.rmsd:.4f}')

# %% [markdown]
# ## 8. Several ranked solutions for atom clusters
#
# With `align=True, remap=True`, `max_record=N` returns a list of up to *N* distinct solutions, best first. Pruning (`prune=True`) skips pairings between atoms with incompatible environments; it needs a tolerance `prune_tol` (Å).

# %%
# Example 8 - Retrieve multiple mappings, comparing as unstructured clusters

mol0 = Molecule.from_file('clusters/Ar24Cl2_1.xyz')
mol1 = Molecule.from_file('clusters/Ar24Cl2_2.xyz')

# Ask for the top 5 lowest RMSD mappings
results = mol0.atormsd(mol1, remap=True, align=True, prune=True, prune_tol=0.1, max_record=5)

for i, result in enumerate(results, start=1):
    print(f'Mapping {i} RMSD = {result.rmsd:.4f}')

# The list is sorted best-first
best = results[0]

# %% [markdown]
# ## 9. Molecules built in memory
#
# `Molecule.from_symbols` (or `Molecule.from_numbers`) builds a molecule from element symbols and coordinates in Å. Without `bond_data` it has no bonds, so `conformsd` needs `rebond=True` to perceive them from the geometry: two atoms are bonded when closer than the sum of their covalent radii plus `bond_tol` (default `BOND_TOL_DEFAULT`).
#
# Below, a copy of ethanol with its atoms shuffled, rotated and translated is compared with the original: the RMSD is zero and `mapping` undoes the shuffle.

# %%
# Example 9 - Recover a known permutation

symbols = ['C', 'C', 'O', 'H', 'H', 'H', 'H', 'H', 'H']
coords = np.array([
    [ 1.1879, -0.3829,  0.0000],   # C (methyl)
    [ 0.0000,  0.5526,  0.0000],   # C (methylene)
    [-1.1867, -0.2472,  0.0000],   # O
    [-1.9237,  0.3850,  0.0000],   # H (hydroxyl)
    [ 2.0985,  0.2306,  0.0000],   # H (methyl)
    [ 1.1184, -1.0093,  0.8869],   # H (methyl)
    [ 1.1184, -1.0093, -0.8869],   # H (methyl)
    [ 0.0227,  1.1812,  0.8852],   # H (methylene)
    [ 0.0227,  1.1812, -0.8852],   # H (methylene)
])
ethanol = Molecule.from_symbols(symbols, coords, name='ethanol')
print(ethanol, '- has bonds:', ethanol.has_bonds)

# Atom i of the copy is atom perm[i] of ethanol
rng = np.random.default_rng(seed=1)
perm = rng.permutation(len(ethanol))
q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
rotation = q * np.sign(np.linalg.det(q))     # a proper rotation (determinant +1)
shuffled = Molecule.from_symbols([symbols[i] for i in perm],
                                 coords[perm] @ rotation.T + [1.0, -2.0, 0.5],
                                 name='ethanol_shuffled')

print('Default bond tolerance:', BOND_TOL_DEFAULT, 'Å')
result = ethanol.conformsd(shuffled, align=True, remap=True, rebond=True)
print(f'RMSD = {result.rmsd:.2e}')
print('Permutation recovered:', np.array_equal(perm[result.mapping], np.arange(len(ethanol))))

# As clusters (no bonds needed) the answer is the same
result = ethanol.atormsd(shuffled, align=True, remap=True)
print(f'atormsd RMSD = {result.rmsd:.2e}')

# %% [markdown]
# Errors reported by the library raise `ValueError`. Without bonds every atom is a fragment of its own, which `conformsd` rejects (see example 14):

# %%
# Example 9b - conformsd needs bonds

try:
    ethanol.conformsd(shuffled, align=True, remap=True)
except ValueError as error:
    print('ValueError:', error)

# %% [markdown]
# ## 10. Mirror images
#
# Rotations cannot superpose the two enantiomers of a chiral molecule. `mirror=True` reflects `mol1` (x → −x) before comparing, so the comparison is made with its mirror image. Here the mirror image of `mol1` is built by hand; reflecting it back with `mirror=True` gives the original RMSD, and the transform then includes the reflection (determinant −1).

# %%
# Example 10 - Compare with the mirror image

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')

mirror_image = Molecule(atom_data=mol1.atom_data, coords=mol1.coords * [-1, 1, 1],
                        bond_data=mol1.bond_data, symbols=mol1.symbols,
                        name=mol1.name + '_mirror')

plain = mol0.conformsd(mol1, align=True, remap=True)
reflected = mol0.conformsd(mirror_image, align=True, remap=True)
reflected_back = mol0.conformsd(mirror_image, align=True, remap=True, mirror=True)

print(f'mol1                              RMSD = {plain.rmsd:.4f}')
print(f'mirror image (equal if achiral)   RMSD = {reflected.rmsd:.4f}')
print(f'mirror image with mirror=True     RMSD = {reflected_back.rmsd:.4f}')
print('det of the 3x3 block:', round(np.linalg.det(reflected_back.transform[:3, :3]), 6))

# %% [markdown]
# ## 11. Different numbers of hydrogens
#
# Molecules with different atoms are not isomers and cannot be compared. With `heavy_only=True` only the heavy atoms need to match: the smaller molecule is padded with padding atoms, so the mapping has `max(len(mol0), len(mol1))` entries, and `apply_to` puts a padding atom `X` on the line of each hydrogen without a partner. Dummy atoms (`X`, `Du`) are handled the same way, without `heavy_only`: they are never compared, but are paired afterwards and follow the alignment, and their numbers may differ. Padding atoms are dummy atoms too.

# %%
# Example 11 - Ethoxide (ethanol without its hydroxyl hydrogen, atom 3)

ethoxide = Molecule.from_symbols(symbols[:3] + symbols[4:], np.delete(coords, 3, axis=0),
                                 name='ethoxide')

try:
    ethanol.conformsd(ethoxide, align=True, remap=True, rebond=True)
except ValueError as error:
    print('ValueError:', error)

result = ethanol.conformsd(ethoxide, align=True, remap=True, rebond=True, heavy_only=True)
print(f'Heavy-atom RMSD = {result.rmsd:.2e}')
print('Mapping:', result.mapping, f'(index {len(ethoxide)} is a padding atom)')

matched = result.apply_to(ethoxide)
print('Symbols of ethanol:        ', ethanol.symbols)
print('Symbols of matched ethoxide:', matched.symbols)

# %% [markdown]
# ## 12. Bond types
#
# Bond types are short labels (`'1'`, `'ar'`, `'3/2'`, ...) stored as integer codes in the third column of `bond_data`. They are compared literally, and only with `use_bond_label=True`; otherwise only connectivity matters. The one exception is `keep_stereo=True` with `use_bond_label=True`, which reads `'2'` and `'am'` as double bonds and `'ax'` as a single bond with hindered rotation, to keep their configuration (example 17b). Bonds read from files are labelled from their bond orders (`'1'`–`'5'`, `'ar'`, `'am'`, `'dv'`).

# %%
# Example 12 - Bond type labels and codes

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')

for label in ('1', '2', 'ar', '3/2', ''):
    code = bond_type_code(label)
    print(f'{label!r:6} -> {code:5} -> {bond_type_label(code)!r}')

print('Bond types in', mol0.name, ':', sorted({bond_type_label(t) for t in mol0.bond_data[:, 2]}))
result = mol0.conformsd(mol1, align=True, remap=True, use_bond_label=True)
print(f'RMSD with bond types = {result.rmsd:.4f}')

# %%
# Example 12b - Formaldehyde with explicit bonds (1-based atom indices)

single, double = bond_type_code('1'), bond_type_code('2')
hcho_symbols = ['C', 'O', 'H', 'H']
hcho_coords = np.array([[0.000, 0.000, 0.0], [0.000, 1.208, 0.0],
                        [0.935, -0.541, 0.0], [-0.935, -0.541, 0.0]])
hcho = Molecule.from_symbols(hcho_symbols, hcho_coords,
                             bond_data=[[1, 2, double], [1, 3, single], [1, 4, single]])

# Same connectivity, but the C=O bond labelled as single
relabelled = Molecule.from_symbols(hcho_symbols, hcho_coords,
                                   bond_data=[[1, 2, single], [1, 3, single], [1, 4, single]])

print('Connectivity only: RMSD =', hcho.conformsd(relabelled, align=True, remap=True).rmsd)
try:
    hcho.conformsd(relabelled, align=True, remap=True, use_bond_label=True)
except ValueError as error:
    print('With bond types: ValueError:', error)

# %% [markdown]
# ## 13. Atom labels
#
# Every atom carries an integer label (0 by default). With `use_atom_label=True`, atoms are only matched with atoms of the same element *and* label. Here four argon atoms sit on the corners of a 2 Å × 1 Å rectangle: the same coordinates, labelled by rows in `a` and by columns in `b`.

# %%
# Example 13 - Restrict matching with labels

rectangle = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
a = Molecule.from_symbols(['Ar'] * 4, rectangle, labels=[1, 1, 2, 2], name='rows')
b = Molecule.from_symbols(['Ar'] * 4, rectangle, labels=[1, 2, 2, 1], name='columns')
print('atom_data of a (atomic number, label):', a.atom_data.tolist())

for use_atom_label in (False, True):
    result = a.atormsd(b, align=True, remap=True, use_atom_label=use_atom_label)
    print(f'use_atom_label={use_atom_label!s:5}  RMSD = {result.rmsd:.4f}  mapping = {result.mapping}')

# %% [markdown]
# ## 14. Complexes with several fragments
#
# A fragment is a connected piece of the bond graph. By default each molecule must be a single fragment; raise `max_frag` to compare complexes, salts or clusters of molecules. Here an ethanol dimer is compared with a rotated copy that lists the two molecules in the opposite order.

# %%
# Example 14 - An ethanol dimer

shift = [0.0, 0.0, 4.0]
dimer = Molecule.from_symbols(symbols * 2, np.vstack([coords, coords + shift]), name='dimer')
swapped = Molecule.from_symbols(symbols * 2, np.vstack([coords + shift, coords]) @ rotation.T,
                                name='dimer_swapped')

try:
    dimer.conformsd(swapped, align=True, remap=True, rebond=True)
except ValueError as error:
    print('ValueError:', error)

result = dimer.conformsd(swapped, align=True, remap=True, rebond=True, max_frag=2)
print(f'RMSD = {result.rmsd:.2e}')
print('Mapping:', result.mapping)   # the first molecule of dimer is the second of swapped

# %% [markdown]
# ## 15. Search settings and diagnostics
#
# With `align=True, remap=True` the library samples random orientations of `mol1`. The search stops when the best solution has been found `min_freq` times or after `max_trial` orientations. Results are reproducible unless `random=True` seeds the generator from the clock. For conformers, keep the default `min_freq=100`, the value validated on large benchmarks.

# %%
# Example 15 - Search settings for clusters

mol0 = Molecule.from_file('clusters/Ar24Cl2_1.xyz')
mol1 = Molecule.from_file('clusters/Ar24Cl2_2.xyz')

for settings in ({}, {'min_freq': 3}, {'max_trial': 20}, {'random': True}):
    result = mol0.atormsd(mol1, align=True, remap=True, **settings)
    print(f'{str(settings):20} RMSD = {result.rmsd:.4f}')

# %% [markdown]
# `print_stats=True` prints the ranked local minima and search statistics, and `print_assignment_tree=True` (conformers only) prints the assignment tree of the HNA partition. The library prints them from compiled code, so depending on your Jupyter setup they may show up in the terminal that runs Jupyter rather than below the cell.

# %%
# Example 15b - Diagnostics

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')
result = mol0.conformsd(mol1, align=True, remap=True, print_stats=True, print_assignment_tree=True)

# %% [markdown]
# ## 16. Pruning the conformer search
#
# With `align=True, remap=True` the stochastic search solves the assignment of each random orientation over the whole assignment tree. `prune=True` adds branch and bound, which skips the subtrees that cannot beat the best assignment found so far: the results are the same, and it can be faster for large molecules. Unlike `prune` of `atormsd`, it takes no tolerance.

# %%
# Example 16 - Pruning the assignment search

import time

mol0 = Molecule.from_file('conformers/CID168301727_1.sdf')
mol1 = Molecule.from_file('conformers/CID168301727_2.sdf')

for prune in (False, True):
    start = time.perf_counter()
    result = mol0.conformsd(mol1, align=True, remap=True, prune=prune)
    print(f'prune={prune!s:5}  RMSD = {result.rmsd:.4f}  ({time.perf_counter() - start:.3f} s)')

# %% [markdown]
# ## 17. Keeping the configuration of stereo elements
#
# The bond graph says nothing about stereochemistry. The mapping with the lowest RMSD can therefore exchange two equivalent atoms bonded to the same carbon, e.g. two hydrogens of a CH₃ or CH₂ group, in a way that inverts that carbon. Both structures are fine, but a double-ended interpolation between them (NEB, string or IDPP paths, double-ended saddle searches) would have to flatten the carbon on the way, which gives an unstable path.
#
# `keep_stereo=True` (only used with `remap=True`) prefers the mappings that keep the configuration of every stereo element, even at a higher RMSD: the handedness of the sp3 centers, the ligand arrangement of centers with four to six bonds that are not tetrahedral (e.g. cis and trans positions at a metal), and, with `use_bond_label=True`, the configuration of double bonds, cumulenes and hindered axes (example 17b). Below, the anti and syn (eclipsed) conformers of butane, the end points of a rotation about its central bond, are built in memory and compared. The lowest-RMSD mapping (about 1.46 Å) inverts two carbons; the best mapping that inverts none has an RMSD of about 1.64 Å.

# %%
# Example 17 - Keep the handedness of sp3 centers

# Butane: carbons C1-C4, then the hydrogens of C1 (3), C2 (2), C3 (2) and C4 (3)
butane_symbols = ['C'] * 4 + ['H'] * 10
anti = np.array([
    [  0.0000,   0.0000,   0.0000],
    [  1.5300,   0.0000,   0.0000],
    [  2.1031,  -1.4186,   0.0000],
    [  3.6331,  -1.4186,   0.0000],
    [ -0.3633,  -0.5138,   0.8900],
    [ -0.3633,   1.0277,   0.0000],
    [ -0.3633,  -0.5138,  -0.8900],
    [  1.8703,   0.5293,   0.8900],
    [  1.8703,   0.5293,  -0.8900],
    [  1.7628,  -1.9479,   0.8900],
    [  1.7628,  -1.9479,  -0.8900],
    [  3.9965,  -0.9048,   0.8900],
    [  3.9965,  -2.4463,   0.0000],
    [  3.9965,  -0.9048,  -0.8900],
])
syn = np.array([
    [  0.0000,   0.0000,   0.0000],
    [  1.5300,   0.0000,   0.0000],
    [  2.1031,  -1.4186,   0.0000],
    [  1.0026,  -2.4814,   0.0000],
    [ -0.3633,  -0.5138,   0.8900],
    [ -0.3633,   1.0277,   0.0000],
    [ -0.3633,  -0.5138,  -0.8900],
    [  1.8703,   0.5293,   0.8900],
    [  1.8703,   0.5293,  -0.8900],
    [  2.7157,  -1.5630,  -0.8900],
    [  2.7157,  -1.5630,   0.8900],
    [  0.3843,  -2.3642,  -0.8900],
    [  1.4551,  -3.4730,   0.0000],
    [  0.3843,  -2.3642,   0.8900],
])

mol0 = Molecule.from_symbols(butane_symbols, anti, name='butane_anti')
mol1 = Molecule.from_symbols(butane_symbols, syn, name='butane_syn')

plain = mol0.conformsd(mol1, align=True, remap=True, rebond=True)
kept = mol0.conformsd(mol1, align=True, remap=True, rebond=True, keep_stereo=True)
print(f'Lowest RMSD:                  {plain.rmsd:.4f} Å')
print(f'Lowest RMSD with keep_stereo: {kept.rmsd:.4f} Å')

# Pruning (example 16) can be added; the mapping is the same
pruned = mol0.conformsd(mol1, align=True, remap=True, rebond=True, keep_stereo=True, prune=True)
print('Same mapping with prune=True:', np.array_equal(pruned.mapping, kept.mapping))

# Lines of mol0 whose partner in mol1 differs between the two mappings (1-based)
for j in np.flatnonzero(plain.mapping != kept.mapping):
    print(f'line {j + 1:2} ({mol0.symbols[j]}): atom {plain.mapping[j] + 1:2} of mol1 -> atom {kept.mapping[j] + 1:2}')

# %% [markdown]
# The lines that change partner are hydrogens of a methyl group and of the CH₂ group bonded to it: in the lowest-RMSD mapping both groups are paired in orders that invert their carbons. (Several mappings related by the symmetry of butane give practically the same RMSD, so which methyl group it is may vary.) With `keep_stereo=True` the methyl group is only rotated, which a torsion can do, and `kept.apply_to(mol1)` can be interpolated with `mol0` without flattening any carbon.
#
# The configuration of each element is read once from the coordinates; centers close to planar, centers with three bonds (such as amine nitrogens), and distorted or fluxional centers, are not constrained. The atoms paired after the search (dummy atoms, and hydrogens with `heavy_only=True`) are kept consistent too. `keep_stereo=True` can be combined with `prune=True`, which gives the same mapping and can be faster for large molecules.

# %% [markdown]
# ### 17b. Double bonds
#
# Exchanging the two hydrogens of a =CH₂ group does not invert any center: it turns the double bond by 180°, which an interpolation cannot follow at low energy either. Only the bond types tell which bonds are double, so double bonds are kept only with `use_bond_label=True` (bond type `'2'`, or `'am'` for an amide C–N bond). Below, two structures of 1-butene related by a half-turn of the ethyl group about the C2–C3 bond (C=C–C–C dihedral from 118° to −62°) are compared. Without bond types `keep_stereo=True` only keeps the sp3 centers and gives the lowest-RMSD mapping (about 1.28 Å), which exchanges the =CH₂ hydrogens; with them, the best mapping that keeps the double bond has an RMSD of about 1.33 Å.

# %%
# Example 17b - Keep the configuration of double bonds

# 1-butene: C1=C2-C3-C4, then the hydrogens of C1 (2), C2 (1), C3 (2) and C4 (3)
butene_a = np.array([
    [   0.0000,    0.0000,    0.0000],
    [  -1.2006,   -0.1760,   -0.5660],
    [  -2.1150,   -1.3256,   -0.2588],
    [  -3.4325,   -0.8457,    0.3299],
    [   0.3909,   -0.6934,    0.7381],
    [   0.6202,    0.8503,   -0.2667],
    [  -1.5460,    0.5449,   -1.3045],
    [  -2.3096,   -1.8778,   -1.1853],
    [  -1.6426,   -2.0273,    0.4385],
    [  -4.0880,   -1.6984,    0.5342],
    [  -3.9556,   -0.1758,   -0.3610],
    [  -3.2729,   -0.3083,    1.2709],
])
butene_b = np.array([
    [   0.0000,    0.0000,    0.0000],
    [  -1.2006,   -0.1760,   -0.5660],
    [  -2.1150,   -1.3256,   -0.2588],
    [  -1.4748,   -2.6569,   -0.6200],
    [   0.3909,   -0.6934,    0.7381],
    [   0.6202,    0.8503,   -0.2667],
    [  -1.5460,    0.5449,   -1.3045],
    [  -2.3493,   -1.3125,    0.8117],
    [  -3.0656,   -1.2250,   -0.7955],
    [  -2.1531,   -3.4809,   -0.3762],
    [  -0.5425,   -2.8123,   -0.0666],
    [  -1.2490,   -2.7097,   -1.6905],
])

single, double = bond_type_code('1'), bond_type_code('2')
butene_symbols = ['C'] * 4 + ['H'] * 8
butene_bonds = [[1, 2, double], [2, 3, single], [3, 4, single],
                [1, 5, single], [1, 6, single], [2, 7, single], [3, 8, single],
                [3, 9, single], [4, 10, single], [4, 11, single], [4, 12, single]]
mol0 = Molecule.from_symbols(butene_symbols, butene_a, bond_data=butene_bonds, name='butene_a')
mol1 = Molecule.from_symbols(butene_symbols, butene_b, bond_data=butene_bonds, name='butene_b')

sp3_only = mol0.conformsd(mol1, align=True, remap=True, keep_stereo=True)
kept = mol0.conformsd(mol1, align=True, remap=True, keep_stereo=True, use_bond_label=True)
print(f'keep_stereo without bond types (sp3 centers only): {sp3_only.rmsd:.4f} Å')
print(f'keep_stereo with use_bond_label (also C=C):         {kept.rmsd:.4f} Å')

# Lines of mol0 whose partner in mol1 differs between the two mappings (1-based)
for j in np.flatnonzero(sp3_only.mapping != kept.mapping):
    print(f'line {j + 1:2} ({mol0.symbols[j]}): atom {sp3_only.mapping[j] + 1:2} of mol1 -> atom {kept.mapping[j] + 1:2}')

# %% [markdown]
# The lines that change partner are the two hydrogens of C1, the =CH₂ group. The other labels work the same way: a chain of cumulated double bonds, such as an allene, keeps its cis/trans relation or the sense of its chiral axis, and a single bond labelled `'ax'` (e.g. the bond between the rings of an atropisomeric biaryl) keeps the sense of its axis. No file format has a type for such bonds, so set it in `bond_data` with `bond_type_code('ax')`. Bonds perceived with `rebond=True` have no type, so with them only the centers are kept.
