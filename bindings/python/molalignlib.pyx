# cython: language_level=3
"""
Python interface of MolAlignLib, compiled with Cython into a single
extension module. Private low-level wrappers call the C functions of
molalignlib.h directly; the high-level classes below are built on them.

Supported file formats (via chemfiles):
  - XYZ        (.xyz)
  - SDF / MOL  (.sdf, .mol)
  - MOL2       (.mol2)
  - and many others

Classes
-------
Molecule
    A set of atoms with 3-D coordinates and an optional bond table. The same
    object can be compared in two ways, one method per algorithm of the
    library. In all of them, the molecule the method is called on (self) is
    the reference: it stays fixed, and the other one is aligned and
    reordered onto it.

    atormsd(other, ...)
        Unstructured comparison. Bonds are ignored and atoms are matched
        only within atom types.

    conformsd(other, ...)
        Conformer comparison. Atom assignments always
        respect the bond topology (HNA partitioning); both molecules must
        have the same bond graph. With keep_stereo=True the mappings also
        keep the configuration of the stereo elements (e.g. no swapped
        methyl hydrogens), as needed by double-ended interpolations.

Bond types
----------
A bond type is a label (a short string such as "1", "ab" or "3/2")
passed to the library as an integer code; bond_type_code and
bond_type_label convert between the two. The library compares the codes
literally, with one exception: keep_stereo with use_bond_type reads "2"
(double bond), "am" (amide C-N bond, read as a double bond) and "ax"
(single bond with hindered rotation) to find double bonds, cumulenes and
chiral axes. The blank label "" stands for the undefined type, which cannot
be compared. Bonds read from files get labels translated from the bond
orders of the file (see _extract_frame_data); no order gives "ax", so
hindered bonds must be labelled in bond_data.

Dummy atoms
-----------
Dummy atoms (symbol "X" or "Du", element number DUMMY_ATOMIC_NUMBER = 0),
such as lone pairs or centroids, are kept, with their bonds, but never
compared: like the hydrogens with heavy_only=True they take no part in the
search, the RMSD or the superposition, and are paired afterwards (bonded to
the image of a compared neighbour first, then by distance), so they follow
the alignment and RMSDResult.apply_to carries them along. Their numbers may
differ between the two molecules; the padding atoms that then fill the
mapping are dummy atoms too. A molecule with nothing but dummy atoms (or
hydrogen and dummy atoms with heavy_only=True) cannot be compared.

Bond perception
---------------
With rebond=True the bonds are perceived from geometry: two atoms are
bonded when closer than the sum of their covalent radii plus bond_tol
(Angstrom), which defaults to BOND_TOL_DEFAULT, the same default as the
-rebond option of the command-line programs. Dummy atoms are never bonded
from geometry: the bonds given for them are kept.

RMSDResult
    Return value of the comparison methods. By default (max_records not given) only
    the single best solution is computed and returned as one RMSDResult.
    When max_records is given explicitly, a list of up to max_records
    RMSDResult objects is returned instead, best first (even when
    max_records=1, which gives a list of length 1). The returned list may
    be shorter than max_records if the library did not find that many
    distinct solutions.
"""

from pathlib import Path

import numpy as np
cimport numpy as np
from libc.stdlib cimport malloc, free
import chemfiles

np.import_array()


# =========================================================================== #
# Low-level wrappers of the C functions (molalignlib.h)                       #
# =========================================================================== #

# Each C function has a private Python wrapper below, named after it
# without the molalignlib_ prefix. Validation, buffer allocation, error
# handling and result packing are shared helpers.
cdef extern from "molalignlib.h":
    # Error codes of the error_code argument, taken from molalignlib.h so
    # their values are not repeated here
    enum: MOLALIGNLIB_SUCCESS
    enum: MOLALIGNLIB_ERROR_NOT_ISOMERS
    enum: MOLALIGNLIB_ERROR_ATOM_TYPE_MISMATCH
    enum: MOLALIGNLIB_ERROR_TOO_MANY_FRAGMENTS
    enum: MOLALIGNLIB_ERROR_BOND_MISMATCH
    enum: MOLALIGNLIB_ERROR_NOT_CONFORMERS
    enum: MOLALIGNLIB_ERROR_ASSIGNMENT_FAILED
    enum: MOLALIGNLIB_ERROR_INVALID_ATOMIC_NUMBER
    enum: MOLALIGNLIB_ERROR_INVALID_BOUND
    enum: MOLALIGNLIB_ERROR_INVALID_BOND_TYPE
    enum: MOLALIGNLIB_ERROR_UNDEFINED_BOND_TYPE
    enum: MOLALIGNLIB_ERROR_INCOMPATIBLE_OPTIONS
    enum: MOLALIGNLIB_ERROR_NO_COMPARED_ATOMS

    void molalignlib_atormsd(
        int n_atom1, const int *atom_data1, const double *coords1,
        int n_atom2, const int *atom_data2, const double *coords2,
        bint align_flag, bint remap_flag, bint heavy_flag, bint massweight_flag,
        bint mirror_flag, bint useatomlabel_flag,
        bint printstats_flag, bint random_flag,
        bint prune_flag, double prune_tol, int min_freq, int max_trials,
        int max_records,
        double *rmsd_list, int *mapping_list,
        double *transform_list, int *n_record, int *error_code)

    void molalignlib_conformsd(
        int n_atom1, const int *atom_data1, const double *coords1,
        int n_bond1, const int *bond_data1,
        int n_atom2, const int *atom_data2, const double *coords2,
        int n_bond2, const int *bond_data2,
        bint align_flag, bint remap_flag, bint heavy_flag, bint massweight_flag,
        bint mirror_flag, bint useatomlabel_flag, bint rebond_flag, double bond_tol,
        bint usebondtype_flag, bint keepstereo_flag, bint prune_flag,
        bint printstats_flag, bint printassigntree_flag, bint random_flag,
        int min_freq, int max_trials, int max_frags,
        int max_records,
        double *rmsd_list, int *mapping_list,
        double *transform_list, int *n_record, int *error_code)


# Default bond detection tolerance (Angstrom) of rebond=True: the default of
# -bondtol in the command-line programs (BOND_TOL_DEFAULT in parameters.f90)
BOND_TOL_DEFAULT = 0.4


# Messages for every error code of the C functions. Each function can only
# return a subset of them (see molalignlib.h); codes that a function never
# returns are simply never looked up for it.
_ERROR_MESSAGES = {
    MOLALIGNLIB_ERROR_INVALID_ATOMIC_NUMBER: "Atomic number out of range (valid: 1 to 104, or 0 for a dummy atom).",
    MOLALIGNLIB_ERROR_NOT_ISOMERS: "Molecules are not isomers (different atom counts or compositions).",
    MOLALIGNLIB_ERROR_ATOM_TYPE_MISMATCH: "Atom type mismatch between the two molecules.",
    MOLALIGNLIB_ERROR_TOO_MANY_FRAGMENTS: "One or both molecules have more molecular fragments "
       "(connected components of the bond graph) than max_frags.",
    MOLALIGNLIB_ERROR_BOND_MISMATCH: "Bond connectivity mismatch between the two conformers, or bond "
       "type mismatch when usebondtype_flag=True (only raised when remap_flag=False).",
    MOLALIGNLIB_ERROR_NOT_CONFORMERS: "Molecules are not conformers (same composition but different "
       "bond graphs, or different bond types when usebondtype_flag=True; only raised when "
       "remap_flag=True).",
    MOLALIGNLIB_ERROR_ASSIGNMENT_FAILED: "Assignment failed (pruning tolerance might be too tight).",
    MOLALIGNLIB_ERROR_INVALID_BOUND: "A bound parameter is out of range.",
    MOLALIGNLIB_ERROR_INVALID_BOND_TYPE: "Invalid bond type code between compared atoms (not the "
       "code of any bond type label; only raised when usebondtype_flag=True).",
    MOLALIGNLIB_ERROR_UNDEFINED_BOND_TYPE: "Bond of undefined type between compared atoms; it "
       "cannot be compared when usebondtype_flag=True.",
    # No longer returned by the library (keepstereo_flag and prune_flag can
    # be combined); kept because molalignlib.h still defines the code
    MOLALIGNLIB_ERROR_INCOMPATIBLE_OPTIONS: "Incompatible options.",
    MOLALIGNLIB_ERROR_NO_COMPARED_ATOMS: "A molecule has no atoms to compare (only dummy atoms, "
       "or only hydrogen and dummy atoms with heavy_flag=True).",
}

# Bond array passed when no bonds are given (bond_data=None)
_EMPTY_BONDS = np.empty((0, 3), dtype=np.int32)


# --------------------------------------------------------------------------- #
# Shared helpers                                                              #
# --------------------------------------------------------------------------- #

cdef _validate_atoms(
    np.ndarray[np.int32_t,   ndim=2] atom_data1,
    np.ndarray[np.float64_t, ndim=2] coords1,
    np.ndarray[np.int32_t,   ndim=2] atom_data2,
    np.ndarray[np.float64_t, ndim=2] coords2,
):
    """Validate atom/coord shapes; raise ValueError on failure."""
    if atom_data1.ndim != 2 or atom_data1.shape[1] != 2:
        raise ValueError("atom_data1 must have shape (n, 2)")
    if atom_data2.ndim != 2 or atom_data2.shape[1] != 2:
        raise ValueError("atom_data2 must have shape (n, 2)")
    if coords1.ndim != 2 or coords1.shape[1] != 3:
        raise ValueError("coords1 must have shape (n, 3)")
    if coords2.ndim != 2 or coords2.shape[1] != 3:
        raise ValueError("coords2 must have shape (n, 3)")


def _validate_counts(**counts):
    """
    Validate count parameters (*_freq, max_*):
    each must be >= 1. Raise ValueError naming the first offending one.
    The C functions check them as well (MOLALIGNLIB_ERROR_INVALID_BOUND),
    but checking here gives a precise message before any buffer is
    allocated.
    """
    for name, value in counts.items():
        if value < 1:
            raise ValueError("{} must be >= 1 (got {})".format(name, value))


cdef _validate_bonds(np.ndarray[np.int32_t, ndim=2] bd1,
                      np.ndarray[np.int32_t, ndim=2] bd2):
    """Validate bond-array shapes; raise ValueError on failure."""
    if bd1.ndim != 2 or bd1.shape[1] != 3:
        raise ValueError("bond_data1 must have shape (b, 3)")
    if bd2.ndim != 2 or bd2.shape[1] != 3:
        raise ValueError("bond_data2 must have shape (b, 3)")


cdef double _bond_tol_value(bond_tol) except? -1.0:
    """C value of bond_tol: BOND_TOL_DEFAULT when bond_tol is None."""
    if bond_tol is None:
        return BOND_TOL_DEFAULT
    return <double>bond_tol


cdef _raise_on_error(int err, str func_name):
    """Raise ValueError for a nonzero error code from the C library."""
    if err != MOLALIGNLIB_SUCCESS:
        raise ValueError(
            _ERROR_MESSAGES.get(err, "{} error code {}.".format(func_name, err))
        )


cdef int _alloc_buffers(int max_records, int n_atom,
                         double **rmsd_list, int **mapping_list,
                         double **transform_list) except -1:
    """
    Allocate the three output buffers for max_records records of n_atom
    mapping entries. Returns 0; on failure frees any allocated buffer and
    raises MemoryError.
    """
    rmsd_list[0]      = <double *>malloc(max_records * sizeof(double))
    mapping_list[0]  = <int *>malloc(max_records * n_atom * sizeof(int))
    transform_list[0] = <double *>malloc(max_records * 16 * sizeof(double))

    if rmsd_list[0] == NULL or mapping_list[0] == NULL or transform_list[0] == NULL:
        if rmsd_list[0] != NULL: free(rmsd_list[0])
        if mapping_list[0] != NULL: free(mapping_list[0])
        if transform_list[0] != NULL: free(transform_list[0])
        raise MemoryError("Could not allocate output buffers.")
    return 0


cdef _pack_outputs(double *rmsd_list, int *mapping_list, double *transform_list,
                    int n_atom, int n_record):
    """Copy the first n_record records of the C buffers into numpy arrays."""
    rmsd = np.array([rmsd_list[i] for i in range(n_record)], dtype=np.float64)

    mapping = np.empty((n_record, n_atom), dtype=np.int32)
    for r in range(n_record):
        for a in range(n_atom):
            mapping[r, a] = mapping_list[r * n_atom + a]

    transform = np.empty((n_record, 4, 4), dtype=np.float64)
    for r in range(n_record):
        for a in range(16):
            transform[r, a // 4, a % 4] = transform_list[r * 16 + a]

    return rmsd, mapping, transform


# --------------------------------------------------------------------------- #
# _atormsd                                                                    #
# --------------------------------------------------------------------------- #

def _atormsd(
    np.ndarray[np.int32_t,   ndim=2] atom_data1,
    np.ndarray[np.float64_t, ndim=2] coords1,
    np.ndarray[np.int32_t,   ndim=2] atom_data2,
    np.ndarray[np.float64_t, ndim=2] coords2,
    bint   align_flag,
    bint   remap_flag,
    bint   heavy_flag,
    bint   massweight_flag,
    bint   mirror_flag,
    bint   useatomlabel_flag,
    bint   printstats_flag,
    bint   random_flag,
    bint   prune_flag,
    prune_tol,
    int    min_freq,
    int    max_trials,
    int    max_records = 1,
):
    """
    Thin wrapper around the C ``molalignlib_atormsd`` function (see molalignlib.h
    for the meaning of the flags).

    Parameters
    ----------
    atom_data1, atom_data2 : int32 array, shape (n, 2)
        ``[[atomic_number, label], ...]`` for each molecule; atomic numbers
        1 to 104, or 0 for a dummy atom (kept and paired, never compared).
    coords1, coords2 : float64 array, shape (n, 3)
        Cartesian coordinates in Angstrom.
    min_freq, max_trials : int
        Convergence frequency and maximum number of random orientations of
        the search; both must be >= 1.
    max_records : int, default 1
        Maximum number of ranked candidate solutions to return (>= 1).
        Records beyond the first are only ever produced when both
        ``align_flag`` and ``remap_flag`` are true; otherwise exactly one
        solution is returned regardless of this value.
    prune_tol : float or None
        Pruning tolerance (Angstrom). Required (no default) when
        ``prune_flag`` is true; unused otherwise.
    (the remaining arguments map one-to-one onto the C arguments)

    Returns
    -------
    rmsd : float64 ndarray, shape (n_record,)
        RMSD of each returned candidate solution, best first.
    mapping : int32 ndarray, shape (n_record, n_padding) — 0-based
        ``n_padding = max(n_atom1, n_atom2)``. Each row is a permutation of
        ``0..n_padding-1``; entry ``j`` is the atom of cluster 2 placed on line
        ``j`` of cluster 1. The smaller cluster is padded with padding atoms
        appended after its real atoms: values ``>= n_atom2`` denote padding
        atoms of cluster 2, and entries ``j >= n_atom1`` hold the extra atoms
        of cluster 2. Sizes differ when the numbers of dummy atoms, or of
        hydrogens with ``heavy_flag=True``, differ; padding atoms are dummy
        atoms.
    transform : float64 ndarray, shape (n_record, 4, 4)
        Homogeneous matrices mapping the input coordinates of molecule 2 to
        the molecule-1 frame. With ``mirror_flag=True`` the 3x3 block
        includes the reflection (determinant -1). With ``align_flag=False``
        it is the identity, or just the reflection when mirroring.

    ``n_record`` (<= max_records) is however many distinct solutions the
    library actually found; it may be smaller than requested.
    """
    _validate_atoms(atom_data1, coords1, atom_data2, coords2)
    _validate_counts(min_freq=min_freq, max_trials=max_trials, max_records=max_records)

    cdef int n1 = atom_data1.shape[0]
    cdef int n2 = atom_data2.shape[0]
    cdef int n_padding = max(n1, n2)

    atom_data1 = np.ascontiguousarray(atom_data1)
    atom_data2 = np.ascontiguousarray(atom_data2)
    coords1    = np.ascontiguousarray(coords1)
    coords2    = np.ascontiguousarray(coords2)

    # prune_tol is required, and only used, when prune_flag=True
    cdef double c_prune_tol = 0.0
    if prune_flag:
        if prune_tol is None:
            raise ValueError("prune_tol is required when prune_flag=True")
        c_prune_tol = <double>prune_tol

    cdef int    n_record = 0
    cdef int    err         = 0

    cdef double *rmsd_list
    cdef int    *mapping_list
    cdef double *transform_list
    _alloc_buffers(max_records, n_padding, &rmsd_list, &mapping_list, &transform_list)

    try:
        molalignlib_atormsd(
            n1,
            <const int    *>atom_data1.data,
            <const double *>coords1.data,
            n2,
            <const int    *>atom_data2.data,
            <const double *>coords2.data,
            align_flag, remap_flag, heavy_flag, massweight_flag,
            mirror_flag, useatomlabel_flag,
            printstats_flag, random_flag,
            prune_flag, c_prune_tol, min_freq, max_trials,
            max_records,
            rmsd_list, mapping_list,
            transform_list, &n_record, &err,
        )

        _raise_on_error(err, "molalignlib_atormsd")

        rmsd, mapping, transform = _pack_outputs(
            rmsd_list, mapping_list, transform_list, n_padding, n_record
        )
    finally:
        free(rmsd_list)
        free(mapping_list)
        free(transform_list)

    return rmsd, mapping, transform


# --------------------------------------------------------------------------- #
# _conformsd                                                                  #
# --------------------------------------------------------------------------- #

def _conformsd(
    np.ndarray[np.int32_t,   ndim=2] atom_data1,
    np.ndarray[np.float64_t, ndim=2] coords1,
    np.ndarray[np.int32_t,   ndim=2] atom_data2,
    np.ndarray[np.float64_t, ndim=2] coords2,
    bond_data1                        = None,
    bond_data2                        = None,
    bint align_flag    = False,
    bint remap_flag    = False,
    bint heavy_flag    = False,
    bint massweight_flag     = False,
    bint mirror_flag   = False,
    bint useatomlabel_flag = False,
    bint rebond_flag   = False,
    bond_tol                          = None,
    bint usebondtype_flag = False,
    bint keepstereo_flag = False,
    bint prune_flag    = False,
    bint printstats_flag    = False,
    bint printassigntree_flag = False,
    bint random_flag   = False,
    int  min_freq      = 100,
    int  max_trials    = 10000,
    int  max_frags     = 1,
    int  max_records     = 1,
):
    """
    Thin wrapper around the C ``molalignlib_conformsd`` function (see
    molalignlib.h for the meaning of the flags).

    Parameters
    ----------
    atom_data1, atom_data2 : int32 array, shape (n, 2)
        ``[[atomic_number, label], ...]`` for each molecule; atomic numbers
        1 to 104, or 0 for a dummy atom (kept and paired, never compared).
    coords1, coords2 : float64 array, shape (n, 3)
        Cartesian coordinates in Angstrom.
    bond_data1, bond_data2 : int32 array, shape (b, 3), or None
        ``[[a1, a2, bond_type], ...]`` (1-based atom indices); every row is
        a bond. bond_type is the code of a bond type label (see "Bond
        types" in molalignlib.h), compared literally; it is only used with
        ``usebondtype_flag``, and any value is accepted without it.
        Pass ``None`` (or omit) when ``rebond_flag=True``; in that case the
        library derives connectivity from geometry.
    bond_tol : float or None, default None
        Bond detection tolerance (Angstrom) for geometry-based connectivity;
        None means ``BOND_TOL_DEFAULT``. Ignored when rebond_flag=False.
    usebondtype_flag : bool, default False
        Use the bond types (third column of ``bond_data``) to guide atom
        matching. The labels are compared literally, so both molecules must
        give the same bond the same label; only ``keepstereo_flag`` reads a
        meaning into "2", "am" and "ax". Ignored when ``rebond_flag=True``.
    keepstereo_flag : bool, default False
        Keep the configuration of the stereo elements (e.g. never exchange
        two hydrogens of a methyl group in a way that an interpolation
        could only follow through a planar CH3): sp3 centers, centers with
        four to six bonds fitted to ideal shapes, and with
        ``usebondtype_flag`` double bonds, cumulenes and "ax" bonds. Only
        used when ``remap_flag`` is true. Can be combined with
        ``prune_flag``.
    prune_flag : bool, default False
        Branch-and-bound pruning of the assignment search at each
        orientation of the random search. The assignments are the same;
        only the speed differs. Unrelated to the ``prune_flag`` of
        ``_atormsd``, which has a tolerance.
    align_flag, remap_flag : bool, default False
        Optimally superpose molecule 2, and search the atom permutation
        that minimises the RMSD.
    printassigntree_flag : bool
        Print the assignment tree and its combination counts to stdout.
    min_freq : int, default 100
        Stop the random orientation search once the best solution has been
        found this many times; also the threshold on the ratio of
        total to partial assignment combinations above which that search is
        used instead of exhaustive enumeration. Must be >= 1.
    max_trials : int, default 10000
        Maximum number of random orientations (>= 1).
    max_frags : int, default 1
        Maximum number of molecular fragments (connected components of the
        bond graph of the compared atoms, i.e. without the dummy atoms and
        the ``heavy_flag`` exclusions) allowed in each molecule (>= 1). An atom without bonds
        is a fragment of its own, so a molecule without bonds has as many
        fragments as atoms. Exceeding it raises ValueError.
    max_records : int, default 1
        Maximum number of ranked candidate solutions to return (>= 1).
        Records beyond the first are only ever produced when both
        ``align_flag`` and ``remap_flag`` are true; otherwise exactly one
        solution is returned regardless of this value.
    (the remaining keyword arguments map one-to-one onto the C arguments)

    Returns
    -------
    rmsd : float64 ndarray, shape (n_record,)
        RMSD of each returned candidate solution, best first.
    mapping : int32 ndarray, shape (n_record, n_padding) — 0-based
        ``n_padding = max(n_atom1, n_atom2)``. Each row is a permutation of
        ``0..n_padding-1``; entry ``j`` is the atom of molecule 2 placed on line
        ``j`` of molecule 1. The smaller molecule is padded with padding
        atoms appended after its real atoms: values ``>= n_atom2`` denote
        padding atoms of molecule 2, and entries ``j >= n_atom1`` hold the extra
        atoms of molecule 2. Sizes differ when the numbers of dummy atoms,
        or of hydrogens with ``heavy_flag=True``, differ; padding atoms are
        dummy atoms.
    transform : float64 ndarray, shape (n_record, 4, 4)
        Homogeneous matrices mapping the input coordinates of molecule 2 to
        the molecule-1 frame. With ``mirror_flag=True`` the 3x3 block
        includes the reflection (determinant -1). With ``align_flag=False``
        it is the identity, or just the reflection when mirroring.

    ``n_record`` (<= max_records) is however many distinct solutions the
    library actually found; it may be smaller than requested.
    """
    _validate_atoms(atom_data1, coords1, atom_data2, coords2)
    _validate_counts(min_freq=min_freq, max_trials=max_trials,
                     max_frags=max_frags, max_records=max_records)

    cdef int n1 = atom_data1.shape[0]
    cdef int n2 = atom_data2.shape[0]
    cdef int n_padding = max(n1, n2)

    atom_data1 = np.ascontiguousarray(atom_data1)
    atom_data2 = np.ascontiguousarray(atom_data2)
    coords1    = np.ascontiguousarray(coords1)
    coords2    = np.ascontiguousarray(coords2)

    # None means no bonds
    cdef np.ndarray[np.int32_t, ndim=2] bd1, bd2
    bd1 = np.ascontiguousarray(bond_data1 if bond_data1 is not None else _EMPTY_BONDS,
                                dtype=np.int32)
    bd2 = np.ascontiguousarray(bond_data2 if bond_data2 is not None else _EMPTY_BONDS,
                                dtype=np.int32)
    _validate_bonds(bd1, bd2)

    cdef int nb1 = bd1.shape[0]
    cdef int nb2 = bd2.shape[0]

    # bond_tol is only used when rebond_flag=True; None means the default
    cdef double c_bond_tol = _bond_tol_value(bond_tol)

    cdef int    n_record = 0
    cdef int    err         = 0

    cdef double *rmsd_list
    cdef int    *mapping_list
    cdef double *transform_list
    _alloc_buffers(max_records, n_padding, &rmsd_list, &mapping_list, &transform_list)

    try:
        molalignlib_conformsd(
            n1,
            <const int    *>atom_data1.data,
            <const double *>coords1.data,
            nb1,
            <const int    *>bd1.data,
            n2,
            <const int    *>atom_data2.data,
            <const double *>coords2.data,
            nb2,
            <const int    *>bd2.data,
            align_flag, remap_flag, heavy_flag, massweight_flag,
            mirror_flag, useatomlabel_flag, rebond_flag, c_bond_tol,
            usebondtype_flag, keepstereo_flag, prune_flag,
            printstats_flag, printassigntree_flag, random_flag,
            min_freq, max_trials, max_frags,
            max_records,
            rmsd_list, mapping_list,
            transform_list, &n_record, &err,
        )

        _raise_on_error(err, "molalignlib_conformsd")

        rmsd, mapping, transform = _pack_outputs(
            rmsd_list, mapping_list, transform_list, n_padding, n_record
        )
    finally:
        free(rmsd_list)
        free(mapping_list)
        free(transform_list)

    return rmsd, mapping, transform


# =========================================================================== #
# High-level interface                                                        #
# =========================================================================== #

__all__ = [
    "ATOMIC_SYMBOLS",
    "DUMMY_ATOMIC_NUMBER",
    "PADDING_ATOMIC_NUMBER",
    "BOND_TOL_DEFAULT",
    "symbol_to_atomic_number",
    "atomic_number_to_symbol",
    "bond_type_code",
    "bond_type_label",
    "RMSDResult",
    "Molecule",
    "read_frames",
]


# ---------------------------------------------------------------------------
# Element symbol <-> atomic number table
#
# Mirrors atomic_symbols(1:n_elem) in chemdata.f90, so index i is element
# number i of the Fortran core; entry 104 ("LJ") is the Lennard-Jones
# placeholder. Entry 0 ("X") is not an element: it is the dummy atom (see
# DUMMY_ATOMIC_NUMBER), also used for padding atoms.
# ---------------------------------------------------------------------------

ATOMIC_SYMBOLS = (
    "X",
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
    "Md", "No", "Lr", "LJ",
)

# Element number of dummy atoms ("X", "Du"), as in the Fortran core
# (DUMMY_ELNUM). It is not an element: dummy atoms are kept, and paired
# after the comparison, but never compared.
DUMMY_ATOMIC_NUMBER = 0

# Number given to the padding atoms ("X") that RMSDResult.apply_to appends,
# as the Fortran core does (PADDING_ELNUM). Padding atoms are dummy atoms.
PADDING_ATOMIC_NUMBER = DUMMY_ATOMIC_NUMBER

# Symbols of dummy atoms (uppercase). The first one is the symbol written.
_DUMMY_SYMBOLS = ("X", "DU")

# Case-insensitive symbol -> element number lookup (elements only).
_SYMBOL_TO_NUMBER = {sym.upper(): i for i, sym in enumerate(ATOMIC_SYMBOLS) if i > 0}

# Highest element number that is a real element (Lr). Above it, chemfiles'
# numbering (104 = Rf, ...) and the library's (104 = LJ) disagree.
_LAST_REAL_ELEMENT = _SYMBOL_TO_NUMBER["LR"]


def symbol_to_atomic_number(symbol):
    """
    Look up the atomic number (1 to 104) of an element symbol, or
    DUMMY_ATOMIC_NUMBER (0) for the dummy symbols "X" and "Du"
    (case-insensitive). Raises ValueError for anything else.
    """
    key = symbol.strip().upper()
    if key in _DUMMY_SYMBOLS:
        return DUMMY_ATOMIC_NUMBER
    try:
        return _SYMBOL_TO_NUMBER[key]
    except KeyError:
        raise ValueError("Unrecognized element symbol: {!r}".format(symbol))


def atomic_number_to_symbol(number):
    """
    Element symbol of an element number, "X" for DUMMY_ATOMIC_NUMBER, or
    the number as a string if unknown.
    """
    number = int(number)
    if 0 <= number < len(ATOMIC_SYMBOLS):
        return ATOMIC_SYMBOLS[number]
    return str(number)


# ---------------------------------------------------------------------------
# Bond types
#
# Mirrors file_utils::bondtype_code and file_utils::bondtype_str in
# file_utils.f90 (see parameters.f90). A label is a digit 1-9, a letter
# followed by a letter or digit, or a digit, a separator and a digit; valid
# codes are 1.._BT_MAX. The blank label "" is the undefined type, whose code
# is the radix _BT_MAX + 1 (it is not the code of any label).
# ---------------------------------------------------------------------------

_BT_DIGITS = "0123456789"
_BT_LETTERS = "abcdefghijklmnopqrstuvwxyz"
_BT_ALNUM = _BT_DIGITS + _BT_LETTERS
_BT_SEPARATORS = "/:-.,"
_BT_BLOCK2 = 10
_BT_BLOCK3 = _BT_BLOCK2 + len(_BT_LETTERS) * len(_BT_ALNUM)
_BT_MAX = _BT_BLOCK3 + 100 * len(_BT_SEPARATORS) - 1
# Code of a bond of undefined type: the radix, which is not the code of any
# label (UNDEFINED_BOND_TYPE in parameters.f90)
_UNDEFINED_BOND_TYPE = _BT_MAX + 1


def bond_type_code(label):
    """
    Integer code of a bond type label (case-insensitive, surrounding blanks
    ignored), for the third column of bond_data. Raises ValueError for a
    string that is not a bond type label.

    A label is a digit 1-9, a letter followed by a letter or a digit, or a
    digit, one of the separators / : - . , and a digit. The library only
    checks whether two labels are the same string, except that keep_stereo
    with use_bond_type reads "2" and "am" as double bonds and "ax" as a
    single bond with hindered rotation. The blank label "" stands for the
    undefined type and gives a code of its own, which cannot be compared
    with use_bond_type.
    """
    s = str(label).strip().lower()
    if not s:
        return _UNDEFINED_BOND_TYPE
    if len(s) == 1 and s in _BT_DIGITS[1:]:
        return _BT_DIGITS.index(s)
    if len(s) == 2 and s[0] in _BT_LETTERS and s[1] in _BT_ALNUM:
        return _BT_BLOCK2 + len(_BT_ALNUM) * _BT_LETTERS.index(s[0]) + _BT_ALNUM.index(s[1])
    if len(s) == 3 and s[0] in _BT_DIGITS and s[1] in _BT_SEPARATORS and s[2] in _BT_DIGITS:
        return (_BT_BLOCK3 + 100 * _BT_SEPARATORS.index(s[1])
                + 10 * _BT_DIGITS.index(s[0]) + _BT_DIGITS.index(s[2]))
    raise ValueError("Not a bond type label: {!r}".format(label))


def bond_type_label(code):
    """
    Bond type label of an integer code (the inverse of bond_type_code): ""
    for the undefined type. Raises ValueError for an invalid code.
    """
    code = int(code)
    if code == _UNDEFINED_BOND_TYPE:
        return ""
    if 1 <= code < _BT_BLOCK2:
        return _BT_DIGITS[code]
    if _BT_BLOCK2 <= code < _BT_BLOCK3:
        i, j = divmod(code - _BT_BLOCK2, len(_BT_ALNUM))
        return _BT_LETTERS[i] + _BT_ALNUM[j]
    if _BT_BLOCK3 <= code <= _BT_MAX:
        k, rest = divmod(code - _BT_BLOCK3, 100)
        n, d = divmod(rest, 10)
        return _BT_DIGITS[n] + _BT_SEPARATORS[k] + _BT_DIGITS[d]
    raise ValueError("Not a bond type code: {}".format(code))


# Conventional label of each chemfiles bond order (chfl_bond_order). The
# library compares bond types literally, so the directed orders are made
# undirected here: a directed type would not match the same bond listed the
# other way round (dative R on a-b is dative L on b-a). Dative bonds become
# "dv" and stereo single bonds (up, down) single bonds. Orders not listed
# (including Unknown) have the blank label, the undefined type. No order
# gives "ax" (a single bond with hindered rotation, read by keep_stereo):
# such bonds must be labelled in bond_data.
_CHEMFILES_BOND_LABELS = {
    1: "1",      # Single
    2: "2",      # Double
    3: "3",      # Triple
    4: "4",      # Quadruple
    5: "5",      # Quintuplet
    250: "1",    # Down (stereo single bond)
    251: "1",    # Up (stereo single bond)
    252: "dv",   # Dative R
    253: "dv",   # Dative L
    254: "am",   # Amide
    255: "ar",   # Aromatic
}


# ---------------------------------------------------------------------------
# Result type
# ---------------------------------------------------------------------------

class RMSDResult(object):
    """Return value of the comparison methods of Molecule."""

    def __init__(self, rmsd, mapping, transform):
        self.rmsd = rmsd
        """Root-mean-square deviation (Angstrom)."""
        self.mapping = mapping
        """0-based index array mapping other's atoms onto self's atoms.

        Entry j is the atom of `other` placed on line j of `self`. Its length
        is max(len(self), len(other)); the two differ when the numbers of
        dummy atoms, or of hydrogens with heavy_only=True, differ. Values
        >= len(other) denote padding atoms (dummy atoms) that
        pad `other`; entries j >= len(self) hold the extra atoms of `other`.
        """
        self.transform = transform
        """4x4 homogeneous matrix mapping other's input coordinates to self's frame.

        Rotation plus translation; with mirror=True the 3x3 block also
        includes the reflection (determinant -1), so apply_to returns the
        mirrored, aligned structure.
        """

    def apply_to(self, molecule):
        """
        Apply the stored transform and atom permutation to a Molecule,
        returning a new Molecule aligned and reordered to match the reference.

        The result has len(mapping) atoms, so line j of it corresponds
        to line j of the reference. Dummy atoms are carried along like any
        other atom. If the reference has more atoms (when the numbers of
        dummy atoms, or of hydrogens with heavy_only=True, differ), the
        missing lines are filled with padding atoms, which are dummy atoms
        (symbol "X", number PADDING_ATOMIC_NUMBER) at placeholder
        coordinates. If it has fewer, the extra atoms come last. Bonds are
        renumbered to the new atom order.
        """
        if not isinstance(molecule, Molecule):
            raise TypeError("Expected Molecule, got {}".format(type(molecule).__name__))

        R = self.transform[:3, :3]
        t = self.transform[:3, 3]
        idx = np.asarray(self.mapping)

        # When the permutation is longer than the molecule, pad it with
        # padding atoms ("X") appended after the real atoms, as the Fortran
        # core does, so that every index is valid.
        coords = molecule.coords
        atom_data = molecule.atom_data
        symbols = list(molecule.symbols)
        n_padding = len(idx) - len(coords)
        if n_padding > 0:
            coords = np.vstack([coords, np.zeros((n_padding, 3), dtype=coords.dtype)])
            padding_row = np.array([[PADDING_ATOMIC_NUMBER, 0]], dtype=atom_data.dtype)
            atom_data = np.vstack([atom_data, np.repeat(padding_row, n_padding, axis=0)])
            symbols += [ATOMIC_SYMBOLS[PADDING_ATOMIC_NUMBER]] * n_padding

        new_coords = coords[idx] @ R.T + t
        new_atom_data = atom_data[idx]
        new_symbols = [symbols[i] for i in idx]

        # Renumber the (1-based) bond atoms to the new atom order
        new_bond_data = molecule.bond_data.copy()
        if new_bond_data.shape[0] > 0:
            inv_idx = np.argsort(idx)
            new_bond_data[:, :2] = inv_idx[new_bond_data[:, :2] - 1] + 1

        return Molecule(
            atom_data=new_atom_data,
            coords=new_coords,
            bond_data=new_bond_data,
            name=molecule.name,
            symbols=new_symbols,
            bond_source=molecule.bond_source,
        )

    def __repr__(self):
        return "RMSDResult(rmsd={:.6f})".format(self.rmsd)


def _make_results(rmsd_vals, maps, tfs, max_records):
    """
    Pack the arrays returned by the low-level wrappers into RMSDResult
    objects: a single RMSDResult (the best) when max_records is None, i.e.
    not given by the caller, or a list of them, best first, otherwise.
    """
    results = [
        RMSDResult(rmsd=rmsd_vals[i], mapping=maps[i], transform=tfs[i])
        for i in range(len(rmsd_vals))
    ]
    if max_records is None:
        return results[0]
    return results


# ---------------------------------------------------------------------------
# Chemfiles helpers
# ---------------------------------------------------------------------------

def _file_format(path):
    """
    Format tag of a file, taken from its extension (the same way chemfiles
    infers the format), recorded as the bond_source of molecules read from
    it.
    """
    return Path(path).suffix.lower().lstrip(".")


def _frame_atom_number(atom):
    """
    Element number of a chemfiles Atom: DUMMY_ATOMIC_NUMBER for a dummy
    atom. chemfiles reports 0 for the dummy symbols "X" and "Du", and also
    (or None) for types it doesn't know, such as "LJ", and uses its own
    numbering beyond Lr; in those cases the type is looked up in the
    library's table. An empty type is a dummy atom: chemfiles leaves the
    type of MOL2 atoms empty when it can neither read their SYBYL type
    (such as Du, or LP) nor guess an element from their name. As in the
    Fortran readers, a type of a symbol followed by digits (e.g. "X1") is
    looked up without the digits. Raises ValueError for anything else.
    """
    elnum = atom.atomic_number
    if elnum and elnum <= _LAST_REAL_ELEMENT:
        return elnum
    key = atom.type.strip()
    if not key:
        return DUMMY_ATOMIC_NUMBER
    try:
        return symbol_to_atomic_number(key)
    except ValueError:
        stripped = key.rstrip(_BT_DIGITS)
        if stripped and stripped != key:
            return symbol_to_atomic_number(stripped)
        raise


def _extract_frame_data(frame):
    """
    Extract atom_data, coords, bond_data and symbols from a chemfiles Frame.

    Atoms are unlabelled. Dummy atoms ("X", "Du", or MOL2 atoms of SYBYL
    type Du, see _frame_atom_number) are kept, in file order and with their
    bonds, with element number DUMMY_ATOMIC_NUMBER and symbol "X" when the
    file gives none. Bond types are the labels of the chemfiles bond orders
    in _CHEMFILES_BOND_LABELS: "1" to "5" for single to quintuple bonds,
    "ar" for aromatic and "am" for amide bonds (the same labels the Fortran
    readers give to these bonds), "dv" for dative bonds and "1" for stereo
    single bonds; bonds without one (chemfiles order Unknown, which includes
    MOL2 du and nc bonds) are of undefined type.
    """
    atom_data = []
    symbols = []

    for atom in frame.atoms:
        elnum = _frame_atom_number(atom)
        atom_data.append((elnum, 0))
        symbol = atom.type.strip()
        if not symbol:
            symbol = ATOMIC_SYMBOLS[DUMMY_ATOMIC_NUMBER]
        symbols.append(symbol)

    if not atom_data:
        raise ValueError("Frame contains no atoms")

    atom_data = np.array(atom_data, dtype=np.int32).reshape(-1, 2)
    coords = np.array(frame.positions, dtype=np.float64).reshape(-1, 3)

    bonds = frame.topology.bonds
    orders = frame.topology.bonds_orders

    bond_data = []
    for (a1, a2), order in zip(bonds, orders):
        code = bond_type_code(_CHEMFILES_BOND_LABELS.get(int(order), ""))
        bond_data.append((int(a1) + 1, int(a2) + 1, code))
    bond_data = np.array(bond_data, dtype=np.int32).reshape(-1, 3)

    return atom_data, coords, bond_data, symbols


def _build_frame(coords, symbols, comment=None, bond_data=None, atomic_numbers=None):
    """
    Build a chemfiles.Frame from coordinates, symbols, and (optionally)
    1-based bond_data (as stored on Molecule), for writing out through
    chemfiles.Trajectory. Atoms whose atomic_numbers entry is
    DUMMY_ATOMIC_NUMBER get the SYBYL type Du, which chemfiles writes as the
    atom type of MOL2 files (other formats ignore it).
    """
    frame = chemfiles.Frame()
    for i, (sym, (x, y, z)) in enumerate(zip(symbols, coords)):
        atom = chemfiles.Atom(sym)
        if atomic_numbers is not None and atomic_numbers[i] == DUMMY_ATOMIC_NUMBER:
            atom["sybyl"] = "Du"
        frame.add_atom(atom, [x, y, z])

    if bond_data is not None:
        for row in bond_data:
            # bond_data atom indices are 1-based; chemfiles is 0-based.
            frame.add_bond(int(row[0]) - 1, int(row[1]) - 1)

    # chemfiles frames have no comment attribute (they reject new
    # attributes with TypeError): the title is the "name" property, which
    # chemfiles writes as the title line of formats that have one
    if comment:
        frame["name"] = str(comment)

    return frame


def _write_frame(path, frame):
    """
    Write a single-frame chemfiles.Frame to path. The output format is
    inferred from the file extension (.xyz, .pdb, .sdf, .mol2, ...), the
    same way chemfiles infers the format when reading.
    """
    with chemfiles.Trajectory(str(path), "w") as trajectory:
        trajectory.write(frame)


def _molecule_from_frame(frame, name, bond_source):
    atom_data, coords, bond_data, symbols = _extract_frame_data(frame)
    return Molecule(
        atom_data=atom_data, coords=coords, bond_data=bond_data,
        name=name, symbols=symbols, bond_source=bond_source,
    )


# ---------------------------------------------------------------------------
# Public frame reader
# ---------------------------------------------------------------------------

def read_frames(path, frames=None):
    """
    Read the frames of a file as Molecule objects: a tuple with the frames
    of the given indices, or a list of all frames if frames is None. Bonds
    are read when the format provides them, with bond type labels (see
    _extract_frame_data), and bond_source is set to the file format. Dummy
    atoms are kept (see "Dummy atoms" in the module documentation).
    """
    stem = Path(path).stem
    source = _file_format(path)
    molecules = []

    with chemfiles.Trajectory(str(path)) as trajectory:
        if frames is not None:
            for idx in frames:
                frame = trajectory.read_step(idx)
                name = "{}_{}".format(stem, idx)
                molecules.append(_molecule_from_frame(frame, name, source))
            return tuple(molecules)

        for idx, frame in enumerate(trajectory):
            name = "{}_{}".format(stem, idx)
            molecules.append(_molecule_from_frame(frame, name, source))
        return molecules


# ---------------------------------------------------------------------------
# Molecule
# ---------------------------------------------------------------------------

class Molecule(object):
    """
    A set of atoms with 3-D coordinates and an optional bond table.

    Use atormsd to compare it as an unstructured cluster (bonds ignored)
    and conformsd to compare it as a conformer (same bond graph required).
    In both, this molecule is the reference: the other molecule is
    aligned and reordered onto it. Dummy atoms are kept but never compared
    (see "Dummy atoms" in the module documentation).
    """

    def __init__(self, atom_data=None, coords=None, bond_data=None, name="molecule",
                 symbols=None, labels=None, bond_source=None):
        """
        Either ``atom_data`` (an (n, 2) array of element numbers and labels)
        or ``symbols`` (element symbols, e.g. ["C", "H", "H", "H"]) must be
        provided; the other is derived. If both are given, ``atom_data`` is
        used for the calculations and ``symbols`` only for output. Element
        numbers are 1 to 104, or DUMMY_ATOMIC_NUMBER (0) for a dummy atom
        (symbol "X" or "Du"), which is kept but never compared.

        bond_data : array of shape (b, 3), optional
            ``[[a1, a2, bond_type], ...]`` with 1-based atom indices; every
            row is a bond. bond_type is a bond type code (see
            bond_type_code), only used with ``use_bond_type=True``.
            Defaults to no bonds. Required by conformsd unless
            connectivity is inferred with ``rebond=True``.

        labels : sequence of int, optional
            Per-atom labels, which restrict matching to atoms with the same
            label when ``use_atom_label=True``. Only used when building
            ``atom_data`` from ``symbols``; defaults to all zero
            (unlabelled).

        bond_source : str, optional
            Informational tag naming where ``bond_data`` came from (the
            file format for molecules read from files). It does not affect
            the comparisons: bond types from any source are compared as
            labels. Defaults to None.
        """
        self._coords = np.asarray(coords, dtype=np.float64)

        if atom_data is None:
            if symbols is None:
                raise ValueError("Either atom_data or symbols must be provided")
            elnums = [symbol_to_atomic_number(s) for s in symbols]
            if labels is None:
                labels = [0] * len(elnums)
            elif len(labels) != len(elnums):
                raise ValueError("labels must have the same length as symbols")
            self._atom_data = np.array(list(zip(elnums, labels)), dtype=np.int32).reshape(-1, 2)
            self._symbols = list(symbols)
        else:
            self._atom_data = np.asarray(atom_data, dtype=np.int32)
            if symbols is None:
                self._symbols = [atomic_number_to_symbol(a[0]) for a in self._atom_data]
            else:
                self._symbols = list(symbols)

        if self._coords.shape[0] != self._atom_data.shape[0]:
            raise ValueError("coords and atom_data/symbols must have the same length")

        if bond_data is not None:
            self._bond_data = np.asarray(bond_data, dtype=np.int32).reshape(-1, 3)
        else:
            self._bond_data = np.empty((0, 3), dtype=np.int32)

        self._name = name
        self._bond_source = bond_source

    # -- constructors -------------------------------------------------------

    @classmethod
    def from_file(cls, path, frame_idx=0):
        """Read a single frame from a file as a Molecule."""
        with chemfiles.Trajectory(str(path)) as trajectory:
            frame = trajectory.read_step(frame_idx)
            return _molecule_from_frame(frame, Path(path).stem, _file_format(path))

    @classmethod
    def from_symbols(cls, symbols, coords, bond_data=None, name="molecule", labels=None,
                     bond_source=None):
        """Build a Molecule directly from element symbols, coordinates, and bonds."""
        return cls(coords=coords, bond_data=bond_data, name=name, symbols=symbols,
                   labels=labels, bond_source=bond_source)

    @classmethod
    def from_numbers(cls, atomic_numbers, coords, bond_data=None, name="molecule", labels=None,
                     bond_source=None):
        """Build a Molecule directly from atomic numbers, coordinates, and bonds."""
        atomic_numbers = list(atomic_numbers)
        if labels is None:
            labels = [0] * len(atomic_numbers)
        elif len(labels) != len(atomic_numbers):
            raise ValueError("labels must have the same length as atomic_numbers")
        atom_data = np.array(list(zip(atomic_numbers, labels)), dtype=np.int32).reshape(-1, 2)
        return cls(atom_data=atom_data, coords=coords, bond_data=bond_data, name=name,
                   bond_source=bond_source)

    # -- properties ---------------------------------------------------------

    @property
    def name(self):
        return self._name

    @property
    def n_atom(self):
        return self._atom_data.shape[0]

    @property
    def n_bond(self):
        return self._bond_data.shape[0]

    @property
    def has_bonds(self):
        return self.n_bond > 0

    @property
    def atom_data(self):
        return self._atom_data

    @property
    def coords(self):
        return self._coords

    @property
    def bond_data(self):
        return self._bond_data

    @property
    def symbols(self):
        return self._symbols

    @property
    def bond_source(self):
        """Where the bonds came from (file format, or None); informational."""
        return self._bond_source

    def __len__(self):
        return self.n_atom

    # -- output -------------------------------------------------------------

    def write(self, path, comment=None):
        """
        Write this molecule, with its bond connectivity, using chemfiles.
        The format is inferred from the file extension (e.g. .xyz, .sdf,
        .mol2, .pdb), as when reading. Bond types are not written. Dummy
        atoms are written with their symbol ("X" or "Du"), and as SYBYL
        type Du in MOL2 files.
        comment, if given, is stored as the "name" property of the
        chemfiles frame, which chemfiles writes as the title of formats
        that have one (e.g. the first line of an SDF or MOL2 record).
        """
        frame = _build_frame(
            self._coords, self._symbols, comment=comment,
            bond_data=self._bond_data if self.has_bonds else None,
            atomic_numbers=self._atom_data[:, 0],
        )
        _write_frame(path, frame)

    # -- comparison helpers -------------------------------------------------

    def _check_other(self, other):
        if not isinstance(other, Molecule):
            raise TypeError("Expected Molecule, got {}".format(type(other).__name__))

    # -- atormsd ------------------------------------------------------------

    def atormsd(
        self,
        other,
        align=False,
        remap=False,
        heavy_only=False,
        mass_weight=False,
        mirror=False,
        use_atom_label=False,
        print_stats=False,
        random=False,
        prune=False,
        prune_tol=None,
        min_freq=10,
        max_trials=10000,
        max_records=None,
    ):
        """
        Compare as unstructured atom clusters; bonds are ignored. This
        molecule (self) is the reference: other is aligned and reordered
        onto it (see RMSDResult.apply_to).

        By default (max_records not given) returns the best solution as a
        single RMSDResult. When max_records is given, returns a list of up to
        max_records RMSDResult, best (lowest RMSD) first, even for
        max_records=1. Records beyond the first are only ever produced when
        both align=True and remap=True; otherwise the list always has
        length 1 regardless of max_records. The list may be shorter than
        max_records if the library did not find that many distinct solutions.

        Dummy atoms are never compared, and with heavy_only=True neither
        are hydrogens, so the two molecules may differ in their numbers of
        these. The smaller one is then padded with padding atoms, and each
        mapping has max(len(self), len(other)) entries (see
        RMSDResult.mapping). The excluded atoms are not part of the RMSD;
        they are paired afterwards by distance.

        prune=True enables pruning with tolerance prune_tol (Å), which is
        then required: two atoms are never paired if their sorted distances
        to the atoms of some atom type differ by more than
        2*sqrt(3)*prune_tol. prune_tol is ignored when prune=False.

        The search over random orientations stops once the best solution
        has been found min_freq times, or after max_trials orientations
        (min_freq, max_trials and max_records must be >= 1).
        random=True seeds it from the clock (otherwise results are
        reproducible), and print_stats=True prints its statistics.
        """

        self._check_other(other)
        if prune and prune_tol is None:
            raise ValueError("prune_tol is required when prune=True")

        rmsd_vals, maps, tfs = _atormsd(
            self._atom_data, self._coords,
            other._atom_data, other._coords,
            align_flag=align,
            remap_flag=remap,
            heavy_flag=heavy_only,
            massweight_flag=mass_weight,
            mirror_flag=mirror,
            useatomlabel_flag=use_atom_label,
            printstats_flag=print_stats,
            random_flag=random,
            prune_flag=prune,
            prune_tol=prune_tol,
            min_freq=min_freq,
            max_trials=max_trials,
            max_records=1 if max_records is None else max_records,
        )
        return _make_results(rmsd_vals, maps, tfs, max_records)

    # -- conformsd ----------------------------------------------------------

    def conformsd(
        self,
        other,
        align=False,
        remap=False,
        heavy_only=False,
        mass_weight=False,
        mirror=False,
        use_atom_label=False,
        rebond=False,
        bond_tol=None,
        use_bond_type=False,
        print_stats=False,
        print_assignment_tree=False,
        random=False,
        min_freq=100,
        max_trials=10000,
        max_frags=1,
        max_records=None,
        keep_stereo=False,
        prune=False,
    ):
        """
        Compare as conformers: atom assignments always respect the bond
        topology, so both molecules must have the same bond graph. This
        molecule (self) is the reference: other is aligned and reordered
        onto it (see RMSDResult.apply_to).

        By default (max_records not given) returns the best solution as a
        single RMSDResult. When max_records is given, returns a list of up to
        max_records RMSDResult, best (lowest RMSD) first, even for
        max_records=1. Records beyond the first are only ever produced when
        both align=True and remap=True; otherwise the list always has
        length 1 regardless of max_records. The list may be shorter than
        max_records if the library did not find that many distinct solutions.

        Dummy atoms are never compared, and with heavy_only=True neither
        are hydrogens, so the two molecules may differ in their numbers of
        these. The smaller one is then padded with padding atoms, and each
        mapping has max(len(self), len(other)) entries (see
        RMSDResult.mapping). The excluded atoms are not part of the RMSD;
        they are paired afterwards, following their compared neighbour where
        bonds are known and by distance otherwise.

        rebond=True infers the connectivity from geometry instead of using
        each molecule's bond table: two atoms are bonded when closer than
        the sum of their covalent radii plus bond_tol (Å), which defaults
        to BOND_TOL_DEFAULT when not given. Dummy atoms are never bonded
        from geometry: their bonds in the bond table are kept. bond_tol is
        ignored when rebond=False.

        max_frags (>= 1, default 1) is the maximum number of molecular
        fragments (connected components of the bond graph of the compared
        atoms, i.e. without the dummy atoms and the heavy_only exclusions)
        allowed in each molecule; a ValueError is raised if either
        molecule has more. An atom without bonds is a fragment of its own,
        so with the default a molecule of two or more compared atoms must
        have bonds connecting all of them.

        use_bond_type=True also uses the bond types to guide atom
        matching. The labels are compared literally, so the same bond must
        be given the same label in both molecules; only keep_stereo reads a
        meaning into "2", "am" and "ax" (see below). Bonds of undefined type
        cannot be compared and raise ValueError. It has no effect with
        rebond=True, since inferred bonds are untyped.

        With align=True, the search strategy is chosen from the assignment
        tree: random orientations when the total number of assignments
        exceeds min_freq times the sum of partial combinations, exhaustive
        enumeration otherwise. The random search stops once the best
        solution has been found min_freq times, or after
        max_trials orientations. min_freq, max_trials and max_records must
        be >= 1. The default min_freq=100 is the value
        validated on the CCD and BIRD benchmarks. random=True seeds the
        search from the clock (otherwise results are reproducible),
        print_stats=True prints its statistics and print_assignment_tree=True prints the
        assignment tree and its combination counts.

        keep_stereo=True keeps the configuration of the stereo elements, as
        needed by double-ended interpolations between the two structures:
        e.g. two hydrogens of a methyl or methylene group are never
        exchanged in a way that the interpolation could only follow through
        a planar geometry. The elements are the sp3 centers (handedness),
        the centers with four to six bonds that are not tetrahedral, fitted
        to ideal shapes (ligand arrangement, e.g. cis/trans), and with
        use_bond_type=True the double bonds (bond types "2" and "am", E/Z),
        cumulenes and bonds of type "ax" (sense of the chiral axis). The
        configuration of each element is read once from the coordinates
        (distorted or nearly planar elements are not constrained), and the
        assignment search prefers mappings that change none, even at a
        higher RMSD. The atoms paired after the search (dummy atoms, and
        hydrogens with heavy_only=True) are kept by a search over the
        symmetries of this molecule.
        With align=True the results are ranked by the number of elements
        changed, then by RMSD. Only used with remap=True.

        prune=True enables branch-and-bound pruning of the assignment search
        at each orientation of the random search. It gives the same
        assignments, possibly faster, also with keep_stereo=True. Unlike
        the prune option of atormsd it has no tolerance.
        """

        self._check_other(other)
        bond_data1 = None if rebond else self._bond_data
        bond_data2 = None if rebond else other._bond_data

        rmsd_vals, maps, tfs = _conformsd(
            self._atom_data, self._coords,
            other._atom_data, other._coords,
            bond_data1=bond_data1,
            bond_data2=bond_data2,
            align_flag=align,
            remap_flag=remap,
            heavy_flag=heavy_only,
            massweight_flag=mass_weight,
            mirror_flag=mirror,
            useatomlabel_flag=use_atom_label,
            usebondtype_flag=use_bond_type,
            keepstereo_flag=keep_stereo,
            prune_flag=prune,
            rebond_flag=rebond,
            bond_tol=bond_tol,
            printstats_flag=print_stats,
            printassigntree_flag=print_assignment_tree,
            random_flag=random,
            min_freq=min_freq,
            max_trials=max_trials,
            max_frags=max_frags,
            max_records=1 if max_records is None else max_records,
        )
        return _make_results(rmsd_vals, maps, tfs, max_records)

    def __repr__(self):
        return "Molecule(name={!r}, n_atom={}, n_bond={})".format(
            self._name, self.n_atom, self.n_bond
        )
