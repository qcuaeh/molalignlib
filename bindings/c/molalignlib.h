#ifndef MOLALIGNLIB_H
#define MOLALIGNLIB_H

#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Error codes returned by the molalignlib_* functions
 * through their error_code argument.
 *
 * Hand-maintained mirror of the Fortran error_codes module
 * (error_codes.f90): keep the values of both in sync.
 */
enum molalignlib_error_code {
    /* No error. */
    MOLALIGNLIB_SUCCESS                        = 0,
    /* Different atom counts or compositions. */
    MOLALIGNLIB_ERROR_NOT_ISOMERS              = 1,
    /* Atom types differ in input order. */
    MOLALIGNLIB_ERROR_ATOM_TYPE_MISMATCH       = 2,
    /* More molecular fragments than max_frags. */
    MOLALIGNLIB_ERROR_TOO_MANY_FRAGMENTS       = 3,
    /* Bonds differ in input order. */
    MOLALIGNLIB_ERROR_BOND_MISMATCH            = 4,
    /* Same composition but non-isomorphic bond graphs. */
    MOLALIGNLIB_ERROR_NOT_CONFORMERS           = 5,
    /* No valid assignment under the pruning constraints. */
    MOLALIGNLIB_ERROR_ASSIGNMENT_FAILED = 6,
    /* Atomic number outside the element tables. */
    MOLALIGNLIB_ERROR_INVALID_ATOMIC_NUMBER    = 7,
    /* Count parameter less than 1. */
    MOLALIGNLIB_ERROR_INVALID_BOUND            = 8,
    /* Bond type code that is not the code of any bond type label. */
    MOLALIGNLIB_ERROR_INVALID_BOND_TYPE        = 9,
    /* Bond of undefined type (code 1446) while bond types are used. */
    MOLALIGNLIB_ERROR_UNDEFINED_BOND_TYPE      = 10,
    /* Options that cannot be used together. No longer returned
     * (keepstereo_flag and prune_flag can now be combined); kept so that
     * the other values do not change. */
    MOLALIGNLIB_ERROR_INCOMPATIBLE_OPTIONS     = 11,
    /* A molecule has no atom left to compare (only dummy atoms, or only
     * hydrogen and dummy atoms with heavy_flag). */
    MOLALIGNLIB_ERROR_NO_COMPARED_ATOMS        = 12
};

/**
 * Bond types.
 *
 * A bond type is a label, a short case-insensitive string, passed to the
 * library as an integer code. Labels are compared literally: two bonds
 * match only when their labels are the same string ("3/2", "1.5" and "6/4"
 * are three different types). The one exception is keepstereo_flag with
 * usebondtype_flag, which reads three labels to find stereo elements:
 * "2" (double bond), "am" (amide C-N bond, read as a double bond) and "ax"
 * (single bond with hindered rotation, a chiral axis; no file format has a
 * type for it, so the input must use this label). A label has one of
 * three forms:
 *
 *   d    a digit 1-9                         code d (1..9)
 *   ab   a letter, then a letter or a digit  code 10 + 36*a + b
 *   nsd  a digit, a separator, a digit       code 946 + 100*s + 10*n + d
 *
 * with a = 0..25 for a..z, b = 0..35 for 0..9, a..z, n, d = 0..9, and
 * s = 0..4 for the separators / : - . , (in this order), so valid codes
 * are 1..1445. Every entry of bond_data is a bond. The type is only used
 * with usebondtype_flag=true, and every compared bond must then have a
 * valid code; without it the type is ignored and any value is accepted.
 *
 * Code 1446 is not the code of any label: it marks a bond of undefined
 * type, such as a bond perceived from geometry. It is the only code that
 * is not compared literally: an undefined type cannot be compared, so with
 * usebondtype_flag=true it gives MOLALIGNLIB_ERROR_UNDEFINED_BOND_TYPE.
 */

/**
 * Dummy atoms.
 *
 * An atom with element number 0 is a dummy atom (symbol X, or Du), such as
 * a lone pair or a centroid. Dummy atoms are kept in the output but never
 * compared: like the hydrogens with heavy_flag=true, they take no part in
 * the search, the RMSD, the superposition, the atom types, the bond graphs
 * or the fragment counts, and are paired afterwards: bonded to the image of
 * one of their compared neighbours first (molalignlib_atormsd takes no
 * bonds, so only this step is skipped), then by distance, so they follow
 * the alignment. Their numbers may differ between the two molecules; the
 * molecule with fewer atoms is then padded with padding atoms, which are
 * dummy atoms too (see mapping_list). Bonds to dummy atoms are never
 * perceived from geometry: with rebond_flag=true those given in bond_data
 * are kept.
 */

/**
 * Calculate the RMSD between two atom clusters (no bond topology), optionally
 * returning several ranked candidate solutions instead of just the best one.
 * With alignment and remapping, random orientations are each refined by
 * alternating atom assignment (within atom types) and superposition, and the
 * distinct local minima are ranked.
 *
 * Molecule data is passed as flat arrays; the library performs no file I/O.
 *
 * @param n_atom1      Number of atoms in molecule 1
 * @param atom_data1    Packed atom data, length n_atom1*2:
 *                       [elnum0, label0, elnum1, label1, ...]
 *                       elnum is the atomic number, 1 to 104 (104 =
 *                       Lennard-Jones "LJ"), or 0 for a dummy atom, which
 *                       is kept but not compared (see "Dummy atoms").
 *                       label = 0 means unlabelled; labels only matter
 *                       with useatomlabel_flag=true.
 * @param coords1       Coordinates, row-major [x0,y0,z0,...], length n_atom1*3
 * @param n_atom2      Number of atoms in molecule 2
 * @param atom_data2    Packed atom data, length n_atom2*2 (same layout)
 * @param coords2       Coordinates, row-major [x0,y0,z0,...], length n_atom2*3
 *
 * @param align_flag    Optimally rotate and translate molecule 2 onto molecule 1
 * @param remap_flag    Find the atom permutation that minimises the RMSD
 *                      (otherwise the input order is kept)
 * @param heavy_flag    Exclude hydrogen atoms from the RMSD (dummy atoms
 *                      are always excluded)
 * @param massweight_flag     Weight atoms by their atomic masses
 * @param mirror_flag   Mirror second molecule (reflect it on the yz plane,
 *                      x -> -x) before comparing; transform_list includes
 *                      the reflection
 * @param useatomlabel_flag Only match atoms with the same label
 * @param printstats_flag   Print optimisation statistics to stdout
 * @param random_flag   Seed the random number generator from the clock
 *                      (otherwise results are reproducible)
 * @param prune_flag    Enable distance-based pruning of atom pairs
 * @param prune_tol     Pruning tolerance (Angstrom): two atoms are never
 *                      paired if their sorted distances to the atoms of some
 *                      atom type differ by more than 2*sqrt(3)*prune_tol.
 *                      Required (no default) when prune_flag=true;
 *                      unused otherwise.
 * @param min_freq     Stop the random search once the best solution has
 *                      been found this many times (>=1)
 * @param max_trials    Maximum number of random orientations (>=1)
 *
 * @param max_records     Maximum number of ranked candidate solutions to
 *                       return (>=1). Multiple records are only ever
 *                       produced when both align_flag and remap_flag are
 *                       true; otherwise exactly one record is written
 *                       regardless of this value (see n_record).
 *
 * @param rmsd_list     [out] RMSD of each returned record, length max_records.
 *                            Only the first *n_record entries are valid.
 * @param mapping_list [out] Flattened, 0-based atom permutations, length
 *                            max_records*n_padding, where
 *                            n_padding = max(n_atom1, n_atom2). Record i (0-based)
 *                            occupies mapping_list[i*n_padding .. i*n_padding + n_padding - 1]
 *                            and is a permutation of 0..n_padding-1: entry j is
 *                            the atom of cluster 2 placed on line j of
 *                            cluster 1. The smaller cluster is padded with
 *                            padding atoms appended after its real atoms, so
 *                            values >= n_atom2 denote padding atoms of
 *                            cluster 2, and entries j >= n_atom1 hold the
 *                            extra atoms of cluster 2. The sizes differ
 *                            when the clusters have different numbers of
 *                            dummy atoms, or of hydrogens with
 *                            heavy_flag=true. Padding atoms are dummy atoms
 *                            at placeholder coordinates.
 *                            Caller allocates >= max_records*n_padding.
 * @param transform_list [out] Flattened row-major 4x4 homogeneous transforms,
 *                            length max_records*16. Record i occupies
 *                            transform_list[i*16 .. i*16 + 15]. Maps
 *                            the input molecule-2 coords to the molecule-1
 *                            frame: p_out = R*p_in + t. With mirror_flag=true,
 *                            R includes the reflection (det R = -1). With
 *                            align_flag=false, R is the identity, or just the
 *                            reflection when mirror_flag=true, and t = 0.
 *                            Caller allocates >= max_records*16.
 * @param n_record   [out] Actual number of records written (<= max_records)
 * @param error_code    [out] A value from enum molalignlib_error_code
 *                            (above): MOLALIGNLIB_SUCCESS,
 *                            MOLALIGNLIB_ERROR_INVALID_BOUND (min_freq,
 *                            max_trials or max_records less than 1),
 *                            MOLALIGNLIB_ERROR_INVALID_ATOMIC_NUMBER,
 *                            MOLALIGNLIB_ERROR_NO_COMPARED_ATOMS,
 *                            MOLALIGNLIB_ERROR_NOT_ISOMERS,
 *                            MOLALIGNLIB_ERROR_ATOM_TYPE_MISMATCH (only when
 *                            remap_flag=false), or
 *                            MOLALIGNLIB_ERROR_ASSIGNMENT_FAILED (only when
 *                            remap_flag=true).
 */
void molalignlib_atormsd(
    int n_atom1, const int *atom_data1, const double *coords1,
    int n_atom2, const int *atom_data2, const double *coords2,
    bool align_flag, bool remap_flag, bool heavy_flag, bool massweight_flag,
    bool mirror_flag, bool useatomlabel_flag,
    bool printstats_flag, bool random_flag,
    bool prune_flag, double prune_tol, int min_freq, int max_trials,
    int max_records,
    double *rmsd_list, int *mapping_list,
    double *transform_list, int *n_record, int *error_code);

/**
 * Calculate the symmetry-corrected RMSD between two molecular conformers,
 * optionally returning several ranked candidate solutions instead of just
 * the best one. Atom assignments always respect the bond topology: they are
 * searched over the assignment tree of the Hierarchical Neighborhood of Atoms
 * (HNA) partition (J. Chem. Theory Comput., doi:10.1021/acs.jctc.6c00545).
 * With alignment, the strategy is chosen from the shape of that tree:
 * stochastic orientation sampling, or exhaustive enumeration when the number
 * of complete assignments is small.
 *
 * Molecule data is passed as flat arrays; the library performs no file I/O.
 *
 * @param n_atom1      Number of atoms in molecule 1
 * @param atom_data1    Packed atom data, length n_atom1*2:
 *                       [elnum0, label0, elnum1, label1, ...]
 *                       elnum is the atomic number, 1 to 104 (104 =
 *                       Lennard-Jones "LJ"), or 0 for a dummy atom, which
 *                       is kept but not compared (see "Dummy atoms").
 *                       label = 0 means unlabelled; labels only matter
 *                       with useatomlabel_flag=true.
 * @param coords1       Coordinates, row-major [x0,y0,z0,...], length n_atom1*3
 * @param n_bond1      Number of bonds in molecule 1 (may be 0 when rebond_flag=true)
 * @param bond_data1    Flat bond array [a1,a2,type,...], 1-based, length n_bond1*3.
 *                      Every entry is a bond. type is a bond type code (see
 *                      "Bond types" above). It is only used when
 *                      usebondtype_flag=true, and then the labels are
 *                      compared literally (only keepstereo_flag reads a
 *                      meaning into "2", "am" and "ax"); otherwise any
 *                      value is accepted.
 * @param n_atom2      Number of atoms in molecule 2
 * @param atom_data2    Packed atom data, length n_atom2*2 (same layout)
 * @param coords2       Coordinates, row-major [x0,y0,z0,...], length n_atom2*3
 * @param n_bond2      Number of bonds in molecule 2 (may be 0 when rebond_flag=true)
 * @param bond_data2    Flat bond array [a1,a2,type,...], 1-based, length n_bond2*3
 *
 * @param align_flag    Optimally rotate and translate molecule 2 onto molecule 1
 * @param remap_flag    Find the atom permutation that minimises the RMSD
 *                      (otherwise the input order is kept)
 * @param heavy_flag    Exclude hydrogen atoms from the RMSD (dummy atoms
 *                      are always excluded)
 * @param massweight_flag     Weight atoms by their atomic masses
 * @param mirror_flag   Mirror second molecule (reflect it on the yz plane,
 *                      x -> -x) before comparing; transform_list includes
 *                      the reflection
 * @param useatomlabel_flag Only match atoms with the same label
 * @param rebond_flag   Derive connectivity from geometry, not bond table;
 *                      the bonds of dummy atoms are kept from the table
 * @param bond_tol      Bond detection tolerance (Angstrom): atoms are bonded
 *                      when closer than the sum of their covalent radii plus
 *                      bond_tol. The command-line programs use 0.4 unless
 *                      -bondtol is given. Only used when rebond_flag=true.
 * @param usebondtype_flag Use bond types to guide atom matching: bonds of
 *                      different type are distinguished in the HNA
 *                      partition. Labels are compared literally, so both
 *                      molecules must give the same bond the same label;
 *                      only keepstereo_flag reads a meaning into some of
 *                      them ("2", "am" and "ax", see keepstereo_flag). Bonds with different labels
 *                      do not match, which yields
 *                      MOLALIGNLIB_ERROR_NOT_CONFORMERS, or
 *                      MOLALIGNLIB_ERROR_BOND_MISMATCH when remap_flag=false.
 *                      Every compared bond must have a valid code
 *                      (otherwise MOLALIGNLIB_ERROR_INVALID_BOND_TYPE, or
 *                      MOLALIGNLIB_ERROR_UNDEFINED_BOND_TYPE for a bond of
 *                      undefined type).
 *                      Ignored when rebond_flag=true.
 * @param keepstereo_flag Keep the configuration of the stereo elements, as
 *                      needed by double-ended interpolations between the
 *                      structures: the assignment search prefers mappings
 *                      that change none, e.g. that never exchange two
 *                      hydrogens of a methyl or methylene group in a way
 *                      that the interpolation could only follow through a
 *                      planar geometry. The elements are the sp3 centers
 *                      (handedness), the centers with four to six bonds
 *                      that are not tetrahedral, fitted to ideal shapes
 *                      (ligand arrangement, e.g. cis/trans or fac/mer), and,
 *                      with usebondtype_flag, the double bonds (types "2"
 *                      and "am", E/Z), cumulenes and single bonds of type
 *                      "ax" (sense of the chiral axis). The configuration of
 *                      each element is read once from the coordinates;
 *                      distorted or nearly planar elements are not
 *                      constrained. The atoms paired after the search
 *                      (dummy atoms, and hydrogens with heavy_flag) are
 *                      kept by a search over the symmetries of molecule 1.
 *                      With align_flag the records are ranked by the number
 *                      of elements changed, then by RMSD. Only used with
 *                      remap_flag. Can be combined with prune_flag.
 * @param prune_flag    Branch-and-bound pruning of the assignment search
 *                      at each orientation of the random search: subtrees
 *                      that cannot beat the best assignment found so far
 *                      are skipped. The assignments are the same; only
 *                      the speed differs. Off in the command-line programs
 *                      unless -prune is given. Unrelated to the
 *                      tolerance-based prune_flag of
 *                      molalignlib_atormsd.
 * @param printstats_flag   Print optimisation statistics to stdout
 * @param printassigntree_flag Print the assignment tree and its combination
 *                      counts to stdout
 * @param random_flag   Seed the random number generator from the clock
 *                      (otherwise results are reproducible)
 * @param min_freq     Stop the random orientation search once the best
 *                      solution has been found this many times;
 *                      also the threshold on the ratio of total to partial
 *                      assignment combinations above which that search is
 *                      used instead of exhaustive enumeration. 100 is the
 *                      value validated on the CCD and BIRD benchmarks.
 *                      Must be >=1.
 * @param max_trials    Maximum number of random orientations (>=1)
 * @param max_frags     Maximum number of molecular fragments (connected
 *                      components of the bond graph of the compared atoms,
 *                      i.e. after heavy_flag exclusions) allowed in each
 *                      molecule (>=1; 1 is the usual choice). An atom
 *                      without bonds is a fragment of its own. Exceeding it
 *                      yields MOLALIGNLIB_ERROR_TOO_MANY_FRAGMENTS.
 *
 * @param max_records     Maximum number of ranked candidate solutions to
 *                       return (>=1). Multiple records are only ever
 *                       produced when both align_flag and remap_flag are
 *                       true; otherwise exactly one record is written
 *                       regardless of this value (see n_record).
 *
 * @param rmsd_list     [out] RMSD of each returned record, length max_records.
 *                            Only the first *n_record entries are valid.
 * @param mapping_list [out] Flattened, 0-based atom permutations, length
 *                            max_records*n_padding, where
 *                            n_padding = max(n_atom1, n_atom2). Record i (0-based)
 *                            occupies mapping_list[i*n_padding .. i*n_padding + n_padding - 1]
 *                            and is a permutation of 0..n_padding-1: entry j is
 *                            the atom of molecule 2 placed on line j of
 *                            molecule 1. The smaller molecule is padded with
 *                            padding atoms appended after its real atoms, so
 *                            values >= n_atom2 denote padding atoms of
 *                            molecule 2, and entries j >= n_atom1 hold the
 *                            extra atoms of molecule 2. The sizes differ
 *                            when the molecules have different numbers of
 *                            dummy atoms, or of hydrogens with
 *                            heavy_flag=true. Padding atoms are dummy atoms
 *                            at placeholder coordinates.
 *                            Caller allocates >= max_records*n_padding.
 * @param transform_list [out] Flattened row-major 4x4 homogeneous transforms,
 *                            length max_records*16. Record i occupies
 *                            transform_list[i*16 .. i*16 + 15]. Maps
 *                            the input molecule-2 coords to the molecule-1
 *                            frame: p_out = R*p_in + t. With mirror_flag=true,
 *                            R includes the reflection (det R = -1). With
 *                            align_flag=false, R is the identity, or just the
 *                            reflection when mirror_flag=true, and t = 0.
 *                            Caller allocates >= max_records*16.
 * @param n_record   [out] Actual number of records written (<= max_records)
 * @param error_code    [out] A value from enum molalignlib_error_code
 *                            (above): MOLALIGNLIB_SUCCESS,
 *                            MOLALIGNLIB_ERROR_INVALID_BOUND (min_freq,
 *                            max_trials, max_frags or max_records less
 *                            than 1),
 *                            MOLALIGNLIB_ERROR_INVALID_ATOMIC_NUMBER,
 *                            MOLALIGNLIB_ERROR_NO_COMPARED_ATOMS,
 *                            MOLALIGNLIB_ERROR_NOT_ISOMERS,
 *                            MOLALIGNLIB_ERROR_INVALID_BOND_TYPE or
 *                            MOLALIGNLIB_ERROR_UNDEFINED_BOND_TYPE (both only
 *                            when usebondtype_flag=true),
 *                            MOLALIGNLIB_ERROR_TOO_MANY_FRAGMENTS,
 *                            MOLALIGNLIB_ERROR_ATOM_TYPE_MISMATCH or
 *                            MOLALIGNLIB_ERROR_BOND_MISMATCH (both only when
 *                            remap_flag=false), or
 *                            MOLALIGNLIB_ERROR_NOT_CONFORMERS (only when
 *                            remap_flag=true).
 */
void molalignlib_conformsd(
    int n_atom1, const int *atom_data1, const double *coords1,
    int n_bond1, const int *bond_data1,
    int n_atom2, const int *atom_data2, const double *coords2,
    int n_bond2, const int *bond_data2,
    bool align_flag, bool remap_flag, bool heavy_flag, bool massweight_flag,
    bool mirror_flag, bool useatomlabel_flag, bool rebond_flag, double bond_tol,
    bool usebondtype_flag, bool keepstereo_flag, bool prune_flag,
    bool printstats_flag, bool printassigntree_flag, bool random_flag,
    int min_freq, int max_trials, int max_frags,
    int max_records,
    double *rmsd_list, int *mapping_list,
    double *transform_list, int *n_record, int *error_code);

#ifdef __cplusplus
}
#endif

#endif /* MOLALIGNLIB_H */
