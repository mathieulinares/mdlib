#pragma once

// Steric clashes between two groups of atoms, as ChimeraX clashes: two atoms clash when their van der Waals spheres overlap
// by at least the overlap cutoff.

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include <md_types.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct md_clash_pair_t {
    uint32_t a;         // index into the first group
    uint32_t b;         // index into the second group
    float overlap;      // van der Waals overlap (Å), after the hydrogen bond allowance
} md_clash_pair_t;

// Writes the clash radius (Å) of each atom to radius (count entries). Radii follow the ChimeraX atom types: sp3 carbon 1.88,
// sp2 carbon (double bonded or aromatic) 1.70, N 1.625, O 1.48 (double bonded to C) or 1.50, H 1.00, other elements from md_element.
void md_clash_radii(const float* xyz, const md_atomic_number_t* z, size_t count, float* radius);

// Finds the clashing pairs between group a and group b (positions in Å, atomic numbers z, radii from md_clash_radii).
// The overlap of a pair is the sum of the radii minus the distance. A pair that may be a hydrogen bond gets hbond_allowance (Å)
// taken off its overlap: an N/O acceptor meeting another N/O acceptor, or meeting a hydrogen (the donor hydrogen of an
// all-atom model), so hydrogen bonds and salt bridges are not reported as clashes. A pair clashes when its overlap is at least
// overlap_cutoff (Å). Writes up to out_cap pairs to out (out may be null when out_cap is 0). Returns the number of clashing pairs.
size_t md_clash_find(const float* xyz_a, const md_atomic_number_t* z_a, const float* radius_a, size_t count_a,
                     const float* xyz_b, const md_atomic_number_t* z_b, const float* radius_b, size_t count_b,
                     float overlap_cutoff, float hbond_allowance, md_clash_pair_t* out, size_t out_cap);


#ifdef __cplusplus
}
#endif
