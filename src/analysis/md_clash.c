#include "md_clash.h"

#include <md_element.h>

#include <math.h>

static bool is_hbond_atom(md_atomic_number_t z) {
    return z == 7 || z == 8;  // N, O
}

static float dist2(const float* p, const float* q) {
    const float dx = p[0] - q[0];
    const float dy = p[1] - q[1];
    const float dz = p[2] - q[2];
    return dx * dx + dy * dy + dz * dz;
}

void md_clash_radii(const float* xyz, const md_atomic_number_t* z, size_t count, float* radius) {
    const float max_double2 = 1.30f * 1.30f;
    const float max_sp2_2 = 1.42f * 1.42f;
    for (size_t i = 0; i < count; ++i) {
        switch (z[i]) {
        case 1: radius[i] = 1.00f; break;
        case 6: radius[i] = 1.88f; break;
        case 7: radius[i] = 1.625f; break;
        case 8: radius[i] = 1.50f; break;
        default: radius[i] = md_atomic_number_vdw_radius(z[i]); break;
        }
    }
    // Carbon double bonded to N or O (C=O, C=N) and aromatic or sp2 carbon bonded to C or N get the sp2 carbon radius.
    // Carbonyl oxygen gets the smaller carbonyl radius. Bonds shorter than 1.42 Å are sp2 bonds (C-C and C-N).
    for (size_t i = 0; i < count; ++i) {
        if (z[i] != 6 && z[i] != 8) continue;
        for (size_t j = 0; j < count; ++j) {
            if (i == j) continue;
            const float d2 = dist2(xyz + 3 * i, xyz + 3 * j);
            if (z[i] == 6 && (z[j] == 8 || z[j] == 7) && d2 < max_double2) radius[i] = 1.70f;
            else if (z[i] == 6 && (z[j] == 6 || z[j] == 7) && d2 < max_sp2_2) radius[i] = 1.70f;
            else if (z[i] == 8 && z[j] == 6 && d2 < max_double2) radius[i] = 1.48f;
        }
    }
}

size_t md_clash_find(const float* xyz_a, const md_atomic_number_t* z_a, const float* radius_a, size_t count_a,
                     const float* xyz_b, const md_atomic_number_t* z_b, const float* radius_b, size_t count_b,
                     float overlap_cutoff, float hbond_allowance, md_clash_pair_t* out, size_t out_cap) {
    size_t num = 0;
    for (size_t i = 0; i < count_a; ++i) {
        const float* pa = xyz_a + 3 * i;
        const float ra = radius_a[i];
        for (size_t j = 0; j < count_b; ++j) {
            const float* pb = xyz_b + 3 * j;
            const float rb = radius_b[j];
            const float radii = ra + rb;

            const float d2 = dist2(pa, pb);
            if (d2 >= radii * radii) continue;

            float overlap = radii - sqrtf(d2);
            const bool hbond = is_hbond_atom(z_a[i]) && is_hbond_atom(z_b[j]);
            if (hbond) overlap -= hbond_allowance;
            if (overlap < overlap_cutoff) continue;

            if (num < out_cap && out) {
                out[num].a = (uint32_t)i;
                out[num].b = (uint32_t)j;
                out[num].overlap = overlap;
            }
            ++num;
        }
    }
    return num;
}
