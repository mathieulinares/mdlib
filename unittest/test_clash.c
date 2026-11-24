#include "utest.h"

#include <md_clash.h>

// The overlap of two carbons at distance d is 2 * r_C - d, with the hydrogen bond allowance taken off N-O pairs only
UTEST(clash, carbon_overlap_cutoff) {
    const float r = 1.88f;
    const float cutoff = 0.6f;
    const float a[3] = {0, 0, 0};
    const md_atomic_number_t z[1] = {6};
    const float rad[1] = {r};

    // Overlap 0.4 Å: below the cutoff, no clash
    const float far[3] = {2.0f * r - 0.4f, 0, 0};
    EXPECT_EQ(md_clash_find(a, z, rad, 1, far, z, rad, 1, cutoff, 0.4f, NULL, 0), 0);

    // Overlap 0.9 Å: a clash, reported with that overlap
    const float near[3] = {2.0f * r - 0.9f, 0, 0};
    md_clash_pair_t pair = {0};
    EXPECT_EQ(md_clash_find(a, z, rad, 1, near, z, rad, 1, cutoff, 0.4f, &pair, 1), 1);
    EXPECT_EQ(pair.a, 0);
    EXPECT_EQ(pair.b, 0);
    EXPECT_NEAR(pair.overlap, 0.9f, 1e-4);
}

UTEST(clash, hbond_allowance_only_for_nitrogen_oxygen_pairs) {
    const float r = 1.50f + 1.625f;
    const float cutoff = 0.6f;
    const float a[3] = {0, 0, 0};
    const float b[3] = {r - 0.9f, 0, 0};  // overlap 0.9 Å before the allowance

    const md_atomic_number_t no[2] = {8, 7};
    const float rad_no[2] = {1.50f, 1.625f};
    const md_atomic_number_t co[2] = {6, 8};
    const float rad_co[2] = {1.70f, 1.50f};
    // N-O pair: 0.9 - 0.4 = 0.5 Å, below the cutoff
    EXPECT_EQ(md_clash_find(a, no, rad_no, 1, b, no + 1, rad_no + 1, 1, cutoff, 0.4f, NULL, 0), 0);
    // C-O pair: the allowance does not apply, so it clashes
    EXPECT_EQ(md_clash_find(a, co, rad_co, 1, b, co + 1, rad_co + 1, 1, cutoff, 0.4f, NULL, 0), 1);
}

UTEST(clash, carbonyl_and_aromatic_radii) {
    // Carbon C=O: the carbon and the oxygen get the carbonyl radii
    const float carbonyl[6] = {0, 0, 0, 0, 0, 1.23f};
    const md_atomic_number_t z_co[2] = {6, 8};
    float radius[2] = {0, 0};
    md_clash_radii(carbonyl, z_co, 2, radius);
    EXPECT_NEAR(radius[0], 1.70f, 1e-4);
    EXPECT_NEAR(radius[1], 1.48f, 1e-4);

    // Aromatic C-C bond (1.39 Å) is sp2
    const float aromatic[6] = {0, 0, 0, 0, 0, 1.39f};
    const md_atomic_number_t z_cc[2] = {6, 6};
    md_clash_radii(aromatic, z_cc, 2, radius);
    EXPECT_NEAR(radius[0], 1.70f, 1e-4);

    // Carbon with only single bonds (C-C 1.53 Å) is sp3
    const float single[6] = {0, 0, 0, 0, 0, 1.53f};
    md_clash_radii(single, z_cc, 2, radius);
    EXPECT_NEAR(radius[0], 1.88f, 1e-4);
}

UTEST(clash, counts_all_pairs_and_caps_output) {
    const float r = 1.70f;
    const float a[6] = {0, 0, 0, 0, 0, 10};
    const float b[6] = {2.0f * r - 0.9f, 0, 0, 2.0f * r - 0.9f, 0, 10};
    const md_atomic_number_t z[2] = {6, 6};
    const float rad[2] = {r, r};
    md_clash_pair_t pairs[1];
    EXPECT_EQ(md_clash_find(a, z, rad, 2, b, z, rad, 2, 0.6f, 0.4f, pairs, 1), 2);
}

