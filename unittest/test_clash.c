#include "utest.h"

#include <md_clash.h>

// The overlap of two carbons at distance d is 2 * r_C - d; the hydrogen bond allowance is taken off acceptor pairs (N/O with
// N/O) and acceptor-donor-hydrogen pairs (N/O with H), not off other pairs such as C-C or C-O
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

UTEST(clash, hbond_allowance_for_acceptors_and_donor_hydrogen) {
    const float cutoff = 0.6f;
    const float a[3] = {0, 0, 0};

    // N-O acceptor pair: overlap 0.9 Å, 0.9 - 0.4 = 0.5 Å, below the cutoff -> no clash
    {
        const md_atomic_number_t z[2] = {8, 7};
        const float rad[2] = {1.50f, 1.625f};
        const float b[3] = {rad[0] + rad[1] - 0.9f, 0, 0};
        EXPECT_EQ(md_clash_find(a, z, rad, 1, b, z + 1, rad + 1, 1, cutoff, 0.4f, NULL, 0), 0);
    }
    // H-O pair (donor hydrogen meeting an acceptor, i.e. a hydrogen bond or salt bridge): the allowance applies -> no clash
    {
        const md_atomic_number_t z[2] = {1, 8};
        const float rad[2] = {1.00f, 1.50f};
        const float b[3] = {rad[0] + rad[1] - 0.9f, 0, 0};
        EXPECT_EQ(md_clash_find(a, z, rad, 1, b, z + 1, rad + 1, 1, cutoff, 0.4f, NULL, 0), 0);
    }
    // C-O pair: the allowance does not apply, so it clashes
    {
        const md_atomic_number_t z[2] = {6, 8};
        const float rad[2] = {1.70f, 1.50f};
        const float b[3] = {rad[0] + rad[1] - 0.9f, 0, 0};
        EXPECT_EQ(md_clash_find(a, z, rad, 1, b, z + 1, rad + 1, 1, cutoff, 0.4f, NULL, 0), 1);
    }
    // H-C pair (hydrogen meeting a non-acceptor): the allowance does not apply, so it clashes
    {
        const md_atomic_number_t z[2] = {1, 6};
        const float rad[2] = {1.00f, 1.88f};
        const float b[3] = {rad[0] + rad[1] - 0.9f, 0, 0};
        EXPECT_EQ(md_clash_find(a, z, rad, 1, b, z + 1, rad + 1, 1, cutoff, 0.4f, NULL, 0), 1);
    }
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


// A brute reference for the accelerated paths: the quadratic radii and clash loops, independent of the library.
static void ref_radii(const float* xyz, const md_atomic_number_t* z, size_t count, float* radius) {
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
    for (size_t i = 0; i < count; ++i) {
        if (z[i] != 6 && z[i] != 8) continue;
        for (size_t j = 0; j < count; ++j) {
            if (i == j) continue;
            const float dx = xyz[3*i+0]-xyz[3*j+0], dy = xyz[3*i+1]-xyz[3*j+1], dz = xyz[3*i+2]-xyz[3*j+2];
            const float d2 = dx*dx+dy*dy+dz*dz;
            if (z[i]==6 && (z[j]==8||z[j]==7) && d2<max_double2) radius[i]=1.70f;
            else if (z[i]==6 && (z[j]==6||z[j]==7) && d2<max_sp2_2) radius[i]=1.70f;
            else if (z[i]==8 && z[j]==6 && d2<max_double2) radius[i]=1.48f;
        }
    }
}

static uint32_t rng_next(uint32_t* s) { *s ^= *s << 13; *s ^= *s >> 17; *s ^= *s << 5; return *s; }
static float rng_f(uint32_t* s, float lo, float hi) { return lo + (hi - lo) * ((float)(rng_next(s) & 0xFFFFFF) / (float)0xFFFFFF); }

// The accelerated radii (count above the threshold) must match the brute reference exactly
UTEST(clash, accelerated_radii_match_brute) {
    enum { N = 900 };
    static float xyz[3*N];
    static md_atomic_number_t z[N];
    static float r_fast[N], r_ref[N];
    uint32_t s = 0x1234567u;
    const md_atomic_number_t elems[4] = {1, 6, 7, 8};
    for (int i = 0; i < N; ++i) {
        xyz[3*i+0] = rng_f(&s, 0, 25);
        xyz[3*i+1] = rng_f(&s, 0, 25);
        xyz[3*i+2] = rng_f(&s, 0, 25);
        z[i] = elems[rng_next(&s) & 3];
    }
    md_clash_radii(xyz, z, N, r_fast);
    ref_radii(xyz, z, N, r_ref);
    for (int i = 0; i < N; ++i) EXPECT_NEAR(r_fast[i], r_ref[i], 1e-5);
}

// The accelerated clash find (product above the threshold) must find the same pairs as the brute double loop
UTEST(clash, accelerated_find_matches_brute) {
    enum { NA = 400, NB = 200 };
    static float xa[3*NA], xb[3*NB];
    static md_atomic_number_t za[NA], zb[NB];
    static float ra[NA], rb[NB];
    uint32_t s = 0x9e3779b9u;
    const md_atomic_number_t elems[4] = {1, 6, 7, 8};
    for (int i = 0; i < NA; ++i) { xa[3*i+0]=rng_f(&s,0,20); xa[3*i+1]=rng_f(&s,0,20); xa[3*i+2]=rng_f(&s,0,20); za[i]=elems[rng_next(&s)&3]; }
    for (int j = 0; j < NB; ++j) { xb[3*j+0]=rng_f(&s,0,20); xb[3*j+1]=rng_f(&s,0,20); xb[3*j+2]=rng_f(&s,0,20); zb[j]=elems[rng_next(&s)&3]; }
    md_clash_radii(xa, za, NA, ra);
    md_clash_radii(xb, zb, NB, rb);

    const size_t fast = md_clash_find(xa, za, ra, NA, xb, zb, rb, NB, 0.6f, 0.4f, NULL, 0);

    size_t brute = 0;
    for (int i = 0; i < NA; ++i) {
        for (int j = 0; j < NB; ++j) {
            const float dx=xa[3*i]-xb[3*j], dy=xa[3*i+1]-xb[3*j+1], dz=xa[3*i+2]-xb[3*j+2];
            const float d2=dx*dx+dy*dy+dz*dz;
            const float radii=ra[i]+rb[j];
            if (d2>=radii*radii) continue;
            float overlap=radii-sqrtf(d2);
            const bool za_no=(za[i]==7||za[i]==8), zb_no=(zb[j]==7||zb[j]==8);
            const bool hbond = (za_no&&zb_no)||(za[i]==1&&zb_no)||(zb[j]==1&&za_no);
            if (hbond) overlap-=0.4f;
            if (overlap<0.6f) continue;
            ++brute;
        }
    }
    EXPECT_EQ(fast, brute);
}
