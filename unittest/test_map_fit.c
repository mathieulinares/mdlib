#include "utest.h"

#include <md_map_fit.h>
#include <core/md_allocator.h>

#include <math.h>
#include <string.h>

#define NX 80
#define NY 80
#define NZ 80
#define STEP 0.5f

// Reference map of Gaussian blobs (sigma 2 Å) centred on the atoms below
static const float blob_pos[4][3] = {{10, 10, 10}, {20, 12, 15}, {14, 24, 18}, {25, 25, 25}};

static md_mrc_t make_blob_map(void) {
    md_mrc_t mrc = {0};
    mrc.num_x = NX; mrc.num_y = NY; mrc.num_z = NZ;
    for (int a = 0; a < 3; ++a) {
        mrc.origin[a] = 0.0f;
        mrc.axis[a][a] = STEP;
    }
    const size_t n = (size_t)NX * NY * NZ;
    mrc.val = md_alloc(md_get_heap_allocator(), n * sizeof(float));
    for (int x = 0; x < NX; ++x) {
        for (int y = 0; y < NY; ++y) {
            for (int z = 0; z < NZ; ++z) {
                const float p[3] = {x * STEP, y * STEP, z * STEP};
                float v = 0.0f;
                for (int b = 0; b < 4; ++b) {
                    const float dx = p[0] - blob_pos[b][0], dy = p[1] - blob_pos[b][1], dz = p[2] - blob_pos[b][2];
                    v += expf(-(dx * dx + dy * dy + dz * dz) / (2.0f * 2.0f * 2.0f));
                }
                mrc.val[((size_t)x * NY + y) * NZ + z] = v;
            }
        }
    }
    return mrc;
}

static void free_map(md_mrc_t* mrc) {
    md_free(md_get_heap_allocator(), mrc->val, (size_t)mrc->num_x * mrc->num_y * mrc->num_z * sizeof(float));
    mrc->val = NULL;
}

static const float model_weight[4] = {6, 6, 6, 6};

UTEST(map_fit, sample_trilinear_and_bounds) {
    md_mrc_t mrc = {0};
    mrc.num_x = 3; mrc.num_y = 3; mrc.num_z = 3;
    mrc.origin[0] = 5.0f; mrc.axis[0][0] = 2.0f;
    mrc.origin[1] = 0.0f; mrc.axis[1][1] = 2.0f;
    mrc.origin[2] = 0.0f; mrc.axis[2][2] = 2.0f;
    mrc.val = md_alloc(md_get_heap_allocator(), 27 * sizeof(float));
    for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) for (int z = 0; z < 3; ++z) {
        mrc.val[(x * 3 + y) * 3 + z] = 10.0f * x + y + 0.1f * z;
    }

    float v = 0.0f;
    const float p[3] = {5.0f + 2.0f * 1.5f, 2.0f * 1.25f, 2.0f * 0.5f};
    ASSERT_TRUE(md_map_fit_sample(&mrc, p, &v));
    EXPECT_NEAR(v, 10.0f * 1.5f + 1.25f + 0.05f, 1e-4);

    const float outside[3] = {4.9f, 0.0f, 0.0f};
    EXPECT_FALSE(md_map_fit_sample(&mrc, outside, &v));
    const float beyond[3] = {5.0f + 2.0f * 2.5f, 0.0f, 0.0f};
    EXPECT_FALSE(md_map_fit_sample(&mrc, beyond, &v));

    md_free(md_get_heap_allocator(), mrc.val, 27 * sizeof(float));
}

UTEST(map_fit, sim_score_prefers_true_pose) {
    md_mrc_t mrc = make_blob_map();
    float xyz[12], shifted[12];
    for (int b = 0; b < 4; ++b) for (int a = 0; a < 3; ++a) xyz[3 * b + a] = blob_pos[b][a];
    for (int i = 0; i < 12; ++i) shifted[i] = xyz[i] + ((i % 3) == 0 ? 2.0f : 0.0f);

    const double s_true = md_map_fit_score_sim(&mrc, xyz, model_weight, 4, 9.0f, 0.0f, NULL, md_get_heap_allocator());
    const double s_off  = md_map_fit_score_sim(&mrc, shifted, model_weight, 4, 9.0f, 0.0f, NULL, md_get_heap_allocator());
    EXPECT_GT(s_true, 0.9);
    EXPECT_LT(s_off, s_true - 0.05);

    free_map(&mrc);
}

UTEST(map_fit, atoms_in_map_recovers_shift) {
    md_mrc_t mrc = make_blob_map();
    float truth[12], start[12], fitted[12];
    for (int b = 0; b < 4; ++b) for (int a = 0; a < 3; ++a) truth[3 * b + a] = blob_pos[b][a];
    const float offset[3] = {1.2f, -0.8f, 0.6f};
    for (int i = 0; i < 12; ++i) start[i] = truth[i] + offset[i % 3];

    md_map_fit_atoms_in_map(&mrc, start, fitted, 4);

    double sq = 0.0;
    for (int i = 0; i < 12; ++i) sq += (fitted[i] - truth[i]) * (fitted[i] - truth[i]);
    EXPECT_LT(sqrt(sq / 4.0), 0.2);

    free_map(&mrc);
}

UTEST(map_fit, rigid_transform_recovers_motion) {
    // A rotation of 0.7 rad about a tilted axis, then a translation: from maps onto to
    const double axis[3] = {1.0, 2.0, 2.0};
    const double len = sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    const double u[3] = {axis[0] / len, axis[1] / len, axis[2] / len};
    const double th = 0.7;
    const double c = cos(th), s = sin(th), t = 1.0 - c;
    const double R[3][3] = {
        {t * u[0] * u[0] + c,        t * u[0] * u[1] - s * u[2], t * u[0] * u[2] + s * u[1]},
        {t * u[0] * u[1] + s * u[2], t * u[1] * u[1] + c,        t * u[1] * u[2] - s * u[0]},
        {t * u[0] * u[2] - s * u[1], t * u[1] * u[2] + s * u[0], t * u[2] * u[2] + c},
    };
    const double tr[3] = {3.0, -4.0, 1.5};

    const float from[12] = {0, 0, 0, 5, 1, -2, -3, 4, 2, 1, -6, 3};
    float to[12];
    for (int i = 0; i < 4; ++i) {
        for (int a = 0; a < 3; ++a) {
            to[3 * i + a] = (float)(R[a][0] * from[3 * i] + R[a][1] * from[3 * i + 1] + R[a][2] * from[3 * i + 2] + tr[a]);
        }
    }

    float m[12];
    EXPECT_TRUE(md_map_fit_rigid_transform(from, to, 4, m));
    for (int i = 0; i < 4; ++i) {
        for (int a = 0; a < 3; ++a) {
            const float p = m[4 * a] * from[3 * i] + m[4 * a + 1] * from[3 * i + 1] + m[4 * a + 2] * from[3 * i + 2] + m[4 * a + 3];
            EXPECT_NEAR(p, to[3 * i + a], 1e-3);
        }
    }
}
