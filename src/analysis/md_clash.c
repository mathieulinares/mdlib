#include "md_clash.h"

#include <md_element.h>
#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_spatial_acc.h>

#include <math.h>

// Above these sizes the spatial-acceleration paths are used instead of the quadratic loops. Below them the simple loops
// run, which keeps small inputs (and the unit tests) on an exact, dependency-free path.
#define MD_CLASH_RADII_ACCEL_MIN 256
#define MD_CLASH_FIND_ACCEL_MIN  4096

static bool is_hbond_atom(md_atomic_number_t z) {
    return z == 7 || z == 8;  // N, O
}

// A pair is treated as a potential hydrogen bond, and so given the hbond allowance, when a hydrogen-bond acceptor (N or O)
// meets either another acceptor (N/O) or a hydrogen. The hydrogen is the donor hydrogen of an all-atom model: in an
// H-bond or salt bridge it sits at ~1.6-2.0 Å from the acceptor, which without the allowance reads as a steric clash.
// Covering it here keeps hydrogen bonds and salt bridges from being reported as clashes, as ChimeraX's criterion does.
static bool is_hbond_pair(md_atomic_number_t z0, md_atomic_number_t z1) {
    return (is_hbond_atom(z0) && is_hbond_atom(z1)) ||
           (z0 == 1 && is_hbond_atom(z1)) ||
           (z1 == 1 && is_hbond_atom(z0));
}

static float dist2(const float* p, const float* q) {
    const float dx = p[0] - q[0];
    const float dy = p[1] - q[1];
    const float dz = p[2] - q[2];
    return dx * dx + dy * dy + dz * dz;
}

// Upgrades radius[i] for an sp2 carbon or carbonyl oxygen i, given a neighbour j within bonding distance.
static inline void clash_radii_apply(float* radius, const md_atomic_number_t* z, md_atomic_number_t zi, uint32_t i, uint32_t j, float d2) {
    const float max_double2 = 1.30f * 1.30f;
    const float max_sp2_2 = 1.42f * 1.42f;
    const md_atomic_number_t zj = z[j];
    if (zi == 6 && (zj == 8 || zj == 7) && d2 < max_double2) radius[i] = 1.70f;
    else if (zi == 6 && (zj == 6 || zj == 7) && d2 < max_sp2_2) radius[i] = 1.70f;
    else if (zi == 8 && zj == 6 && d2 < max_double2) radius[i] = 1.48f;
}

typedef struct {
    const md_atomic_number_t* z;
    float* radius;
} clash_radii_ctx_t;

static void clash_radii_pair_cb(const uint32_t* i_idx, const uint32_t* j_idx, const float* ij_dist2, size_t num_pairs, void* user_param) {
    clash_radii_ctx_t* c = (clash_radii_ctx_t*)user_param;
    for (size_t k = 0; k < num_pairs; ++k) {
        const uint32_t i = i_idx[k];
        const uint32_t j = j_idx[k];
        const float d2 = ij_dist2[k];
        const md_atomic_number_t zi = c->z[i];
        const md_atomic_number_t zj = c->z[j];
        if (zi == 6 || zi == 8) clash_radii_apply(c->radius, c->z, zi, i, j, d2);
        if (zj == 6 || zj == 8) clash_radii_apply(c->radius, c->z, zj, j, i, d2);
    }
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
    if (count >= MD_CLASH_RADII_ACCEL_MIN) {
        // All bonding neighbours lie within 1.42 Å, so a spatial query at 1.5 Å visits every pair that can upgrade a radius
        md_allocator_i* temp_alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_spatial_acc_t sa = { .alloc = temp_alloc };
        const md_spatial_acc_desc_t desc = { .xyz = xyz, .stride = 0, .count = count, .cutoff = 1.5 };
        md_spatial_acc_init(&sa, &desc);
        clash_radii_ctx_t ctx = { .z = z, .radius = radius };
        md_spatial_acc_for_each_internal_pair_within_cutoff(&sa, 1.5, clash_radii_pair_cb, &ctx);
        md_vm_arena_destroy(temp_alloc);
        return;
    }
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

// The context for the accelerated clash query. Group a is the internal structure (reported as j), group b is external (reported as i).
typedef struct {
    const md_atomic_number_t* z_a;
    const float* radius_a;
    const md_atomic_number_t* z_b;
    const float* radius_b;
    float overlap_cutoff;
    float hbond_allowance;
    md_clash_pair_t* out;
    size_t out_cap;
    size_t num;
} clash_find_ctx_t;

static void clash_find_pair_cb(const uint32_t* i_idx, const uint32_t* j_idx, const float* ij_dist2, size_t num_pairs, void* user_param) {
    clash_find_ctx_t* c = (clash_find_ctx_t*)user_param;
    for (size_t k = 0; k < num_pairs; ++k) {
        const uint32_t b = i_idx[k];    // external = group b
        const uint32_t a = j_idx[k];    // internal = group a
        const float radii = c->radius_a[a] + c->radius_b[b];
        const float d2 = ij_dist2[k];
        if (d2 >= radii * radii) continue;
        float overlap = radii - sqrtf(d2);
        if (is_hbond_pair(c->z_a[a], c->z_b[b])) overlap -= c->hbond_allowance;
        if (overlap < c->overlap_cutoff) continue;
        if (c->num < c->out_cap && c->out) {
            c->out[c->num].a = a;
            c->out[c->num].b = b;
            c->out[c->num].overlap = overlap;
        }
        ++c->num;
    }
}

size_t md_clash_find(const float* xyz_a, const md_atomic_number_t* z_a, const float* radius_a, size_t count_a,
                     const float* xyz_b, const md_atomic_number_t* z_b, const float* radius_b, size_t count_b,
                     float overlap_cutoff, float hbond_allowance, md_clash_pair_t* out, size_t out_cap) {
    if (count_a == 0 || count_b == 0) return 0;

    if ((uint64_t)count_a * (uint64_t)count_b >= MD_CLASH_FIND_ACCEL_MIN) {
        // A clash needs the atoms within the sum of their radii, so the query cutoff is the largest such sum
        float max_ra = 0.0f, max_rb = 0.0f;
        for (size_t i = 0; i < count_a; ++i) if (radius_a[i] > max_ra) max_ra = radius_a[i];
        for (size_t j = 0; j < count_b; ++j) if (radius_b[j] > max_rb) max_rb = radius_b[j];
        const double cutoff = (double)(max_ra + max_rb) + 1e-3;

        md_allocator_i* temp_alloc = md_vm_arena_create(MD_GIGABYTES(1));
        md_spatial_acc_t sa = { .alloc = temp_alloc };
        const md_spatial_acc_desc_t desc = { .xyz = xyz_a, .stride = 0, .count = count_a, .cutoff = cutoff };
        md_spatial_acc_init(&sa, &desc);
        clash_find_ctx_t ctx = {
            .z_a = z_a, .radius_a = radius_a, .z_b = z_b, .radius_b = radius_b,
            .overlap_cutoff = overlap_cutoff, .hbond_allowance = hbond_allowance,
            .out = out, .out_cap = out_cap, .num = 0,
        };
        md_spatial_acc_for_each_external_vs_internal_pair_within_cutoff(&sa, xyz_b, 0, NULL, count_b, cutoff, clash_find_pair_cb, &ctx, MD_SPATIAL_ACC_FLAG_NONE);
        md_vm_arena_destroy(temp_alloc);
        return ctx.num;
    }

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
            const bool hbond = is_hbond_pair(z_a[i], z_b[j]);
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
