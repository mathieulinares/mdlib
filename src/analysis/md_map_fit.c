#include "md_map_fit.h"

#include "core/md_allocator.h"
#include "core/md_linalg.h"

#include <math.h>
#include <string.h>

#define MAP_FIT_PI    3.14159265358979323846
#define MAP_FIT_SQRT2 1.41421356237309504880

static bool sample_cell(const md_mrc_t* mrc, const float p[3], int i0[3], float t[3]) {
    const int n[3] = {mrc->num_x, mrc->num_y, mrc->num_z};
    for (int a = 0; a < 3; ++a) {
        if (n[a] < 2 || mrc->axis[a][a] == 0.0f) return false;
        const float f = (p[a] - mrc->origin[a]) / mrc->axis[a][a];
        if (!(f >= 0.0f && f <= (float)(n[a] - 1))) return false;
        int i = (int)floorf(f);
        if (i > n[a] - 2) i = n[a] - 2;
        i0[a] = i;
        t[a] = f - (float)i;
    }
    return true;
}

bool md_map_fit_sample(const md_mrc_t* mrc, const float p[3], float* out) {
    int i[3];
    float t[3];
    if (!sample_cell(mrc, p, i, t)) return false;

    const size_t ny = mrc->num_y, nz = mrc->num_z;
    float v = 0.0f;
    for (int dx = 0; dx < 2; ++dx) {
        for (int dy = 0; dy < 2; ++dy) {
            for (int dz = 0; dz < 2; ++dz) {
                const float w = (dx ? t[0] : 1.0f - t[0]) * (dy ? t[1] : 1.0f - t[1]) * (dz ? t[2] : 1.0f - t[2]);
                const size_t idx = (((size_t)(i[0] + dx)) * ny + (size_t)(i[1] + dy)) * nz + (size_t)(i[2] + dz);
                v += w * mrc->val[idx];
            }
        }
    }
    *out = v;
    return true;
}

double md_map_fit_score_sim(const md_mrc_t* mrc, const float* xyz, const float* weight, size_t count, float resolution,
                            float level, size_t* out_num_points, struct md_allocator_i* alloc) {
    if (out_num_points) *out_num_points = 0;
    if (count == 0 || resolution <= 0.0f) return 0.0;

    const double sigma = resolution / (MAP_FIT_PI * MAP_FIT_SQRT2);
    const double cut   = 5.0 * sigma;
    const double step  = resolution / 3.0;
    const double margin = cut + 3.0 * resolution;
    const double norm  = 1.0 / pow(sigma * sqrt(2.0 * MAP_FIT_PI), 3.0);

    double lo[3], hi[3];
    for (int a = 0; a < 3; ++a) {
        lo[a] = hi[a] = xyz[a];
    }
    for (size_t i = 1; i < count; ++i) {
        for (int a = 0; a < 3; ++a) {
            const double v = xyz[3 * i + a];
            if (v < lo[a]) lo[a] = v;
            if (v > hi[a]) hi[a] = v;
        }
    }
    size_t n[3];
    for (int a = 0; a < 3; ++a) {
        lo[a] -= margin;
        hi[a] += margin;
        n[a] = (size_t)ceil((hi[a] - lo[a]) / step) + 1;
    }

    const size_t total = n[0] * n[1] * n[2];
    float* sim = md_alloc(alloc, total * sizeof(float));
    if (!sim) return 0.0;
    memset(sim, 0, total * sizeof(float));

    for (size_t i = 0; i < count; ++i) {
        const float* p = xyz + 3 * i;
        const double amp = weight[i] * norm;
        long b[3], e[3];
        bool empty = false;
        for (int a = 0; a < 3; ++a) {
            const double f0 = ceil((p[a] - cut - lo[a]) / step);
            const double f1 = floor((p[a] + cut - lo[a]) / step);
            b[a] = f0 < 0.0 ? 0 : (long)f0;
            e[a] = f1 > (double)(n[a] - 1) ? (long)n[a] - 1 : (long)f1;
            if (b[a] > e[a]) empty = true;
        }
        if (empty) continue;

        for (long x = b[0]; x <= e[0]; ++x) {
            const double dx = lo[0] + step * (double)x - p[0];
            for (long y = b[1]; y <= e[1]; ++y) {
                const double dy = lo[1] + step * (double)y - p[1];
                for (long z = b[2]; z <= e[2]; ++z) {
                    const double dz = lo[2] + step * (double)z - p[2];
                    const double d2 = dx * dx + dy * dy + dz * dz;
                    sim[((size_t)x * n[1] + (size_t)y) * n[2] + (size_t)z] += (float)(amp * exp(-d2 / (2.0 * sigma * sigma)));
                }
            }
        }
    }

    double sxr = 0.0, sxx = 0.0, srr = 0.0;
    size_t num = 0;
    for (size_t x = 0; x < n[0]; ++x) {
        for (size_t y = 0; y < n[1]; ++y) {
            for (size_t z = 0; z < n[2]; ++z) {
                const float s = sim[(x * n[1] + y) * n[2] + z];
                if (!(s > level)) continue;
                const float q[3] = {(float)(lo[0] + step * (double)x), (float)(lo[1] + step * (double)y),
                                    (float)(lo[2] + step * (double)z)};
                float r;
                if (!md_map_fit_sample(mrc, q, &r)) continue;
                sxr += (double)s * r;
                sxx += (double)s * s;
                srr += (double)r * r;
                ++num;
            }
        }
    }
    md_free(alloc, sim, total * sizeof(float));

    if (out_num_points) *out_num_points = num;
    if (num == 0 || sxx * srr == 0.0) return 0.0;
    return sxr / sqrt(sxx * srr);
}

// Rigid pose: rotation vector (radians) about the centroid, followed by a translation (Ångström)
typedef struct pose_t {
    double rot[3];
    double trans[3];
} pose_t;

static void pose_matrix(const pose_t* pose, double R[3][3]) {
    const double theta = sqrt(pose->rot[0] * pose->rot[0] + pose->rot[1] * pose->rot[1] + pose->rot[2] * pose->rot[2]);
    memset(R, 0, 9 * sizeof(double));
    R[0][0] = R[1][1] = R[2][2] = 1.0;
    if (theta <= 1e-12) return;

    // Rodrigues' formula
    const double k[3] = {pose->rot[0] / theta, pose->rot[1] / theta, pose->rot[2] / theta};
    const double s = sin(theta), co = 1.0 - cos(theta);
    const double K[3][3] = {{0, -k[2], k[1]}, {k[2], 0, -k[0]}, {-k[1], k[0], 0}};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double kk = 0.0;
            for (int m = 0; m < 3; ++m) kk += K[i][m] * K[m][j];
            R[i][j] += s * K[i][j] + co * kk;
        }
    }
}

static void transform_point(double R[3][3], const float c[3], const double trans[3], const float in[3], float out[3]) {
    const double d[3] = {in[0] - c[0], in[1] - c[1], in[2] - c[2]};
    for (int a = 0; a < 3; ++a) {
        out[a] = (float)(R[a][0] * d[0] + R[a][1] * d[1] + R[a][2] * d[2] + c[a] + trans[a]);
    }
}

static void apply_pose(const float* xyz_in, const float c[3], const pose_t* pose, size_t count, float* xyz_out) {
    double R[3][3];
    pose_matrix(pose, R);
    for (size_t i = 0; i < count; ++i) {
        transform_point(R, c, pose->trans, xyz_in + 3 * i, xyz_out + 3 * i);
    }
}

static double mean_map_value(const md_mrc_t* mrc, const float* xyz_in, const float c[3], const pose_t* pose, size_t count) {
    double R[3][3];
    pose_matrix(pose, R);
    double sum = 0.0;
    size_t num = 0;
    for (size_t i = 0; i < count; ++i) {
        float p[3], v;
        transform_point(R, c, pose->trans, xyz_in + 3 * i, p);
        if (md_map_fit_sample(mrc, p, &v)) {
            sum += v;
            ++num;
        }
    }
    return num ? sum / (double)num : 0.0;
}

double md_map_fit_atoms_in_map(const md_mrc_t* mrc, const float* xyz_in, float* xyz_out, size_t count) {
    if (count == 0) return 0.0;

    float c[3] = {0, 0, 0};
    for (size_t i = 0; i < count; ++i) {
        for (int a = 0; a < 3; ++a) c[a] += xyz_in[3 * i + a];
    }
    for (int a = 0; a < 3; ++a) c[a] /= (float)count;

    // Pattern search over the six rigid-body parameters: translation steps in Å, rotation steps in radians
    pose_t pose = {{0, 0, 0}, {0, 0, 0}};
    double step = 0.5;
    const double min_step = 0.005;
    double best = mean_map_value(mrc, xyz_in, c, &pose, count);

    for (int iter = 0; iter < 1000 && step > min_step; ++iter) {
        bool improved = false;
        for (int k = 0; k < 6; ++k) {
            for (int sgn = -1; sgn <= 1; sgn += 2) {
                pose_t trial = pose;
                if (k < 3) trial.rot[k] += sgn * step * 0.02;
                else       trial.trans[k - 3] += sgn * step;
                const double v = mean_map_value(mrc, xyz_in, c, &trial, count);
                if (v > best) {
                    best = v;
                    pose = trial;
                    improved = true;
                    break;
                }
            }
        }
        if (!improved) step *= 0.5;
    }

    apply_pose(xyz_in, c, &pose, count, xyz_out);
    return best;
}

bool md_map_fit_rigid_transform(const float* from, const float* to, size_t count, float out[12]) {
    if (count == 0) return false;

    double cf[3] = {0, 0, 0}, ct[3] = {0, 0, 0};
    for (size_t i = 0; i < count; ++i) {
        for (int a = 0; a < 3; ++a) {
            cf[a] += from[3 * i + a];
            ct[a] += to[3 * i + a];
        }
    }
    for (int a = 0; a < 3; ++a) {
        cf[a] /= (double)count;
        ct[a] /= (double)count;
    }

    // S = sum of (from - cf) (to - ct)^T, the cross-covariance from which Horn's 4x4 matrix is built
    double s[3][3] = {{0}};
    for (size_t i = 0; i < count; ++i) {
        for (int a = 0; a < 3; ++a) {
            const double pa = from[3 * i + a] - cf[a];
            for (int b = 0; b < 3; ++b) s[a][b] += pa * (to[3 * i + b] - ct[b]);
        }
    }
    const double sxx = s[0][0], sxy = s[0][1], sxz = s[0][2];
    const double syx = s[1][0], syy = s[1][1], syz = s[1][2];
    const double szx = s[2][0], szy = s[2][1], szz = s[2][2];

    double n[16] = {
        sxx + syy + szz, syz - szy,       szx - sxz,       sxy - syx,
        syz - szy,       sxx - syy - szz, sxy + syx,       szx + sxz,
        szx - sxz,       sxy + syx,      -sxx + syy - szz, syz + szy,
        sxy - syx,       szx + sxz,       syz + szy,      -sxx - syy + szz,
    };
    double eigval[4];
    if (!md_linalg_sym_eigen(n, eigval, 4)) return false;

    // The unit quaternion of the largest eigenvalue, which is the last (eigenvalues ascend)
    const double* q = n + 3 * 4;
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    const double r[3][3] = {
        {1 - 2 * (y * y + z * z), 2 * (x * y - w * z),     2 * (x * z + w * y)},
        {2 * (x * y + w * z),     1 - 2 * (x * x + z * z), 2 * (y * z - w * x)},
        {2 * (x * z - w * y),     2 * (y * z + w * x),     1 - 2 * (x * x + y * y)},
    };
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) out[4 * a + b] = (float)r[a][b];
        out[4 * a + 3] = (float)(ct[a] - (r[a][0] * cf[0] + r[a][1] * cf[1] + r[a][2] * cf[2]));
    }
    return true;
}

