#include <md_mrc.h>

#include "core/md_allocator.h"
#include "core/md_array.h"
#include "core/md_file.h"
#include "core/md_log.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

#define MRC_HEADER_SIZE 1024
#define MRC_MACHST_BIG  0x11  // Machine stamp of a big endian file, little endian is 0x44

typedef struct mrc_header_t {
    int32_t dim[3];     // NC, NR, NS: number of columns, rows and sections as stored in the file
    int32_t mode;
    int32_t start[3];   // NCSTART, NRSTART, NSSTART
    int32_t sample[3];  // NX, NY, NZ: sampling along the x, y and z axes
    float   cell[3];    // CELLA: cell edge lengths along x, y and z, in Ångström
    float   angle[3];   // CELLB: cell angles
    int32_t map[3];     // MAPC, MAPR, MAPS: the axis (1 = x, 2 = y, 3 = z) each file dimension holds
    int32_t symbt;      // Size of the extended header in bytes
    float   origin[3];  // ORIGIN in Ångström
    bool    big_endian;
} mrc_header_t;

static uint32_t read_u32(const char* p, bool big_endian) {
    const uint8_t* b = (const uint8_t*)p;
    if (big_endian) return ((uint32_t)b[0] << 24) | ((uint32_t)b[1] << 16) | ((uint32_t)b[2] << 8) | b[3];
    return ((uint32_t)b[3] << 24) | ((uint32_t)b[2] << 16) | ((uint32_t)b[1] << 8) | b[0];
}

static int32_t read_i32(const char* p, bool big_endian) {
    uint32_t u = read_u32(p, big_endian);
    int32_t  i;
    memcpy(&i, &u, sizeof(i));
    return i;
}

static float read_f32(const char* p, bool big_endian) {
    uint32_t u = read_u32(p, big_endian);
    float    f;
    memcpy(&f, &u, sizeof(f));
    return f;
}

static uint16_t read_u16(const char* p, bool big_endian) {
    const uint8_t* b = (const uint8_t*)p;
    return big_endian ? (uint16_t)((b[0] << 8) | b[1]) : (uint16_t)((b[1] << 8) | b[0]);
}

static bool mrc_parse_header(mrc_header_t* h, md_str_t str) {
    if (str.len < MRC_HEADER_SIZE) {
        MD_LOG_ERROR("MRC: File is too short to contain a header");
        return false;
    }

    const char* p = str.ptr;
    h->big_endian = (uint8_t)p[212] == MRC_MACHST_BIG;
    const bool be = h->big_endian;

    h->mode  = read_i32(p + 12, be);
    h->symbt = read_i32(p + 92, be);

    for (int i = 0; i < 3; ++i) {
        h->dim[i]    = read_i32(p +  0 + 4 * i, be);
        h->start[i]  = read_i32(p + 16 + 4 * i, be);
        h->sample[i] = read_i32(p + 28 + 4 * i, be);
        h->cell[i]   = read_f32(p + 40 + 4 * i, be);
        h->angle[i]  = read_f32(p + 52 + 4 * i, be);
        h->map[i]    = read_i32(p + 64 + 4 * i, be);
        h->origin[i] = read_f32(p + 196 + 4 * i, be);
    }

    return true;
}

static bool mrc_validate_header(const mrc_header_t* h) {
    for (int i = 0; i < 3; ++i) {
        if (h->dim[i] <= 0 || h->sample[i] <= 0) {
            MD_LOG_ERROR("MRC: Dimensions and sampling must be positive");
            return false;
        }
        if (!(h->cell[i] > 0.0f)) {
            MD_LOG_ERROR("MRC: Cell lengths must be positive");
            return false;
        }
        // An angle of zero is written by some software for an unspecified cell
        if (h->angle[i] != 0.0f && fabsf(h->angle[i] - 90.0f) > 1.e-3f) {
            MD_LOG_ERROR("MRC: Non-orthogonal cells are not supported");
            return false;
        }
    }

    bool seen[4] = {false, false, false, false};
    for (int i = 0; i < 3; ++i) {
        if (h->map[i] < 1 || h->map[i] > 3 || seen[h->map[i]]) {
            MD_LOG_ERROR("MRC: MAPC, MAPR and MAPS must be a permutation of 1, 2 and 3");
            return false;
        }
        seen[h->map[i]] = true;
    }

    if (h->symbt < 0) {
        MD_LOG_ERROR("MRC: Extended header size is negative");
        return false;
    }

    return true;
}

static size_t mrc_mode_bytes(int32_t mode) {
    switch (mode) {
    case 0: return 1; // int8
    case 1: return 2; // int16
    case 2: return 4; // float32
    case 6: return 2; // uint16
    default: return 0;
    }
}

static float mrc_read_voxel(const char* p, int32_t mode, bool big_endian) {
    switch (mode) {
    case 0:  return (float)(int8_t)p[0];
    case 1:  return (float)(int16_t)read_u16(p, big_endian);
    case 2:  return read_f32(p, big_endian);
    default: return (float)read_u16(p, big_endian); // mode 6
    }
}

bool md_mrc_deserialize(md_mrc_t* mrc, md_str_t str, md_allocator_i* alloc) {
    MD_ASSERT(mrc);
    MD_ASSERT(alloc);

    mrc_header_t h = {0};
    if (!mrc_parse_header(&h, str)) return false;
    if (!mrc_validate_header(&h)) return false;

    const size_t bytes_per_voxel = mrc_mode_bytes(h.mode);
    if (bytes_per_voxel == 0) {
        MD_LOG_ERROR("MRC: Unsupported data mode %d", (int)h.mode);
        return false;
    }

    // The data block is checked against the file size before any allocation, as the grid can be large
    const size_t data_offset = (size_t)MRC_HEADER_SIZE + (size_t)h.symbt;
    if (str.len < data_offset) {
        MD_LOG_ERROR("MRC: File is too short to contain the extended header");
        return false;
    }
    const size_t avail = (str.len - data_offset) / bytes_per_voxel;
    const size_t nc = (size_t)h.dim[0], nr = (size_t)h.dim[1], ns = (size_t)h.dim[2];
    if (nr > avail / nc || ns > avail / nc / nr) {
        MD_LOG_ERROR("MRC: File is too short for the %d x %d x %d values its header declares", h.dim[0], h.dim[1], h.dim[2]);
        return false;
    }
    const size_t num_values = nc * nr * ns;

    // Destination dimension and axis for each file dimension
    int ax_of[3];   // ax_of[j]: the x-y-z axis (0..2) that file dimension j holds
    int dst[3];     // dst[a]: the number of voxels along axis a
    for (int j = 0; j < 3; ++j) {
        ax_of[j] = h.map[j] - 1;
        dst[ax_of[j]] = h.dim[j];
    }

    float voxel[3];
    for (int a = 0; a < 3; ++a) {
        voxel[a] = h.cell[a] / (float)h.sample[a];
    }

    // ORIGIN holds the true origin when set. Otherwise the origin is implied by the start indices of the grid
    const bool has_origin = h.origin[0] != 0.0f || h.origin[1] != 0.0f || h.origin[2] != 0.0f;
    for (int j = 0; j < 3; ++j) {
        const int a = ax_of[j];
        mrc->origin[a] = has_origin ? h.origin[a] : (float)h.start[j] * voxel[a];
        for (int k = 0; k < 3; ++k) {
            mrc->axis[a][k] = (k == a) ? voxel[a] : 0.0f;
        }
    }

    mrc->num_x = dst[0];
    mrc->num_y = dst[1];
    mrc->num_z = dst[2];

    md_array_resize(mrc->val, num_values, alloc);

    // Voxels are stored with the first file dimension fastest, then the second, then the third
    const char* data = str.ptr + data_offset;
    double sum = 0.0, sum_sq = 0.0;
    size_t num_finite = 0;
    size_t i = 0;
    for (size_t s = 0; s < ns; ++s) {
        for (size_t r = 0; r < nr; ++r) {
            for (size_t c = 0; c < nc; ++c, ++i) {
                const size_t f[3] = {c, r, s};
                size_t d[3];
                for (int j = 0; j < 3; ++j) {
                    d[ax_of[j]] = f[j];
                }
                const size_t idx = ((d[0] * (size_t)dst[1]) + d[1]) * (size_t)dst[2] + d[2];

                const float v = mrc_read_voxel(data + i * bytes_per_voxel, h.mode, h.big_endian);
                mrc->val[idx] = v;
                if (isfinite(v)) {
                    sum += v;
                    sum_sq += (double)v * v;
                    ++num_finite;
                }
            }
        }
    }

    mrc->mean = 0.0f;
    mrc->rms  = 0.0f;
    if (num_finite > 0) {
        const double mean = sum / (double)num_finite;
        const double var  = sum_sq / (double)num_finite - mean * mean;
        mrc->mean = (float)mean;
        mrc->rms  = (float)sqrt(var > 0.0 ? var : 0.0);
    }

    return true;
}

bool md_mrc_file_load(md_mrc_t* mrc, md_str_t path, md_allocator_i* alloc) {
    if (!mrc) {
        MD_LOG_ERROR("MRC: mrc-object was NULL");
        return false;
    }

    md_file_t file = {0};
    if (!md_file_open(&file, path, MD_FILE_READ)) {
        MD_LOG_ERROR("MRC: Could not open file '" MD_STR_FMT "'", MD_STR_ARG(path));
        return false;
    }

    bool success = false;
    const size_t size = (size_t)md_file_size(file);
    md_temp_scope_t temp_scope = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp_scope);
    char* mem = md_alloc(temp_alloc, size);
    if (mem && md_file_read(file, mem, size) == size) {
        md_str_t str = {mem, size};
        success = md_mrc_deserialize(mrc, str, alloc);
    }
    md_temp_end(temp_scope);
    md_file_close(&file);

    return success;
}

void md_mrc_free(md_mrc_t* mrc, md_allocator_i* alloc) {
    MD_ASSERT(mrc);
    MD_ASSERT(alloc);
    if (mrc->val) md_array_free(mrc->val, alloc);
}
