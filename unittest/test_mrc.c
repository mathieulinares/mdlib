#include "utest.h"

#include <md_mrc.h>
#include <core/md_allocator.h>

#include <math.h>
#include <string.h>

typedef struct test_hdr_t {
    int   dim[3];
    int   start[3];
    int   sample[3];
    int   map[3];
    int   mode;
    int   symbt;
    float cell[3];
    float angle[3];
    float origin[3];
    bool  big_endian;
} test_hdr_t;

static void hdr_default(test_hdr_t* h) {
    memset(h, 0, sizeof(*h));
    for (int i = 0; i < 3; ++i) {
        h->map[i]    = i + 1;
        h->angle[i]  = 90.0f;
    }
    h->mode = 2;
}

static void put_u32(char* p, uint32_t v, bool be) {
    for (int i = 0; i < 4; ++i) {
        p[be ? 3 - i : i] = (char)(v >> (8 * i));
    }
}

static void put_i32(char* p, int32_t v, bool be) {
    uint32_t u;
    memcpy(&u, &v, sizeof(u));
    put_u32(p, u, be);
}

static void put_f32(char* p, float v, bool be) {
    uint32_t u;
    memcpy(&u, &v, sizeof(u));
    put_u32(p, u, be);
}

// Writes a header followed by the extended header and data into buf, returns the file size
static size_t write_map(char* buf, const test_hdr_t* h, const void* data, size_t data_size) {
    const bool be = h->big_endian;
    memset(buf, 0, 1024);
    for (int i = 0; i < 3; ++i) {
        put_i32(buf + 0  + 4 * i, h->dim[i], be);
        put_i32(buf + 16 + 4 * i, h->start[i], be);
        put_i32(buf + 28 + 4 * i, h->sample[i], be);
        put_f32(buf + 40 + 4 * i, h->cell[i], be);
        put_f32(buf + 52 + 4 * i, h->angle[i], be);
        put_i32(buf + 64 + 4 * i, h->map[i], be);
        put_f32(buf + 196 + 4 * i, h->origin[i], be);
    }
    put_i32(buf + 12, h->mode, be);
    put_i32(buf + 92, h->symbt, be);
    buf[208] = 'M';
    buf[209] = 'A';
    buf[210] = 'P';
    buf[211] = ' ';
    buf[212] = be ? 0x11 : 0x44;
    buf[213] = be ? 0x11 : 0x44;

    const size_t offset = 1024 + (size_t)h->symbt;
    memcpy(buf + offset, data, data_size);
    return offset + data_size;
}

UTEST(mrc, read_float_stats_and_origin) {
    test_hdr_t h; hdr_default(&h);
    h.dim[0] = 2; h.dim[1] = 3; h.dim[2] = 4;
    h.sample[0] = 2; h.sample[1] = 3; h.sample[2] = 4;
    h.cell[0] = 2.0f; h.cell[1] = 3.0f; h.cell[2] = 4.0f;

    float data[24];
    for (int i = 0; i < 24; ++i) data[i] = (float)i;
    char file[1024 + sizeof(data)];
    const size_t size = write_map(file, &h, data, sizeof(data));

    md_mrc_t mrc = {0};
    ASSERT_TRUE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));

    EXPECT_EQ(2, mrc.num_x);
    EXPECT_EQ(3, mrc.num_y);
    EXPECT_EQ(4, mrc.num_z);
    EXPECT_NEAR(1.0f, mrc.axis[0][0], 1e-6);
    EXPECT_NEAR(1.0f, mrc.axis[1][1], 1e-6);
    EXPECT_NEAR(1.0f, mrc.axis[2][2], 1e-6);

    // File order is c fastest, then r, then s. Destination order is z fastest
    for (int c = 0; c < 2; ++c)
    for (int r = 0; r < 3; ++r)
    for (int s = 0; s < 4; ++s) {
        EXPECT_NEAR((float)(c + 2 * r + 6 * s), mrc.val[(c * 3 + r) * 4 + s], 1e-6);
    }

    EXPECT_NEAR(11.5f, mrc.mean, 1e-4);
    EXPECT_NEAR(sqrtf(575.0f / 12.0f), mrc.rms, 1e-4);

    md_mrc_free(&mrc, md_get_heap_allocator());
}

UTEST(mrc, read_skips_non_finite_values_in_stats) {
    test_hdr_t h; hdr_default(&h);
    h.dim[0] = 3; h.dim[1] = 1; h.dim[2] = 1;
    h.sample[0] = 3; h.sample[1] = 1; h.sample[2] = 1;
    h.cell[0] = 3.0f; h.cell[1] = 1.0f; h.cell[2] = 1.0f;

    const float data[3] = {1.0f, NAN, 3.0f};
    char file[1024 + sizeof(data)];
    const size_t size = write_map(file, &h, data, sizeof(data));

    md_mrc_t mrc = {0};
    ASSERT_TRUE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));
    EXPECT_NEAR(2.0f, mrc.mean, 1e-6);
    EXPECT_NEAR(1.0f, mrc.rms, 1e-6);
    md_mrc_free(&mrc, md_get_heap_allocator());
}

UTEST(mrc, read_axis_permutation) {
    // MAPC=3, MAPR=1, MAPS=2: columns hold z, rows hold x, sections hold y
    test_hdr_t h; hdr_default(&h);
    h.map[0] = 3; h.map[1] = 1; h.map[2] = 2;
    h.dim[0] = 2; h.dim[1] = 3; h.dim[2] = 4;
    h.sample[0] = 3; h.sample[1] = 4; h.sample[2] = 2;
    h.cell[0] = 3.0f; h.cell[1] = 4.0f; h.cell[2] = 2.0f;

    float data[24];
    for (int s = 0; s < 4; ++s)
    for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 2; ++c) {
        data[c + 2 * r + 6 * s] = (float)(c + 10 * r + 100 * s);
    }
    char file[1024 + sizeof(data)];
    const size_t size = write_map(file, &h, data, sizeof(data));

    md_mrc_t mrc = {0};
    ASSERT_TRUE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));
    EXPECT_EQ(3, mrc.num_x);
    EXPECT_EQ(4, mrc.num_y);
    EXPECT_EQ(2, mrc.num_z);
    for (int c = 0; c < 2; ++c)
    for (int r = 0; r < 3; ++r)
    for (int s = 0; s < 4; ++s) {
        // Destination (x, y, z) = (r, s, c)
        EXPECT_NEAR((float)(c + 10 * r + 100 * s), mrc.val[(r * 4 + s) * 2 + c], 1e-6);
    }
    md_mrc_free(&mrc, md_get_heap_allocator());
}

UTEST(mrc, origin_from_start_unless_origin_is_set) {
    test_hdr_t h; hdr_default(&h);
    h.dim[0] = h.dim[1] = h.dim[2] = 1;
    h.sample[0] = h.sample[1] = h.sample[2] = 10;
    h.cell[0] = h.cell[1] = h.cell[2] = 10.0f;
    h.start[0] = 2; h.start[1] = 3; h.start[2] = 4;

    const float data[1] = {0.0f};
    char file[1024 + sizeof(data)];
    md_mrc_t mrc = {0};

    size_t size = write_map(file, &h, data, sizeof(data));
    ASSERT_TRUE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));
    EXPECT_NEAR(2.0f, mrc.origin[0], 1e-6);
    EXPECT_NEAR(3.0f, mrc.origin[1], 1e-6);
    EXPECT_NEAR(4.0f, mrc.origin[2], 1e-6);
    md_mrc_free(&mrc, md_get_heap_allocator());

    h.origin[0] = 5.0f; h.origin[1] = 6.0f; h.origin[2] = 7.0f;
    size = write_map(file, &h, data, sizeof(data));
    ASSERT_TRUE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));
    EXPECT_NEAR(5.0f, mrc.origin[0], 1e-6);
    EXPECT_NEAR(6.0f, mrc.origin[1], 1e-6);
    EXPECT_NEAR(7.0f, mrc.origin[2], 1e-6);
    md_mrc_free(&mrc, md_get_heap_allocator());
}

UTEST(mrc, read_big_endian_uint16_and_little_endian_int16) {
    test_hdr_t h; hdr_default(&h);
    h.mode = 6;
    h.big_endian = true;
    h.dim[0] = 2; h.dim[1] = 1; h.dim[2] = 1;
    h.sample[0] = 2; h.sample[1] = 1; h.sample[2] = 1;
    h.cell[0] = 2.0f; h.cell[1] = 1.0f; h.cell[2] = 1.0f;

    const uint8_t data_be[4] = {0x01, 0x02, 0xFF, 0xFF};
    char file[1024 + sizeof(data_be)];
    size_t size = write_map(file, &h, data_be, sizeof(data_be));

    md_mrc_t mrc = {0};
    ASSERT_TRUE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));
    EXPECT_NEAR(258.0f, mrc.val[0], 1e-6);
    EXPECT_NEAR(65535.0f, mrc.val[1], 1e-6);
    md_mrc_free(&mrc, md_get_heap_allocator());

    h.big_endian = false;
    h.mode = 1;
    const uint8_t data_le[4] = {0xFF, 0xFF, 0x2C, 0x01}; // -1 and 300
    size = write_map(file, &h, data_le, sizeof(data_le));
    ASSERT_TRUE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));
    EXPECT_NEAR(-1.0f, mrc.val[0], 1e-6);
    EXPECT_NEAR(300.0f, mrc.val[1], 1e-6);
    md_mrc_free(&mrc, md_get_heap_allocator());
}

UTEST(mrc, rejects_invalid_files) {
    test_hdr_t h; hdr_default(&h);
    h.dim[0] = 2; h.dim[1] = 2; h.dim[2] = 2;
    h.sample[0] = 2; h.sample[1] = 2; h.sample[2] = 2;
    h.cell[0] = h.cell[1] = h.cell[2] = 2.0f;

    const float data[8] = {0};
    char file[1024 + sizeof(data)];
    md_mrc_t mrc = {0};

    // Axis permutation that repeats an axis
    test_hdr_t bad_map = h; bad_map.map[1] = 1;
    size_t size = write_map(file, &bad_map, data, sizeof(data));
    EXPECT_FALSE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));

    // Unsupported data mode
    test_hdr_t bad_mode = h; bad_mode.mode = 12;
    size = write_map(file, &bad_mode, data, sizeof(data));
    EXPECT_FALSE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));

    // Non-orthogonal cell
    test_hdr_t bad_angle = h; bad_angle.angle[0] = 60.0f;
    size = write_map(file, &bad_angle, data, sizeof(data));
    EXPECT_FALSE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));

    // Data block shorter than the header declares
    size = write_map(file, &h, data, sizeof(data) / 2);
    EXPECT_FALSE(md_mrc_deserialize(&mrc, (md_str_t){file, size}, md_get_heap_allocator()));

    md_mrc_free(&mrc, md_get_heap_allocator());
}
