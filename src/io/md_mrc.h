#pragma once

// Utils for MRC2014 / CCP4 map files (cryo-EM density maps)
// https://www.ccpem.ac.uk/mrc_format/mrc2014.php

#include <core/md_str.h>

struct md_allocator_i;

typedef struct md_mrc_t {
    float origin[3];   // Position of the first voxel, in Ångström
    float axis[3][3];  // Voxel step vectors along x, y and z, in Ångström (orthogonal cells only)
    int   num_x;
    int   num_y;
    int   num_z;
    float mean;        // Mean of the finite voxel values
    float rms;         // RMS deviation from the mean of the finite voxel values

    // Data is stored in x-y-z order (x slowest, z fastest), independent of the axis order stored in the file
    float* val;
} md_mrc_t;

#ifdef __cplusplus
extern "C" {
#endif

bool md_mrc_deserialize(md_mrc_t* mrc, md_str_t data, struct md_allocator_i* alloc);
bool md_mrc_file_load(md_mrc_t* mrc, md_str_t path, struct md_allocator_i* alloc);

// Only free using this function if the mrc object was allocated through md_mrc_file_load or md_mrc_deserialize
void md_mrc_free(md_mrc_t* mrc, struct md_allocator_i* alloc);

#ifdef __cplusplus
}
#endif
