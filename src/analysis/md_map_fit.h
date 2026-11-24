#pragma once

// Fitting of atomic models into cryo-EM density maps (MRC/CCP4 maps)

#include <stdbool.h>
#include <stddef.h>

#include <io/md_mrc.h>

struct md_allocator_i;

#ifdef __cplusplus
extern "C" {
#endif

// Envelope level on the normalised simulated map that reproduces the ChimeraX fitmap score (0.9476, 33698 points)
// for the RNA Pol III cluster1_1 model.
#define MD_MAP_FIT_ENVELOPE_LEVEL 0.0741f

// Trilinear interpolation of the map at position p (Ångström). Returns false if p lies outside the grid.
bool md_map_fit_sample(const md_mrc_t* mrc, const float p[3], float* out);

// Map-in-map score in the style of ChimeraX fitmap with a resolution. Each atom is a Gaussian of width
// sigma = resolution / (pi * sqrt(2)), amplitude weight / (sigma * sqrt(2 pi))^3 and cutoff 5 sigma, sampled on a grid of
// spacing resolution / 3. Grid points whose simulated value exceeds level are scored against the map by uncentred
// correlation. Returns 0 when no point qualifies, and stores the number of scored points in out_num_points if non-null.
double md_map_fit_score_sim(const md_mrc_t* mrc, const float* xyz, const float* weight, size_t count, float resolution,
                            float level, size_t* out_num_points, struct md_allocator_i* alloc);

// Atoms-in-map local fit: rigidly moves the atoms (rotation about their centroid, then translation) to maximise the mean
// map value at the atoms inside the grid. Writes the moved coordinates to xyz_out, which may alias xyz_in. Returns the
// final mean value.
double md_map_fit_atoms_in_map(const md_mrc_t* mrc, const float* xyz_in, float* xyz_out, size_t count);

// The rigid motion (rotation, then translation) that maps the points from onto the points to in the least squares sense
// (Horn's quaternion method). Writes the 3x4 matrix row-major to out: to = R * from + t. Returns false when there are no points.
bool md_map_fit_rigid_transform(const float* from, const float* to, size_t count, float out[12]);

#ifdef __cplusplus
}
#endif
