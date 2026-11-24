#pragma once

// Utils for HADDOCK output models (PDB files with a REMARK energy block)
// https://www.bonvinlab.org/software/haddock2.4/

#include <stdbool.h>
#include <core/md_str.h>

struct md_allocator_i;

typedef struct md_haddock_energy_t {
    double total;
    double vdw;
    double elec;
} md_haddock_energy_t;

// One side of a distance restraint: the atom selected by (resid N and name X and segid Y), or by
// (resid N and (name X or name Y) and segid Z) when alt_name is set
typedef struct md_haddock_atom_sel_t {
    int resid;
    char segid[8];
    char name[8];
    char alt_name[8];
} md_haddock_atom_sel_t;

// CNS style "assign (sel1) (sel2) d dminus dplus" restraint, as found in HADDOCK unambig.tbl files
typedef struct md_haddock_distance_restraint_t {
    md_haddock_atom_sel_t atom[2];
    double dist;
    double dist_minus;
    double dist_plus;
} md_haddock_distance_restraint_t;

#ifdef __cplusplus
extern "C" {
#endif

// Reads the energies of the first model in the PDB data. Returns false if it carries no energy block.
bool md_haddock_energy_deserialize(md_haddock_energy_t* energy, md_str_t pdb);

// Writes the models of several PDB files, in the order given, as one multi-model PDB at out_path. The files must hold
// the same atoms. Returns the number of models written, or 0 on failure.
size_t md_haddock_ensemble_write(md_str_t out_path, const md_str_t* in_paths, size_t count, struct md_allocator_i* alloc);

// Parses the assign (or CNS abbreviated assi) lines of a CNS restraint table. Comments and lines that are not simple
// distance assignments are skipped. Selections may name two atoms of the same residue (name X or name Y). Other "or"
// selections, such as ambiguous residues, are skipped. Returns the number of restraints found; only the first capacity are stored.
size_t md_haddock_distance_restraints_parse(md_haddock_distance_restraint_t* out, size_t capacity, md_str_t tbl);

#ifdef __cplusplus
}
#endif
