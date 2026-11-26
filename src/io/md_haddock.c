#include "md_haddock.h"

#include "core/md_allocator.h"
#include "core/md_file.h"
#include "core/md_json.h"
#include "core/md_log.h"

#include <stdint.h>
#include <ctype.h>
#include <stdio.h>

#include <string.h>
#include <stdlib.h>

static md_str_t next_line(md_str_t* rest) {
    const size_t nl = md_str_find_char(*rest, '\n');
    const md_str_t line = md_str_substr(*rest, 0, nl);
    const size_t skip = nl == MD_STR_NPOS ? md_str_len(*rest) : nl + 1;
    rest->ptr += skip;
    rest->len -= skip;
    return line;
}

static md_str_t next_field(md_str_t* rest) {
    const size_t sep = md_str_find_char(*rest, ',');
    const md_str_t field = md_str_trim(md_str_substr(*rest, 0, sep));
    const size_t skip = sep == MD_STR_NPOS ? md_str_len(*rest) : sep + 1;
    rest->ptr += skip;
    rest->len -= skip;
    return field;
}

static bool copy_to_cstr(char* buf, size_t cap, md_str_t str) {
    if (md_str_len(str) == 0 || md_str_len(str) >= cap) return false;
    memcpy(buf, md_str_ptr(str), md_str_len(str));
    buf[md_str_len(str)] = '\0';
    return true;
}

static bool parse_double(double* out, md_str_t str) {
    char buf[64];
    if (!copy_to_cstr(buf, sizeof(buf), str)) return false;
    char* end = NULL;
    const double v = strtod(buf, &end);
    if (end == buf) return false;
    *out = v;
    return true;
}

// Splits off the next whitespace separated word
static md_str_t next_word(md_str_t* rest) {
    size_t start = 0;
    while (start < md_str_len(*rest) && isspace((unsigned char)md_str_ptr(*rest)[start])) ++start;
    size_t end = start;
    while (end < md_str_len(*rest) && !isspace((unsigned char)md_str_ptr(*rest)[end])) ++end;
    const md_str_t word = md_str_substr(*rest, start, end - start);
    rest->ptr += end;
    rest->len -= end;
    return word;
}

// Splits off the text inside the next parenthesis pair, which may contain nested parentheses
static bool next_group(md_str_t* rest, md_str_t* group) {
    const size_t open = md_str_find_char(*rest, '(');
    if (open == MD_STR_NPOS) return false;
    const md_str_t body = md_str_substr(*rest, open + 1, SIZE_MAX);
    int depth = 1;
    for (size_t i = 0; i < md_str_len(body); ++i) {
        if (md_str_ptr(body)[i] == '(') {
            ++depth;
        } else if (md_str_ptr(body)[i] == ')' && --depth == 0) {
            *group = md_str_substr(body, 0, i);
            *rest = md_str_substr(body, i + 1, SIZE_MAX);
            return true;
        }
    }
    return false;
}

// Reads "resid N and name X and segid Y" in any order. "name X or name Y" sets alt_name, the only "or" allowed.
// Any other keyword makes the selection unsupported.
static bool parse_atom_sel(md_haddock_atom_sel_t* sel, md_str_t group) {
    char buf[128];
    const size_t n = md_str_len(group);
    if (n >= sizeof(buf)) return false;
    for (size_t i = 0; i < n; ++i) {
        const char c = md_str_ptr(group)[i];
        buf[i] = (c == '(' || c == ')') ? ' ' : c;
    }
    group = (md_str_t){buf, n};

    bool has_resid = false, has_name = false, has_segid = false, after_or = false;
    md_haddock_atom_sel_t out = {0};
    for (;;) {
        const md_str_t key = next_word(&group);
        if (md_str_len(key) == 0) break;
        if (md_str_eq_cstr(key, "and")) continue;
        if (md_str_eq_cstr(key, "or")) {
            if (!has_name || after_or) return false;
            after_or = true;
            continue;
        }

        const md_str_t val = next_word(&group);
        if (md_str_len(val) == 0) return false;
        if (after_or && !md_str_eq_cstr(key, "name")) return false;
        if (md_str_eq_cstr(key, "resid")) {
            char num[32];
            char* end = NULL;
            if (!copy_to_cstr(num, sizeof(num), val)) return false;
            out.resid = (int)strtol(num, &end, 10);
            if (end == num || *end != '\0') return false;
            has_resid = true;
        } else if (md_str_eq_cstr(key, "name")) {
            if (after_or) {
                if (!copy_to_cstr(out.alt_name, sizeof(out.alt_name), val)) return false;
                after_or = false;
            } else {
                if (!copy_to_cstr(out.name, sizeof(out.name), val)) return false;
                has_name = true;
            }
        } else if (md_str_eq_cstr(key, "segid")) {
            if (!copy_to_cstr(out.segid, sizeof(out.segid), val)) return false;
            has_segid = true;
        } else {
            return false;
        }
    }
    if (!has_resid || !has_name || !has_segid || after_or) return false;
    *sel = out;
    return true;
}

static bool parse_distance_restraint(md_haddock_distance_restraint_t* r, md_str_t line) {
    // Drop the comment and the leading keyword, which is "assign" or the CNS abbreviation "assi"
    const size_t bang = md_str_find_char(line, '!');
    line = md_str_trim(md_str_substr(line, 0, bang));
    const md_str_t keyword = next_word(&line);
    if (!md_str_eq_cstr(keyword, "assign") && !md_str_eq_cstr(keyword, "assi")) return false;

    md_str_t group_a, group_b;
    if (!next_group(&line, &group_a) || !next_group(&line, &group_b)) return false;
    md_haddock_distance_restraint_t out = {0};
    if (!parse_atom_sel(&out.atom[0], group_a) || !parse_atom_sel(&out.atom[1], group_b)) return false;
    if (!parse_double(&out.dist, next_word(&line))) return false;
    if (!parse_double(&out.dist_minus, next_word(&line))) return false;
    if (!parse_double(&out.dist_plus, next_word(&line))) return false;
    *r = out;
    return true;
}

size_t md_haddock_distance_restraints_parse(md_haddock_distance_restraint_t* out, size_t capacity, md_str_t tbl) {
    size_t count = 0;
    md_str_t rest = tbl;
    while (md_str_len(rest) > 0) {
        const md_str_t line = md_str_trim(next_line(&rest));
        if (md_str_len(line) == 0) continue;
        md_haddock_distance_restraint_t r;
        if (parse_distance_restraint(&r, line)) {
            if (count < capacity) out[count] = r;
            ++count;
        }
    }
    return count;
}

bool md_haddock_energy_deserialize(md_haddock_energy_t* energy, md_str_t pdb) {
    int idx_total = -1, idx_vdw = -1, idx_elec = -1;
    size_t num_names = 0;

    md_str_t rest = pdb;
    while (md_str_len(rest) > 0) {
        const md_str_t line = md_str_trim(next_line(&rest));
        if (!md_str_begins_with(line, MD_STR_LIT("REMARK"))) continue;

        // The header names the energy terms, the values follow in the same order
        const md_str_t body = md_str_trim(md_str_substr(line, 6, SIZE_MAX));
        if (md_str_begins_with(body, MD_STR_LIT("total,"))) {
            idx_total = idx_vdw = idx_elec = -1;
            num_names = 0;
            md_str_t names = body;
            while (md_str_len(names) > 0) {
                const md_str_t name = next_field(&names);
                if (md_str_eq_cstr(name, "total")) idx_total = (int)num_names;
                if (md_str_eq_cstr(name, "vdw"))   idx_vdw   = (int)num_names;
                if (md_str_eq_cstr(name, "elec"))  idx_elec  = (int)num_names;
                ++num_names;
            }
        } else if (md_str_begins_with(body, MD_STR_LIT("energies:"))) {
            if (idx_total < 0 || idx_vdw < 0 || idx_elec < 0) return false;

            md_haddock_energy_t e = {0};
            md_str_t values = md_str_substr(body, 9, SIZE_MAX);
            size_t i = 0;
            while (md_str_len(values) > 0 && i < num_names) {
                double v;
                if (!parse_double(&v, next_field(&values))) return false;
                if ((int)i == idx_total) e.total = v;
                if ((int)i == idx_vdw)   e.vdw   = v;
                if ((int)i == idx_elec)  e.elec  = v;
                ++i;
            }
            if (i < num_names) return false;

            *energy = e;
            return true;
        }
    }
    return false;
}

static bool write_str(md_file_t file, md_str_t str) {
    return md_file_write(file, str.ptr, str.len) == str.len;
}

static size_t count_atoms(md_str_t pdb) {
    size_t count = 0;
    md_str_t rest = pdb;
    while (md_str_len(rest) > 0) {
        const md_str_t line = next_line(&rest);
        if (md_str_begins_with(line, MD_STR_LIT("ATOM")) || md_str_begins_with(line, MD_STR_LIT("HETATM"))) ++count;
    }
    return count;
}

size_t md_haddock_ensemble_write(md_str_t out_path, const md_str_t* in_paths, size_t count, struct md_allocator_i* alloc) {
    if (count == 0) return 0;

    bool ok = true;
    md_temp_scope_t temp_scope = md_temp_begin_avoid(alloc);
    md_allocator_i* temp_alloc = md_temp_allocator(temp_scope);

    md_str_t* contents = md_alloc(temp_alloc, count * sizeof(md_str_t));
    size_t atoms_expected = 0;
    for (size_t i = 0; ok && i < count; ++i) {
        md_file_t file = {0};
        if (!md_file_open(&file, in_paths[i], MD_FILE_READ)) {
            MD_LOG_ERROR("HADDOCK: Could not open file '" MD_STR_FMT "'", MD_STR_ARG(in_paths[i]));
            ok = false;
            break;
        }
        const size_t size = (size_t)md_file_size(file);
        char* mem = md_alloc(temp_alloc, size);
        ok = mem && md_file_read(file, mem, size) == size;
        md_file_close(&file);
        if (!ok) break;

        contents[i] = (md_str_t){mem, size};
        const size_t atoms = count_atoms(contents[i]);
        if (i == 0) {
            atoms_expected = atoms;
        } else if (atoms != atoms_expected) {
            MD_LOG_ERROR("HADDOCK: Models must have the same atoms, '" MD_STR_FMT "' differs", MD_STR_ARG(in_paths[i]));
            ok = false;
        }
    }

    md_file_t out = {0};
    bool out_open = false;
    if (ok) {
        out_open = md_file_open(&out, out_path, MD_FILE_WRITE | MD_FILE_CREATE | MD_FILE_TRUNCATE);
        ok = out_open;
    }
    if (!ok) {
        MD_LOG_ERROR("HADDOCK: Could not write ensemble to '" MD_STR_FMT "'", MD_STR_ARG(out_path));
    }

    for (size_t i = 0; ok && i < count; ++i) {
        char model[32];
        const int len = snprintf(model, sizeof(model), "MODEL %d\n", (int)(i + 1));
        ok = write_str(out, (md_str_t){model, (size_t)len});

        // MODEL and END records are rewritten per model. CONECT records are kept from the first model only.
        md_str_t rest = contents[i];
        while (ok && md_str_len(rest) > 0) {
            const md_str_t line = next_line(&rest);
            if (md_str_begins_with(line, MD_STR_LIT("MODEL")) || md_str_begins_with(line, MD_STR_LIT("END"))) continue;
            if (i > 0 && md_str_begins_with(line, MD_STR_LIT("CONECT"))) continue;
            ok = write_str(out, line) && write_str(out, MD_STR_LIT("\n"));
        }
        ok = ok && write_str(out, MD_STR_LIT("ENDMDL\n"));
    }
    ok = ok && write_str(out, MD_STR_LIT("END\n"));

    if (out_open) md_file_close(&out);
    md_temp_end(temp_scope);

    return ok ? count : 0;
}

bool md_haddock_job_deserialize(md_haddock_job_t* job, md_str_t json, md_allocator_i* alloc) {
    MD_ASSERT(job);
    MD_ASSERT(alloc);
    memset(job, 0, sizeof(*job));

    md_json_error_t err = {0};
    md_json_t* doc = md_json_parse(json, alloc, &err);
    if (!doc) return false;
    const md_json_val_t root = md_json_root(doc);
    if (md_json_type(root) != MD_JSON_TYPE_OBJECT) {
        md_json_free(doc, alloc);
        return false;
    }

    md_json_string_copy(job->fileroot, sizeof(job->fileroot), md_json_get(root, MD_STR_LIT("fileroot")));
    md_json_string_copy(job->clust_meth, sizeof(job->clust_meth), md_json_get(root, MD_STR_LIT("clust_meth")));
    md_json_f64(&job->clust_cutoff, md_json_get(root, MD_STR_LIT("clust_cutoff")));
    md_json_i64(&job->clust_size, md_json_get(root, MD_STR_LIT("clust_size")));
    md_json_bool(&job->crossdock, md_json_get(root, MD_STR_LIT("crossdock")));
    job->unambig_tbl = md_json_string(md_json_get(root, MD_STR_LIT("unambigtblfile")), alloc);
    job->ambig_tbl = md_json_string(md_json_get(root, MD_STR_LIT("tblfile")), alloc);

    const md_json_val_t partners = md_json_get(root, MD_STR_LIT("partners"));
    for (md_json_val_t p = md_json_first(partners); md_json_valid(p) && job->num_partners < MD_HADDOCK_MAX_PARTNERS; p = md_json_next(p)) {
        md_haddock_partner_t* out = &job->partners[job->num_partners++];
        md_json_string_copy(out->chain, sizeof(out->chain), md_json_get(p, MD_STR_LIT("chain")));
        md_json_string_copy(out->pdb_file, sizeof(out->pdb_file), md_json_get(p, MD_STR_LIT("pdb_file")));
    }

    md_json_free(doc, alloc);
    return true;
}

