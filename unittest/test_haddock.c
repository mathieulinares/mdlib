#include "utest.h"

#include <md_haddock.h>
#include <core/md_allocator.h>

#include <stdio.h>
#include <string.h>

static const char pdb_with_energies[] =
    "REMARK FILENAME=\"complex_10w.pdb\"\n"
    "REMARK            total,bonds,angles,improper,dihe,vdw,elec,air,cdih\n"
    "REMARK energies: -1167.8, 0, 0, 0, 0, -425.392, -742.412, 0, 0\n"
    "ATOM      1  N   GLN E 270     210.489 170.495 255.079  1.00 15.00           N\n"
    "END\n";

static const char pdb_without_energies[] =
    "REMARK FILENAME=\"other.pdb\"\n"
    "ATOM      1  N   GLN E 270     210.489 170.495 255.079  1.00 15.00           N\n"
    "END\n";

static const char pdb_truncated_energies[] =
    "REMARK            total,bonds,angles,improper,dihe,vdw,elec\n"
    "REMARK energies: -1167.8, 0, 0\n";

UTEST(haddock, energy_from_remark_block) {
    md_haddock_energy_t e = {0};
    ASSERT_TRUE(md_haddock_energy_deserialize(&e, md_str_from_cstr(pdb_with_energies)));
    EXPECT_NEAR(e.total, -1167.8, 1e-6);
    EXPECT_NEAR(e.vdw,   -425.392, 1e-6);
    EXPECT_NEAR(e.elec,  -742.412, 1e-6);
}

UTEST(haddock, energy_absent) {
    md_haddock_energy_t e = {0};
    EXPECT_FALSE(md_haddock_energy_deserialize(&e, md_str_from_cstr(pdb_without_energies)));
}

UTEST(haddock, energy_truncated_values_rejected) {
    md_haddock_energy_t e = {0};
    EXPECT_FALSE(md_haddock_energy_deserialize(&e, md_str_from_cstr(pdb_truncated_energies)));
}

static size_t count_occurrences(const char* text, const char* needle) {
    size_t n = 0;
    const size_t len = strlen(needle);
    for (const char* p = text; (p = strstr(p, needle)); p += len) ++n;
    return n;
}

UTEST(haddock, ensemble_write_combines_models) {
    const char* in_a = "/tmp/md_haddock_test_a.pdb";
    const char* in_b = "/tmp/md_haddock_test_b.pdb";
    const char* out  = "/tmp/md_haddock_test_ensemble.pdb";
    FILE* fa = fopen(in_a, "w");
    FILE* fb = fopen(in_b, "w");
    ASSERT_TRUE(fa && fb);
    fputs("MODEL 1\n" "ATOM      1  N   GLN E 270     210.489 170.495 255.079  1.00 15.00           N\n" "ENDMDL\nEND\n", fa);
    fputs("ATOM      1  N   GLN E 270     211.000 170.000 255.000  1.00 15.00           N\n" "END\n", fb);
    fclose(fa);
    fclose(fb);

    const md_str_t in_paths[] = { md_str_from_cstr(in_a), md_str_from_cstr(in_b) };
    ASSERT_EQ(2, md_haddock_ensemble_write(md_str_from_cstr(out), in_paths, 2, md_get_heap_allocator()));

    FILE* fo = fopen(out, "r");
    ASSERT_TRUE(fo);
    static char buf[4096];
    const size_t size = fread(buf, 1, sizeof(buf) - 1, fo);
    buf[size] = '\0';
    fclose(fo);

    EXPECT_EQ(2, count_occurrences(buf, "MODEL "));
    EXPECT_EQ(2, count_occurrences(buf, "ENDMDL"));
    EXPECT_EQ(2, count_occurrences(buf, "ATOM "));
    EXPECT_EQ(1, count_occurrences(buf, "END\n"));

    remove(in_a);
    remove(in_b);
    remove(out);
}

static const char unambig_tbl[] =
    "! Molecule #2 gap(s) restraint(s)\n"
    "assign (resid 53 and name BB and segid B) (resid 457 and name BB and segid B) 44.091 0.00 0.00\n"
    "assign (resid 453 and name BB and segid B) (resid 64 and name BB and segid B) 53.957 0.00 0.00\n";

static const char ambig_tbl[] =
    "assign (resid 10 and name CA and segid A) (resid 20 and name CA and segid B)"
    " or (resid 21 and name CA and segid B) 5.0 1.0 1.0\n"
    "assign (resid 1 and name CA and segid A) (resid 2 and name CA and segid A) xx 1.0 1.0\n";

UTEST(haddock, distance_restraints_from_tbl) {
    md_haddock_distance_restraint_t r[4];
    const size_t n = md_haddock_distance_restraints_parse(r, MD_COUNTOF(r), md_str_from_cstr(unambig_tbl));
    ASSERT_EQ(2u, n);
    EXPECT_EQ(53, r[0].atom[0].resid);
    EXPECT_STREQ("BB", r[0].atom[0].name);
    EXPECT_STREQ("B", r[0].atom[0].segid);
    EXPECT_EQ(457, r[0].atom[1].resid);
    EXPECT_NEAR(r[0].dist, 44.091, 1e-6);
    EXPECT_EQ(64, r[1].atom[1].resid);
    EXPECT_NEAR(r[1].dist, 53.957, 1e-6);
}

// Tutorial format: CNS "assi" keyword, nested parentheses, and "name X or name Y" selections of one residue
static const char tutorial_tbl[] =
    "! core - C82\n"
    "assi ( segid  A  and resid  5394  and (name CB or name BB)  ) ( segid  B  and resid  472  and (name CB or name BB)  )  30.0 30.0 0.0\n";

UTEST(haddock, distance_restraints_tutorial_format) {
    md_haddock_distance_restraint_t r[2];
    ASSERT_EQ(1u, md_haddock_distance_restraints_parse(r, MD_COUNTOF(r), md_str_from_cstr(tutorial_tbl)));
    EXPECT_EQ(5394, r[0].atom[0].resid);
    EXPECT_STREQ("A", r[0].atom[0].segid);
    EXPECT_STREQ("CB", r[0].atom[0].name);
    EXPECT_STREQ("BB", r[0].atom[0].alt_name);
    EXPECT_EQ(472, r[0].atom[1].resid);
    EXPECT_NEAR(r[0].dist, 30.0, 1e-6);
}

UTEST(haddock, distance_restraints_skip_ambiguous_and_malformed) {
    md_haddock_distance_restraint_t r[4];
    EXPECT_EQ(0u, md_haddock_distance_restraints_parse(r, MD_COUNTOF(r), md_str_from_cstr(ambig_tbl)));
}

UTEST(haddock, job_deserialize_settings_and_partners) {
    char job[] =
        "{\"fileroot\":\"complex\",\"clust_meth\":\"FCC\",\"clust_cutoff\":0.75,\"clust_size\":4,\"crossdock\":true,"
        "\"partners\":{\"1\":{\"chain\":\"A\",\"pdb_file\":\"protein1.pdb\"},\"2\":{\"chain\":\"B\",\"pdb_file\":\"protein2.pdb\"}},"
        "\"unambigtblfile\":\"assi ( segid A and resid 1 ) ( segid B and resid 2 ) 30.0 30.0 0.0\",\"tblfile\":null}";

    md_allocator_i* alloc = md_get_heap_allocator();
    md_haddock_job_t job_out;
    ASSERT_TRUE(md_haddock_job_deserialize(&job_out, md_str_from_cstr(job), alloc));
    EXPECT_STREQ("complex", job_out.fileroot);
    EXPECT_STREQ("FCC", job_out.clust_meth);
    EXPECT_NEAR(job_out.clust_cutoff, 0.75, 1e-9);
    EXPECT_EQ(4, job_out.clust_size);
    EXPECT_TRUE(job_out.crossdock);
    ASSERT_EQ(2u, job_out.num_partners);
    EXPECT_STREQ("A", job_out.partners[0].chain);
    EXPECT_STREQ("protein2.pdb", job_out.partners[1].pdb_file);
    const char* expected_tbl = "assi ( segid A and resid 1 ) ( segid B and resid 2 ) 30.0 30.0 0.0";
    ASSERT_EQ(strlen(expected_tbl), job_out.unambig_tbl.len);
    EXPECT_EQ(0, strncmp(job_out.unambig_tbl.ptr, expected_tbl, job_out.unambig_tbl.len));

    EXPECT_EQ(0u, job_out.ambig_tbl.len);
    md_free_str(alloc, job_out.unambig_tbl);
}

