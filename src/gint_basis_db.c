/*
 * ============================================================================
 * gint_basis_db.c  --  File-table basis set & MCP database for libgint_c
 * ============================================================================
 * Pure C11 (zero external / POSIX dependencies):
 *   - Parses tables/basis/<name>.gbas (gintbas 1) and tables/mcp/<name>.gmcp (gintmcp 1)
 *   - Reads tables/basis/INDEX for case-insensitive lookup across all tables
 *   - Supports standard quantum-chemistry basis aliases (e.g. "6-31G(d)" ->
 *     "6-31G*", "CCD" -> "cc-pVDZ", "ACCT" -> "aug-cc-pVTZ")
 *   - Supports explicit custom .gbas/.gmcp files and explicit per-atom
 *     GintRawShell / GintMcpAtomDef specifications
 * ============================================================================
 */
#include "gint_basis.h"
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_Z 103

/* ============================================================================
 * 1. Periodic table & string helpers
 * ============================================================================ */

static const char *const G_ELEM_SYM[MAX_Z + 1] = {
    NULL,
    "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
    "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar",
    "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I",  "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt",
    "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf",
    "Es", "Fm", "Md", "No", "Lr"
};

static int ci_eq(const char *a, const char *b) {
    if (!a || !b) return 0;
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        a++; b++;
    }
    return *a == '\0' && *b == '\0';
}

static char *dup_str(const char *s) {
    if (!s) return NULL;
    size_t n = strlen(s) + 1;
    char *p = (char *)malloc(n);
    if (p) memcpy(p, s, n);
    return p;
}

static void set_err(char *buf, size_t len, const char *msg) {
    if (buf && len > 0) snprintf(buf, len, "%s", msg);
}

int gint_elem_z(const char *symbol) {
    if (!symbol || !symbol[0]) return -1;
    for (int z = 1; z <= MAX_Z; z++) {
        if (ci_eq(G_ELEM_SYM[z], symbol)) return z;
    }
    return -1;
}

const char *gint_elem_symbol(int z_atomic) {
    if (z_atomic < 1 || z_atomic > MAX_Z) return NULL;
    return G_ELEM_SYM[z_atomic];
}

int gint_mol_set_shell_raw(GintMol *mol, int ish, int atm_idx, int l,
                           int nprim, const double *exp,
                           const double *raw_coef, bool renorm) {
    if (!mol || !exp || !raw_coef || nprim <= 0 || l < 0) return -1;
    double *c = (double *)malloc((size_t)nprim * sizeof(double));
    if (!c) return -1;
    for (int p = 0; p < nprim; p++) {
        c[p] = raw_coef[p] * gint_norm_radial(l, exp[p]);
    }
    if (renorm) {
        double n1 = (double)l + 1.5;
        double gn = tgamma(n1);
        double ov = 0.0;
        for (int p = 0; p < nprim; p++) {
            for (int q = 0; q < nprim; q++) {
                ov += c[p] * c[q] * gn / (2.0 * pow(exp[p] + exp[q], n1));
            }
        }
        if (ov > 0.0) {
            double inv = 1.0 / sqrt(ov);
            for (int p = 0; p < nprim; p++) c[p] *= inv;
        }
    }
    int rc = gint_mol_set_shell(mol, ish, atm_idx, l, nprim, exp, c);
    free(c);
    return rc;
}

/* ============================================================================
 * 2. Internal cached basis-set and MCP-set data structures
 * ============================================================================ */

typedef struct {
    char          *name;
    char          *mcp_name;           /* NULL if all-electron */
    bool           spherical;
    GintAtomBasis *by_z[MAX_Z + 1];    /* owned; NULL if element not present */
} LoadedBasisSet;

typedef struct {
    char           *name;
    GintMcpAtomDef *by_z[MAX_Z + 1];   /* owned; NULL if element not present */
} LoadedMcpSet;

typedef struct {
    char *name;
    char *filename;
} IndexEntry;

struct GintBasisDB {
    char            *root_dir;
    IndexEntry      *index;
    int              n_index;
    LoadedBasisSet **bases;
    int              n_bases;
    LoadedMcpSet   **mcps;
    int              n_mcps;
};

static void free_basis_set(LoadedBasisSet *bs) {
    if (!bs) return;
    free(bs->name);
    free(bs->mcp_name);
    for (int z = 0; z <= MAX_Z; z++) {
        GintAtomBasis *ab = bs->by_z[z];
        if (!ab) continue;
        GintRawShell *shs = (GintRawShell *)ab->shells;
        for (int i = 0; i < ab->n_shells; i++) {
            free((double *)shs[i].exp);
            free((double *)shs[i].coef);
        }
        free(shs);
        free(ab);
    }
    free(bs);
}

static void free_mcp_set(LoadedMcpSet *ms) {
    if (!ms) return;
    free(ms->name);
    for (int z = 0; z <= MAX_Z; z++) {
        GintMcpAtomDef *d = ms->by_z[z];
        if (!d) continue;
        free((char *)d->name);
        free((GintMcpLocalTerm *)d->local_terms);
        GintMcpCoreOrb *cs = (GintMcpCoreOrb *)d->core_orbs;
        for (int i = 0; i < d->n_core; i++) {
            free((double *)cs[i].exp);
            free((double *)cs[i].coef);
        }
        free(cs);
        free(d);
    }
    free(ms);
}

/* ============================================================================
 * 3. Basis name canonicalization & alias mapping
 * ============================================================================ */

static const char *resolve_alias(const char *raw, char *buf, size_t n) {
    static const struct { const char *alias; const char *canon; } ALIASES[] = {
        { "6-31G(d)",      "6-31G*"       },
        { "6-31G(d,p)",    "6-31G**"      },
        { "6-31+G(d)",     "6-31+G*"      },
        { "6-31+G(d,p)",   "6-31++G**"    },
        { "6-31++G(d,p)",  "6-31++G**"    },
        { "6-311G(d)",     "6-311G*"      },
        { "6-311G(d,p)",   "6-311G**"     },
        { "6-311+G(d)",    "6-311+G*"     },
        { "6-311++G(d,p)", "6-311++G**"   },
        { "CCD",           "cc-pVDZ"      },
        { "CCT",           "cc-pVTZ"      },
        { "CCQ",           "cc-pVQZ"      },
        { "CC5",           "cc-pV5Z"      },
        { "ACCD",          "aug-cc-pVDZ"  },
        { "ACCT",          "aug-cc-pVTZ"  },
        { "ACCQ",          "aug-cc-pVQZ"  },
        { "ACC5",          "aug-cc-pV5Z"  },
        { "CCDC",          "cc-pCVDZ"     },
        { "CCTC",          "cc-pCVTZ"     },
        { "CCQC",          "cc-pCVQZ"     },
        { "ACCDC",         "aug-cc-pCVDZ" },
        { "ACCTC",         "aug-cc-pCVTZ" },
        { "ACCQC",         "aug-cc-pCVQZ" },
        { "PC0",           "pc-0"         },
        { "PC1",           "pc-1"         },
        { "PC2",           "pc-2"         },
        { "PC3",           "pc-3"         },
        { "APCSEG-0",      "aug-pcseg-0"  },
        { "APCSEG-1",      "aug-pcseg-1"  },
        { "APCSEG-2",      "aug-pcseg-2"  },
        { "APCSEG-3",      "aug-pcseg-3"  },
        { "STO3G",         "STO-3G"       },
        { "STO2G",         "STO-2G"       },
        { "STO6G",         "STO-6G"       },
        { NULL, NULL }
    };
    for (int i = 0; ALIASES[i].alias; i++) {
        if (ci_eq(raw, ALIASES[i].alias)) {
            snprintf(buf, n, "%s", ALIASES[i].canon);
            return buf;
        }
    }
    snprintf(buf, n, "%s", raw);
    return buf;
}

static void make_safe_stem(const char *name, char *out, size_t n) {
    size_t j = 0;
    for (size_t i = 0; name[i] && j + 2 < n; i++) {
        if (name[i] == '*') {
            out[j++] = '_'; out[j++] = 's';
        } else if (name[i] == '+') {
            out[j++] = '_'; out[j++] = 'p';
        } else if (name[i] == '/') {
            out[j++] = '_';
        } else {
            out[j++] = name[i];
        }
    }
    out[j] = '\0';
}

/* ============================================================================
 * 4. .gbas and .gmcp parsers
 * ============================================================================ */

static int next_nonempty_line(FILE *fp, char *line, size_t n) {
    while (fgets(line, (int)n, fp)) {
        char *p = line;
        while (*p && isspace((unsigned char)*p)) p++;
        if (*p == '\0' || *p == '#') continue;
        return 1;
    }
    return 0;
}

static LoadedBasisSet *parse_gbas_file(const char *path, char *err_buf, size_t err_len) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        if (err_buf) snprintf(err_buf, err_len, "Cannot open basis file: %s", path);
        return NULL;
    }

    char line[512];
    int ver = 0;
    if (!next_nonempty_line(fp, line, sizeof(line)) ||
        sscanf(line, "gintbas %d", &ver) != 1 || ver != 1) {
        if (err_buf) snprintf(err_buf, err_len, "Invalid gintbas header in %s", path);
        fclose(fp);
        return NULL;
    }

    LoadedBasisSet *bs = (LoadedBasisSet *)calloc(1, sizeof(LoadedBasisSet));
    if (!bs) { fclose(fp); return NULL; }

    while (next_nonempty_line(fp, line, sizeof(line))) {
        char kw[64];
        if (sscanf(line, "%63s", kw) != 1) continue;

        if (strcmp(kw, "name") == 0) {
            char val[128];
            if (sscanf(line, "%*s %127s", val) == 1) {
                free(bs->name);
                bs->name = dup_str(val);
            }
        } else if (strcmp(kw, "kind") == 0 || strcmp(kw, "source") == 0) {
            /* informational */
        } else if (strcmp(kw, "mcp") == 0) {
            char val[128];
            if (sscanf(line, "%*s %127s", val) == 1) {
                free(bs->mcp_name);
                bs->mcp_name = ci_eq(val, "none") ? NULL : dup_str(val);
            }
        } else if (strcmp(kw, "spherical") == 0) {
            int sp = 0;
            if (sscanf(line, "%*s %d", &sp) == 1) bs->spherical = (sp != 0);
        } else if (strcmp(kw, "element") == 0) {
            char sym[16];
            int z = 0, nsh = 0;
            if (sscanf(line, "%*s %15s %d %d", sym, &z, &nsh) != 3 ||
                z < 1 || z > MAX_Z || nsh <= 0) {
                if (err_buf) snprintf(err_buf, err_len, "Bad element header in %s: %s", path, line);
                free_basis_set(bs); fclose(fp); return NULL;
            }
            GintAtomBasis *ab = (GintAtomBasis *)calloc(1, sizeof(GintAtomBasis));
            GintRawShell *shs = (GintRawShell *)calloc((size_t)nsh, sizeof(GintRawShell));
            if (!ab || !shs) {
                free(ab); free(shs); free_basis_set(bs); fclose(fp); return NULL;
            }
            ab->z_atomic = z;
            ab->n_shells = nsh;
            ab->shells   = shs;
            if (bs->by_z[z]) {
                /* replace duplicate if any */
                GintRawShell *old = (GintRawShell *)bs->by_z[z]->shells;
                for (int k = 0; k < bs->by_z[z]->n_shells; k++) {
                    free((double *)old[k].exp);
                    free((double *)old[k].coef);
                }
                free(old); free(bs->by_z[z]);
            }
            bs->by_z[z] = ab;

            for (int s = 0; s < nsh; s++) {
                int l = 0, np = 0;
                if (!next_nonempty_line(fp, line, sizeof(line)) ||
                    sscanf(line, "shell %d %d", &l, &np) != 2 || l < 0 || np <= 0) {
                    if (err_buf) snprintf(err_buf, err_len,
                        "Bad shell header for Z=%d in %s", z, path);
                    free_basis_set(bs); fclose(fp); return NULL;
                }
                double *ex = (double *)malloc((size_t)np * sizeof(double));
                double *co = (double *)malloc((size_t)np * sizeof(double));
                if (!ex || !co) {
                    free(ex); free(co); free_basis_set(bs); fclose(fp); return NULL;
                }
                shs[s].l      = l;
                shs[s].nprim  = np;
                shs[s].exp    = ex;
                shs[s].coef   = co;
                shs[s].is_raw = true;
                for (int p = 0; p < np; p++) {
                    if (!next_nonempty_line(fp, line, sizeof(line)) ||
                        sscanf(line, "%lf %lf", &ex[p], &co[p]) != 2) {
                        if (err_buf) snprintf(err_buf, err_len,
                            "Bad primitive for Z=%d shell %d in %s", z, s, path);
                        free_basis_set(bs); fclose(fp); return NULL;
                    }
                }
            }
        }
    }

    fclose(fp);
    if (!bs->name) {
        if (err_buf) snprintf(err_buf, err_len, "Missing 'name' in %s", path);
        free_basis_set(bs);
        return NULL;
    }
    return bs;
}

static LoadedMcpSet *parse_gmcp_file(const char *path, char *err_buf, size_t err_len) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        if (err_buf) snprintf(err_buf, err_len, "Cannot open MCP file: %s", path);
        return NULL;
    }

    char line[512];
    int ver = 0;
    if (!next_nonempty_line(fp, line, sizeof(line)) ||
        sscanf(line, "gintmcp %d", &ver) != 1 || ver != 1) {
        if (err_buf) snprintf(err_buf, err_len, "Invalid gintmcp header in %s", path);
        fclose(fp);
        return NULL;
    }

    LoadedMcpSet *ms = (LoadedMcpSet *)calloc(1, sizeof(LoadedMcpSet));
    if (!ms) { fclose(fp); return NULL; }

    while (next_nonempty_line(fp, line, sizeof(line))) {
        char kw[64];
        if (sscanf(line, "%63s", kw) != 1) continue;

        if (strcmp(kw, "name") == 0) {
            char val[128];
            if (sscanf(line, "%*s %127s", val) == 1) {
                free(ms->name);
                ms->name = dup_str(val);
            }
        } else if (strcmp(kw, "source") == 0) {
            /* informational */
        } else if (strcmp(kw, "element") == 0) {
            char sym[16];
            int z = 0, nloc = 0, ncor = 0;
            double zeff = 0.0;
            if (sscanf(line, "%*s %15s %d %lf %d %d", sym, &z, &zeff, &nloc, &ncor) != 5 ||
                z < 1 || z > MAX_Z || nloc < 0 || ncor < 0) {
                if (err_buf) snprintf(err_buf, err_len, "Bad element header in %s", path);
                free_mcp_set(ms); fclose(fp); return NULL;
            }
            GintMcpAtomDef *d = (GintMcpAtomDef *)calloc(1, sizeof(GintMcpAtomDef));
            GintMcpLocalTerm *locs = nloc > 0
                ? (GintMcpLocalTerm *)calloc((size_t)nloc, sizeof(GintMcpLocalTerm)) : NULL;
            GintMcpCoreOrb *cors = ncor > 0
                ? (GintMcpCoreOrb *)calloc((size_t)ncor, sizeof(GintMcpCoreOrb)) : NULL;
            if (!d || (nloc > 0 && !locs) || (ncor > 0 && !cors)) {
                free(d); free(locs); free(cors); free_mcp_set(ms); fclose(fp); return NULL;
            }
            char ename[128];
            snprintf(ename, sizeof(ename), "%s-%s", ms->name ? ms->name : "MCP", sym);
            d->name              = dup_str(ename);
            d->z_atomic          = z;
            d->z_eff             = zeff;
            d->scale_by_neg_zeff = true;
            d->core_raw_coef     = true;
            d->n_local           = nloc;
            d->local_terms       = locs;
            d->n_core            = ncor;
            d->core_orbs         = cors;
            ms->by_z[z]          = d;

            for (int k = 0; k < nloc; k++) {
                if (!next_nonempty_line(fp, line, sizeof(line)) ||
                    sscanf(line, "local %d %lf %lf",
                           &locs[k].n_power, &locs[k].coeff, &locs[k].alpha) != 3) {
                    if (err_buf) snprintf(err_buf, err_len,
                        "Bad local term %d for Z=%d in %s", k, z, path);
                    free_mcp_set(ms); fclose(fp); return NULL;
                }
            }
            for (int c = 0; c < ncor; c++) {
                int l = 0, np = 0;
                double bsh = 0.0;
                if (!next_nonempty_line(fp, line, sizeof(line)) ||
                    sscanf(line, "core %d %lf %d", &l, &bsh, &np) != 3 || l < 0 || np <= 0) {
                    if (err_buf) snprintf(err_buf, err_len,
                        "Bad core header %d for Z=%d in %s", c, z, path);
                    free_mcp_set(ms); fclose(fp); return NULL;
                }
                double *ex = (double *)malloc((size_t)np * sizeof(double));
                double *co = (double *)malloc((size_t)np * sizeof(double));
                if (!ex || !co) {
                    free(ex); free(co); free_mcp_set(ms); fclose(fp); return NULL;
                }
                cors[c].l       = l;
                cors[c].b_shift = bsh;
                cors[c].nprim   = np;
                cors[c].exp     = ex;
                cors[c].coef    = co;
                for (int p = 0; p < np; p++) {
                    if (!next_nonempty_line(fp, line, sizeof(line)) ||
                        sscanf(line, "%lf %lf", &ex[p], &co[p]) != 2) {
                        if (err_buf) snprintf(err_buf, err_len,
                            "Bad core prim %d for Z=%d in %s", p, z, path);
                        free_mcp_set(ms); fclose(fp); return NULL;
                    }
                }
            }
        }
    }

    fclose(fp);
    if (!ms->name) {
        if (err_buf) snprintf(err_buf, err_len, "Missing 'name' in %s", path);
        free_mcp_set(ms);
        return NULL;
    }
    return ms;
}

/* ============================================================================
 * 5. Database management & lazy loading
 * ============================================================================ */

static void load_index(GintBasisDB *db) {
    char path[1024];
    snprintf(path, sizeof(path), "%s/basis/INDEX", db->root_dir);
    FILE *fp = fopen(path, "r");
    if (!fp) return;
    char line[512];
    int cap = 64;
    db->index = (IndexEntry *)malloc((size_t)cap * sizeof(IndexEntry));
    while (next_nonempty_line(fp, line, sizeof(line))) {
        char nm[128], fn[128];
        if (sscanf(line, "%127s %127s", nm, fn) == 2) {
            if (db->n_index >= cap) {
                cap *= 2;
                db->index = (IndexEntry *)realloc(db->index, (size_t)cap * sizeof(IndexEntry));
            }
            db->index[db->n_index].name     = dup_str(nm);
            db->index[db->n_index].filename = dup_str(fn);
            db->n_index++;
        }
    }
    fclose(fp);
}

GintBasisDB *gint_basis_db_open(const char *tables_dir) {
    const char *dir = tables_dir;
    if (!dir || !dir[0]) {
        const char *env = getenv("GINT_DATA_DIR");
        dir = (env && env[0]) ? env : "tables";
    }
    GintBasisDB *db = (GintBasisDB *)calloc(1, sizeof(GintBasisDB));
    if (!db) return NULL;
    db->root_dir = dup_str(dir);
    load_index(db);
    return db;
}

void gint_basis_db_close(GintBasisDB *db) {
    if (!db) return;
    free(db->root_dir);
    for (int i = 0; i < db->n_index; i++) {
        free(db->index[i].name);
        free(db->index[i].filename);
    }
    free(db->index);
    for (int i = 0; i < db->n_bases; i++) free_basis_set(db->bases[i]);
    free(db->bases);
    for (int i = 0; i < db->n_mcps; i++) free_mcp_set(db->mcps[i]);
    free(db->mcps);
    free(db);
}

static void register_basis_set(GintBasisDB *db, LoadedBasisSet *bs) {
    for (int i = 0; i < db->n_bases; i++) {
        if (ci_eq(db->bases[i]->name, bs->name)) {
            free_basis_set(db->bases[i]);
            db->bases[i] = bs;
            return;
        }
    }
    db->bases = (LoadedBasisSet **)realloc(
        db->bases, (size_t)(db->n_bases + 1) * sizeof(LoadedBasisSet *));
    db->bases[db->n_bases++] = bs;
}

static void register_mcp_set(GintBasisDB *db, LoadedMcpSet *ms) {
    for (int i = 0; i < db->n_mcps; i++) {
        if (ci_eq(db->mcps[i]->name, ms->name)) {
            free_mcp_set(db->mcps[i]);
            db->mcps[i] = ms;
            return;
        }
    }
    db->mcps = (LoadedMcpSet **)realloc(
        db->mcps, (size_t)(db->n_mcps + 1) * sizeof(LoadedMcpSet *));
    db->mcps[db->n_mcps++] = ms;
}

int gint_basis_db_load_gbas(GintBasisDB *db, const char *gbas_path,
                            char *err_buf, size_t err_len) {
    if (!db || !gbas_path) return -1;
    LoadedBasisSet *bs = parse_gbas_file(gbas_path, err_buf, err_len);
    if (!bs) return -1;
    register_basis_set(db, bs);
    return 0;
}

int gint_basis_db_load_gmcp(GintBasisDB *db, const char *gmcp_path,
                            char *err_buf, size_t err_len) {
    if (!db || !gmcp_path) return -1;
    LoadedMcpSet *ms = parse_gmcp_file(gmcp_path, err_buf, err_len);
    if (!ms) return -1;
    register_mcp_set(db, ms);
    return 0;
}

static LoadedBasisSet *find_or_load_basis(GintBasisDB *db, const char *basis_name) {
    if (!db || !basis_name || !basis_name[0]) return NULL;
    char canon[128];
    resolve_alias(basis_name, canon, sizeof(canon));

    /* 1. Already cached? */
    for (int i = 0; i < db->n_bases; i++) {
        if (ci_eq(db->bases[i]->name, canon) || ci_eq(db->bases[i]->name, basis_name)) {
            return db->bases[i];
        }
    }

    /* 2. Look up exact filename in INDEX (case-insensitive) */
    char path[1024];
    for (int i = 0; i < db->n_index; i++) {
        if (ci_eq(db->index[i].name, canon) || ci_eq(db->index[i].name, basis_name)) {
            snprintf(path, sizeof(path), "%s/basis/%s", db->root_dir, db->index[i].filename);
            LoadedBasisSet *bs = parse_gbas_file(path, NULL, 0);
            if (bs) { register_basis_set(db, bs); return bs; }
        }
    }

    /* 3. Fallback: direct filename <safe_stem>.gbas (as-is and uppercase) */
    char stem[128], upper[128];
    make_safe_stem(canon, stem, sizeof(stem));
    for (size_t i = 0; i <= strlen(stem); i++) upper[i] = (char)toupper((unsigned char)stem[i]);
    const char *cands[2] = { stem, upper };
    for (int k = 0; k < 2; k++) {
        snprintf(path, sizeof(path), "%s/basis/%s.gbas", db->root_dir, cands[k]);
        LoadedBasisSet *bs = parse_gbas_file(path, NULL, 0);
        if (bs) { register_basis_set(db, bs); return bs; }
    }
    return NULL;
}

static LoadedMcpSet *find_or_load_mcp(GintBasisDB *db, const char *mcp_name) {
    if (!db || !mcp_name || !mcp_name[0] || ci_eq(mcp_name, "none")) return NULL;
    for (int i = 0; i < db->n_mcps; i++) {
        if (ci_eq(db->mcps[i]->name, mcp_name)) return db->mcps[i];
    }
    char stem[128], upper[128], path[1024];
    make_safe_stem(mcp_name, stem, sizeof(stem));
    for (size_t i = 0; i <= strlen(stem); i++) upper[i] = (char)toupper((unsigned char)stem[i]);
    const char *cands[2] = { stem, upper };
    for (int k = 0; k < 2; k++) {
        snprintf(path, sizeof(path), "%s/mcp/%s.gmcp", db->root_dir, cands[k]);
        LoadedMcpSet *ms = parse_gmcp_file(path, NULL, 0);
        if (ms) { register_mcp_set(db, ms); return ms; }
    }
    return NULL;
}

const GintAtomBasis *gint_basis_get(GintBasisDB *db, const char *basis_name, int z_atomic) {
    if (z_atomic < 1 || z_atomic > MAX_Z) return NULL;
    LoadedBasisSet *bs = find_or_load_basis(db, basis_name);
    return bs ? bs->by_z[z_atomic] : NULL;
}

bool gint_basis_is_spherical(GintBasisDB *db, const char *basis_name) {
    LoadedBasisSet *bs = find_or_load_basis(db, basis_name);
    return bs ? bs->spherical : true;
}

const char *gint_basis_mcp_name(GintBasisDB *db, const char *basis_name) {
    LoadedBasisSet *bs = find_or_load_basis(db, basis_name);
    return bs ? bs->mcp_name : NULL;
}

const GintMcpAtomDef *gint_basis_get_mcp(GintBasisDB *db, const char *mcp_name, int z_atomic) {
    if (!mcp_name || !mcp_name[0] || ci_eq(mcp_name, "none")) return NULL;
    if (z_atomic < 1 || z_atomic > MAX_Z) return NULL;
    if (db) {
        LoadedMcpSet *ms = find_or_load_mcp(db, mcp_name);
        if (ms) return ms->by_z[z_atomic]; /* NULL for H/He in MCP families */
    }
    /* Fallback to compiled-in GAMESS MCP table if tables/mcp/ is not present */
    return gint_mcp_find(mcp_name, z_atomic);
}

/* ============================================================================
 * 6. High-level molecular system builder (named, mixed, explicit)
 * ============================================================================ */

GintSystem *gint_system_create_mixed(GintBasisDB *db,
                                     int natm, const GintAtomSpec *atoms,
                                     char *err_buf, size_t err_len) {
    if (err_buf && err_len > 0) err_buf[0] = '\0';
    if (natm <= 0 || !atoms) {
        set_err(err_buf, err_len, "Invalid atom list (natm <= 0 or NULL)");
        return NULL;
    }

    /* Pass 1: resolve every atom's shell list & MCP def and count total shells */
    const GintRawShell **sh_lists = (const GintRawShell **)calloc((size_t)natm, sizeof(GintRawShell *));
    int *sh_counts = (int *)calloc((size_t)natm, sizeof(int));
    const GintMcpAtomDef **atom_mcps = (const GintMcpAtomDef **)calloc((size_t)natm, sizeof(GintMcpAtomDef *));
    double *atm_chg = (double *)malloc((size_t)natm * sizeof(double));
    double *atm_xyz = (double *)malloc((size_t)(natm * 3) * sizeof(double));
    if (!sh_lists || !sh_counts || !atom_mcps || !atm_chg || !atm_xyz) {
        free(sh_lists); free(sh_counts); free(atom_mcps); free(atm_chg); free(atm_xyz);
        set_err(err_buf, err_len, "Out of memory");
        return NULL;
    }

    int total_shells = 0;
    bool any_mcp = false;
    bool any_sph = false;
    bool any_cart = false;

    for (int a = 0; a < natm; a++) {
        int z = atoms[a].z_atomic;
        if (z < 1 || z > MAX_Z) {
            if (err_buf) snprintf(err_buf, err_len, "Invalid atomic number Z=%d at atom %d", z, a);
            goto fail;
        }
        atm_chg[a] = (double)z;
        atm_xyz[3 * a + 0] = atoms[a].xyz[0];
        atm_xyz[3 * a + 1] = atoms[a].xyz[1];
        atm_xyz[3 * a + 2] = atoms[a].xyz[2];

        const char *auto_mcp = NULL;
        if (atoms[a].basis_name && atoms[a].basis_name[0]) {
            LoadedBasisSet *bs = find_or_load_basis(db, atoms[a].basis_name);
            if (!bs) {
                if (err_buf) snprintf(err_buf, err_len,
                    "Basis set '%s' not found in database (atom %d)",
                    atoms[a].basis_name, a);
                goto fail;
            }
            const GintAtomBasis *ab = bs->by_z[z];
            if (!ab) {
                if (err_buf) snprintf(err_buf, err_len,
                    "Element %s (Z=%d) is not available in basis set '%s'",
                    gint_elem_symbol(z), z, bs->name);
                goto fail;
            }
            sh_lists[a]  = ab->shells;
            sh_counts[a] = ab->n_shells;
            auto_mcp     = bs->mcp_name;
            if (bs->spherical) any_sph = true; else any_cart = true;
        } else {
            if (atoms[a].n_explicit_shells <= 0 || !atoms[a].explicit_shells) {
                if (err_buf) snprintf(err_buf, err_len,
                    "Atom %d has neither basis_name nor explicit_shells", a);
                goto fail;
            }
            sh_lists[a]  = atoms[a].explicit_shells;
            sh_counts[a] = atoms[a].n_explicit_shells;
            any_sph = true;
        }
        total_shells += sh_counts[a];

        /* Resolve MCP for this atom */
        if (atoms[a].explicit_mcp) {
            atom_mcps[a] = atoms[a].explicit_mcp;
        } else if (atoms[a].mcp_name) {
            if (!ci_eq(atoms[a].mcp_name, "none")) {
                atom_mcps[a] = gint_basis_get_mcp(db, atoms[a].mcp_name, z);
            }
        } else if (auto_mcp) {
            atom_mcps[a] = gint_basis_get_mcp(db, auto_mcp, z);
        }
        if (atom_mcps[a]) any_mcp = true;
    }

    /* Pass 2: assemble GintMol, optional GintMcpMol, n_elec_val, e_nuc */
    GintMol *mol = gint_mol_create(natm, atm_chg, atm_xyz, total_shells);
    if (!mol) {
        set_err(err_buf, err_len, "gint_mol_create failed");
        goto fail;
    }

    int ish = 0;
    for (int a = 0; a < natm; a++) {
        for (int s = 0; s < sh_counts[a]; s++) {
            const GintRawShell *rs = &sh_lists[a][s];
            int rc = rs->is_raw
                ? gint_mol_set_shell_raw(mol, ish, a, rs->l, rs->nprim, rs->exp, rs->coef, true)
                : gint_mol_set_shell(mol, ish, a, rs->l, rs->nprim, rs->exp, rs->coef);
            if (rc != 0) {
                gint_mol_destroy(mol);
                if (err_buf) snprintf(err_buf, err_len,
                    "Failed to set shell %d on atom %d", s, a);
                goto fail;
            }
            ish++;
        }
    }

    GintSystem *sys = (GintSystem *)calloc(1, sizeof(GintSystem));
    if (!sys) {
        gint_mol_destroy(mol);
        set_err(err_buf, err_len, "Out of memory");
        goto fail;
    }
    sys->mol     = mol;
    sys->use_sph = any_sph || !any_cart;

    if (any_mcp) {
        sys->mcp_mol = (GintMcpMol *)calloc(1, sizeof(GintMcpMol));
        sys->mcp_mol->natm = natm;
        sys->mcp_mol->atom_mcp = (const GintMcpAtomDef **)malloc(
            (size_t)natm * sizeof(GintMcpAtomDef *));
        memcpy(sys->mcp_mol->atom_mcp, atom_mcps, (size_t)natm * sizeof(GintMcpAtomDef *));
    }

    /* Compute valence electron count and effective nuclear repulsion */
    double n_val = 0.0;
    for (int a = 0; a < natm; a++) {
        double za = atom_mcps[a] ? atom_mcps[a]->z_eff : (double)atoms[a].z_atomic;
        n_val += za;
        for (int b = a + 1; b < natm; b++) {
            double zb = atom_mcps[b] ? atom_mcps[b]->z_eff : (double)atoms[b].z_atomic;
            double dx = atoms[a].xyz[0] - atoms[b].xyz[0];
            double dy = atoms[a].xyz[1] - atoms[b].xyz[1];
            double dz = atoms[a].xyz[2] - atoms[b].xyz[2];
            double r  = sqrt(dx * dx + dy * dy + dz * dz);
            if (r > 1.0e-12) sys->e_nuc += (za * zb) / r;
        }
    }
    sys->n_elec_val = (int)llround(n_val);

    free(atm_xyz); free(atm_chg); free(atom_mcps); free(sh_counts); free(sh_lists);
    return sys;

fail:
    free(atm_xyz); free(atm_chg); free(atom_mcps); free(sh_counts); free(sh_lists);
    return NULL;
}

GintSystem *gint_system_create(GintBasisDB *db,
                               int natm, const int *atm_z, const double *atm_xyz,
                               const char *basis_name,
                               char *err_buf, size_t err_len) {
    if (natm <= 0 || !atm_z || !atm_xyz || !basis_name) {
        set_err(err_buf, err_len, "Invalid arguments to gint_system_create");
        return NULL;
    }
    GintAtomSpec *specs = (GintAtomSpec *)calloc((size_t)natm, sizeof(GintAtomSpec));
    if (!specs) return NULL;
    for (int a = 0; a < natm; a++) {
        specs[a].z_atomic   = atm_z[a];
        specs[a].xyz[0]     = atm_xyz[3 * a + 0];
        specs[a].xyz[1]     = atm_xyz[3 * a + 1];
        specs[a].xyz[2]     = atm_xyz[3 * a + 2];
        specs[a].basis_name = basis_name;
    }
    GintSystem *sys = gint_system_create_mixed(db, natm, specs, err_buf, err_len);
    free(specs);
    return sys;
}

GintSystem *gint_system_create_by_sym(GintBasisDB *db,
                                      int natm, const char *const *atm_sym,
                                      const double *atm_xyz,
                                      const char *basis_name,
                                      char *err_buf, size_t err_len) {
    if (natm <= 0 || !atm_sym || !atm_xyz || !basis_name) {
        set_err(err_buf, err_len, "Invalid arguments to gint_system_create_by_sym");
        return NULL;
    }
    int *zs = (int *)malloc((size_t)natm * sizeof(int));
    if (!zs) return NULL;
    for (int a = 0; a < natm; a++) {
        zs[a] = gint_elem_z(atm_sym[a]);
        if (zs[a] <= 0) {
            if (err_buf) snprintf(err_buf, err_len,
                "Unknown element symbol '%s' at atom %d",
                atm_sym[a] ? atm_sym[a] : "(null)", a);
            free(zs);
            return NULL;
        }
    }
    GintSystem *sys = gint_system_create(db, natm, zs, atm_xyz, basis_name, err_buf, err_len);
    free(zs);
    return sys;
}

void gint_system_destroy(GintSystem *sys) {
    if (!sys) return;
    if (sys->mcp_mol) {
        free(sys->mcp_mol->atom_mcp);
        free(sys->mcp_mol);
    }
    gint_mol_destroy(sys->mol);
    free(sys);
}
