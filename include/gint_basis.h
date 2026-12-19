/*
 * ============================================================================
 * gint_basis.h  --  Standalone basis-set & MCP file-table database for libgint_c
 * ============================================================================
 * Enables using libgint_c as a standalone integral library (similar to libcint)
 * with BOTH:
 *   1. File-table named basis sets & MCPs stored in tables/basis/<name>.gbas
 *      and tables/mcp/<name>.gmcp (e.g., STO-3G, Sapporo-*-2012 imported from
 *      Basis Set Exchange via tools/bse2gbas.py or tools/fetch_bse_sapporo.py,
 *      or user-supplied local tables).
 *      MCP basis sets automatically attach the corresponding core potentials
 *      for heavy atoms while keeping light atoms (H, He) all-electron.
 *   2. Explicit input: pass user-supplied raw/bare shells (GintRawShell),
 *      explicit GintMcpAtomDef structs, or load custom .gbas / .gmcp files,
 *      freely mixed per atom.
 * ============================================================================
 */
#ifndef GINT_BASIS_H
#define GINT_BASIS_H

#include "gint.h"
#include "gint_mcp.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * 1. Explicit Shell & Per-Element Basis Structures
 * ============================================================================ */

/* Single shell definition for explicit input or file-table entries */
typedef struct {
    int           l;       /* angular momentum: 0=s, 1=p, 2=d, 3=f, ... */
    int           nprim;   /* number of Gaussian primitives >= 1 */
    const double *exp;     /* [nprim] Gaussian exponents alpha_p > 0 */
    const double *coef;    /* [nprim] contraction coefficients */
    bool          is_raw;  /* true: standard GAMESS/BSE coefs for unit-normalized
                              primitives (auto radial-renormalized on build);
                              false: bare-monomial coefs passed through directly */
} GintRawShell;

/* Basis set definition for a single element (Z) */
typedef struct {
    int                 z_atomic;
    int                 n_shells;
    const GintRawShell *shells;
} GintAtomBasis;

/* Helper: set a shell on GintMol from standard GAMESS/BSE raw contraction
 * coefficients (normalizing each primitive and optionally renormalizing the
 * contracted radial function). */
int gint_mol_set_shell_raw(GintMol *mol, int ish, int atm_idx, int l,
                           int nprim, const double *exp,
                           const double *raw_coef, bool renorm);

/* Element symbol <-> atomic number utilities ("Fe" <-> 26, case-insensitive) */
int         gint_elem_z(const char *symbol);
const char *gint_elem_symbol(int z_atomic);

/* ============================================================================
 * 2. File-Table Database (tables/basis/<name>.gbas & tables/mcp/<name>.gmcp)
 * ============================================================================ */

typedef struct GintBasisDB GintBasisDB;

/* Open a basis/MCP table database rooted at tables_dir (containing basis/ and
 * mcp/ subdirectories). If tables_dir is NULL, checks env GINT_DATA_DIR and
 * falls back to "tables". Returns a valid DB handle even if no files are on
 * disk yet (explicit files / built-in MCPs still work). */
GintBasisDB *gint_basis_db_open(const char *tables_dir);
void         gint_basis_db_close(GintBasisDB *db);

/* Explicitly load a custom .gbas or .gmcp file into the database (overrides or
 * registers by its internal `name` field). Returns 0 on success, -1 on error. */
int gint_basis_db_load_gbas(GintBasisDB *db, const char *gbas_path,
                            char *err_buf, size_t err_len);
int gint_basis_db_load_gmcp(GintBasisDB *db, const char *gmcp_path,
                            char *err_buf, size_t err_len);

/* Query basis set for element Z (resolves aliases like "6-31G*", "6-31G(d)",
 * "cc-pVDZ", "CCD", "MCP-TZP", case-insensitively). Returns NULL if not found. */
const GintAtomBasis *gint_basis_get(GintBasisDB *db, const char *basis_name,
                                    int z_atomic);

/* Query recommended spherical flag (true for cc-pV*Z, SPK-*, MCP-*, etc.) and
 * associated MCP name (NULL if all-electron basis). */
bool        gint_basis_is_spherical(GintBasisDB *db, const char *basis_name);
const char *gint_basis_mcp_name(GintBasisDB *db, const char *basis_name);

/* Query MCP core potential for element Z from tables/mcp/<name>.gmcp (with
 * fallback to compiled-in gint_mcp_find() table). Returns NULL if all-electron
 * for this element (e.g. H, He in MCP-TZP) or not found. */
const GintMcpAtomDef *gint_basis_get_mcp(GintBasisDB *db, const char *mcp_name,
                                         int z_atomic);

/* ============================================================================
 * 3. High-Level Molecular System Builder (Named, Mixed, or Explicit)
 * ============================================================================ */

/* Per-atom specification allowing free mixing of named tables and explicit data */
typedef struct {
    int                    z_atomic;          /* atomic number Z >= 1 */
    double                 xyz[3];            /* nuclear coordinates in bohr */
    const char            *basis_name;        /* table name, or NULL for explicit_shells */
    const char            *mcp_name;          /* optional MCP override; NULL = auto from basis_name
                                                 use "none" to force all-electron */
    /* Explicit input (used when basis_name == NULL or explicit_mcp != NULL) */
    int                    n_explicit_shells;
    const GintRawShell    *explicit_shells;
    const GintMcpAtomDef  *explicit_mcp;      /* non-NULL overrides table MCP */
} GintAtomSpec;

/* Assembled molecular system ready for gint_1e_*, gint_mcp_*, gint_2e_*, gint_sym_* */
typedef struct {
    GintMol    *mol;         /* geometry + contracted GTO shells */
    GintMcpMol *mcp_mol;     /* non-NULL if >= 1 atom carries an MCP, else NULL */
    bool        use_sph;     /* true if all/any spherical basis recommended */
    int         n_elec_val;  /* total valence electrons = sum_A Z_eff,A */
    double      e_nuc;       /* nuclear repulsion sum_{A<B} Z_eff,A Z_eff,B / R_AB */
} GintSystem;

/* Build system using a single basis name for every atom (e.g. "6-31G*",
 * "cc-pVDZ", "SPK-TZP", "MCP-TZP", "ZFK3-DK3"). Coordinates in bohr.
 * Returns NULL on error and writes diagnostic message into err_buf. */
GintSystem *gint_system_create(GintBasisDB *db,
                               int natm, const int *atm_z, const double *atm_xyz,
                               const char *basis_name,
                               char *err_buf, size_t err_len);

/* Same as gint_system_create, accepting element symbols (e.g. {"O","H","H"}). */
GintSystem *gint_system_create_by_sym(GintBasisDB *db,
                                      int natm, const char *const *atm_sym,
                                      const double *atm_xyz,
                                      const char *basis_name,
                                      char *err_buf, size_t err_len);

/* Build system with per-atom basis/MCP selection and/or explicit shell/MCP data. */
GintSystem *gint_system_create_mixed(GintBasisDB *db,
                                     int natm, const GintAtomSpec *atoms,
                                     char *err_buf, size_t err_len);

void gint_system_destroy(GintSystem *sys);

#ifdef __cplusplus
}
#endif

#endif /* GINT_BASIS_H */
