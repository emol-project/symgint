/*
 * ============================================================================
 * gint_mcp.h  --  Model Core Potential (MCP) API for GINT
 * ============================================================================
 *
 * Supports Sakai-Miyoshi / GAMESS-US style Model Core Potentials:
 *
 *   V_MCP(r) = sum_C [
 *       -Z_eff,C / r_C
 *       + sum_k  A_{C,k} * r_C^(n_{C,k} - 1) * exp(-alpha_{C,k} * r_C^2)
 *       + sum_c  B_{C,c} * sum_{m=-l_c}^{l_c} |psi_{C,c,m}><psi_{C,c,m}|
 *   ]
 *
 * Notes on sign & factor conventions:
 *   - Standard GAMESS US MCP local potential is written as:
 *       V_loc(r) = -(Z_eff / r) * (1 + sum_k A_k * r^{n_k} * exp(-alpha_k * r^2))
 *     where n_k = 0 gives (1/r) exp(-alpha r^2) [original GINT FVALUM NMPOT=0]
 *     and   n_k = 1 gives        exp(-alpha r^2) [original GINT FVALUM NMPOT=1].
 *   - Here each local term stores (n_power, coeff, alpha) and the flag
 *     `scale_by_neg_zeff` on GintMcpAtomDef specifies whether `coeff` is
 *     the dimensionless GAMESS A_k (multiplied by -Z_eff automatically)
 *     or already includes the full prefactor (like original FVALUM COEFA).
 *   - Core orbitals psi_{C,c,m} are spherical GTOs (2*l_c + 1 components)
 *     with radial contraction coefficients (either raw normalized-primitive
 *     coefficients with `core_raw_coef = true`, or bare-monomial coefficients).
 * ============================================================================
 */
#ifndef GINT_MCP_H
#define GINT_MCP_H

#include "gint.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Local Gaussian-screened potential term */
typedef struct {
    int    n_power;    /* 0: r^{-1} exp(-a r^2), 1: exp(-a r^2), 2: r exp(-a r^2), ... */
    double coeff;      /* A_k (see GintMcpAtomDef::scale_by_neg_zeff) */
    double alpha;      /* Gaussian exponent alpha_k > 0 */
} GintMcpLocalTerm;

/* Core orbital shell for non-local projection operator B_c * sum_m |psi_cm><psi_cm| */
typedef struct {
    int           l;         /* angular momentum of core orbital (0=s, 1=p, 2=d, 3=f, ...) */
    double        b_shift;   /* level-shift constant B_c (typically -2 * eps_c > 0) */
    int           nprim;     /* number of primitive Gaussians */
    const double *exp;       /* [nprim] exponents */
    const double *coef;      /* [nprim] contraction coefficients */
} GintMcpCoreOrb;

/*
 * MCP definition for a single atom type / named MCP basis set.
 * Designed so GAMESS-US MCP tables can be pasted directly as static const structs.
 */
typedef struct {
    const char             *name;              /* e.g. "MCP-DZP-Fe", "TEST-MCP-H" */
    int                     z_atomic;          /* nuclear atomic number Z */
    double                  z_eff;             /* effective core charge Z_eff = Z - N_core */
    bool                    scale_by_neg_zeff; /* true: term = -Z_eff * coeff * r^(n-1) exp(-a r^2)
                                                  false: term = coeff * r^(n-1) exp(-a r^2) */
    bool                    core_raw_coef;     /* true: core coef[] are raw coefficients for
                                                  normalized primitives (GAMESS convention) */
    int                     n_local;
    const GintMcpLocalTerm *local_terms;
    int                     n_core;
    const GintMcpCoreOrb   *core_orbs;
} GintMcpAtomDef;

/* Molecular MCP assignment: maps each atom i (0..natm-1) to an MCP def (or NULL for all-electron) */
typedef struct {
    int                   natm;
    const GintMcpAtomDef **atom_mcp;  /* [natm], NULL means ordinary all-electron nucleus */
} GintMcpMol;

/* ============================================================================
 * Built-in MCP table lookup (gint_mcp_table.c)
 * ============================================================================ */

/* Find an MCP definition by GAMESS family name and atomic number or element symbol
 * (case-insensitive, e.g. gint_mcp_find("MCP-TZP", 26) or
 *  gint_mcp_find_symbol("MCP-DZP", "Fe")). Returns NULL if not found. */
const GintMcpAtomDef *gint_mcp_find(const char *family, int z_atomic);
const GintMcpAtomDef *gint_mcp_find_symbol(const char *family, const char *symbol);

/* Enumerate available MCP families (e.g. "MCP-DZP", "MCP-TZP", "ZFK3-DK3", ...) */
int                   gint_mcp_family_count(void);
const char           *gint_mcp_family_name(int index);

/* Find an MCP definition by full name "<FAMILY>-<SYMBOL>" (e.g. "MCP-DZP-Fe",
 * "DEMO-MCP-C"). Returns NULL if not found. */
const GintMcpAtomDef *gint_mcp_find_builtin(const char *name);

/* Number of unique built-in MCP definitions and indexed access */
int                   gint_mcp_builtin_count(void);
const GintMcpAtomDef *gint_mcp_builtin_at(int index);

/* ============================================================================
 * MCP Integral Evaluation (gint_mcp.c)
 * ============================================================================ */

/*
 * Single local MCP term on center Rc[3] (bare Cartesian layout buf[j*nci + i]):
 *   I_loc = <a | r_C^(n_power - 1) * exp(-alpha * r_C^2) | b>
 *
 * Generalizes Sasaki's FVALUM (which implemented n_power = 0 and n_power = 1)
 * using 3-center Gaussian product + GLAD + GINTA.
 */
void gint_mcp_local_term(const GintContext *ctx, const GintMol *mol,
                         int ish, int jsh, const double Rc[3],
                         int n_power, double alpha, double *buf);

/*
 * Local MCP contribution from one MCP atom at Rc[3] (sum over local_terms,
 * EXCLUDING the bare -Z_eff/r_C Coulomb term):
 *   buf += sum_k pref_k * <a | r_C^(n_k - 1) exp(-alpha_k r_C^2) | b>
 */
void gint_mcp_local_atom_add(const GintContext *ctx, const GintMol *mol,
                             int ish, int jsh, const double Rc[3],
                             const GintMcpAtomDef *mcp, double *buf);

/*
 * Non-local core projection contribution from one MCP atom at Rc[3]:
 *   buf += sum_c B_c * sum_{m=-l_c}^{l_c} <a | psi_{c,m}><psi_{c,m} | b>
 */
void gint_mcp_proj_atom_add(const GintContext *ctx, const GintMol *mol,
                            int ish, int jsh, const double Rc[3],
                            const GintMcpAtomDef *mcp, double *buf);

/*
 * Full MCP one-electron potential for shell pair (ish, jsh):
 *   - For atoms with atom_mcp[A] != NULL:
 *       (-Z_eff,A / r_A) + V_loc,A + V_proj,A
 *   - For all-electron atoms (atom_mcp[A] == NULL):
 *       (-Z_A / r_A)
 * Output: bare Cartesian layout buf[j*nci + i] (overwritten).
 */
void gint_mcp_1e_total(const GintContext *ctx, const GintMol *mol,
                       const GintMcpMol *mcp_mol,
                       int ish, int jsh, double *buf);

#ifdef __cplusplus
}
#endif

#endif /* GINT_MCP_H */
