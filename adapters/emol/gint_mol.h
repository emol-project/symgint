/*
 * ============================================================================
 * gint_mol.h  --  EMOL / libcint-compatible C adapter API for libgint_c
 * ============================================================================
 *
 * Drop-in replacement for the legacy fint_capi.h, with exact normalization
 * matching molint_libcint.c and extsrc/dftxc/dft_xc_common.c in both
 * Cartesian (GINT_CART) and Spherical (GINT_SPH) modes.
 *
 * Input convention (emol):
 *   prim_coe[i] = raw_coef * N_axial(l, alpha)
 *               = raw_coef * gto_norm(l, alpha) * sqrt((2l+1)/(4*pi))
 *
 * Output buffer layout (flat 1D, column-major, ip fastest):
 *   1E:  buf[jp * nci + ip]
 *   2E:  buf[((lp * ncc + kp) * ncb + jp) * nca + ip]
 *
 * Shell indices are 0-based.
 * ============================================================================
 */
#ifndef GINT_MOL_H
#define GINT_MOL_H

#include "gint.h"
#include "gint_mcp.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GINT_CART 0
#define GINT_SPH  1

/* Legacy macro kept for compatibility with molint_libgint.c (g-shell = 15*15) */
#define GINT_MAX_CART 225

void gint_mol_init(
    int           numb_atom,
    int           numb_shell,
    int           numb_prim,
    const int    *shel_lqn,
    const int    *shel_tem,
    const int    *shel_atm,
    const int    *shel_add,
    const double *atom_charg,
    const double *atom_xyz,
    const double *prim_exp,
    const double *prim_coe,
    int           angular_type);

void gint_mol_finalize(void);

int  gint_mol_shell_comp(int ish);
int  gint_mol_shell_lqn(int ish);
int  gint_mol_natm(void);

/* 1E S, T, V (any buffer may be NULL) */
void gint_mol_1e_stv(double *sbuf, double *tbuf, double *vbuf,
                     int ish, int jsh);

/* Raw nuclear attraction: buf[k * nci * ncj + jp * nci + ip] */
void gint_mol_1e_vnuc_raw(double *buf, int ish, int jsh);

/* Dipole moment around origin[3]: buf[comp * nci * ncj + jp * nci + ip], comp=0..2 */
void gint_mol_1e_dipole(double *buf, const double origin[3], int ish, int jsh);

/* 2E repulsion integral (ish jsh | ksh lsh) */
void gint_mol_2e(double *buf, int ish, int jsh, int ksh, int lsh);

/* In-place 2E transpose: GINT col-major -> EMOL row-major */
void gint_mol_2e_transpose(double *buf, int nca, int ncb, int ncc, int ncd);

/* Optional MCP binding onto current molecular state */
void gint_mol_set_mcp(const GintMcpAtomDef *const *atom_mcp);
void gint_mol_1e_mcp(double *vbuf, int ish, int jsh);

#ifdef __cplusplus
}
#endif

#endif /* GINT_MOL_H */
