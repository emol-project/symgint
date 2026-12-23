/*
 * ============================================================================
 * gint_rel.h  --  Relativistic (4-component / RKB) molecular integrals
 * ============================================================================
 * Real-valued spatial integrals over contracted Gaussian-type orbitals for
 * Restricted Kinetic Balance (RKB) 4-component Dirac-Coulomb / Gaunt / Breit
 * calculations and 2-component X2C / Breit-Pauli spin-orbit Hamiltonians.
 *
 * Conventions (atomic units, bare Cartesian monomials unless transformed):
 *   - Pauli quaternion 4-component layout: p = 0 (scalar 1), 1 (i*sigma_x),
 *     2 (i*sigma_y), 3 (i*sigma_z):
 *       <mu s | Op | nu s'> = A_0(mu,nu) delta_{s,s'}
 *                           + i sum_{k=1}^3 A_k(mu,nu) (sigma_k)_{s,s'}
 *   - Electronic coordinate derivative:
 *       d_x [(x-Xa)^n exp(-a(x-Xa)^2)] = [n (x-Xa)^(n-1) - 2a (x-Xa)^(n+1)] exp(-a(x-Xa)^2)
 *   - Gaussian finite nucleus model (xi = 3 / (2 <r^2>), in bohr^-2):
 *       rho_C(r) = (xi/pi)^(3/2) exp(-xi |r - R_C|^2)
 *       xi <= 0.0 selects the exact point nucleus limit (xi -> infinity).
 *   - All functions are pure C11, stateless, and thread-safe.
 * ============================================================================
 */
#ifndef GINT_REL_H
#define GINT_REL_H

#include "gint.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * P1. One-Electron Finite-Nucleus & Relativistic Small-Component W Integrals
 * ============================================================================
 * Output layout (column-major, bra index i fastest):
 *   scalar: buf[j * nci + i]
 *   4-comp (p = 0, 1(x), 2(y), 3(z)): buf[p * (nci * ncj) + j * nci + i]
 *   per-atom 4-comp: buf[(iatm * 4 + p) * (nci * ncj) + j * nci + i]
 * ============================================================================ */

/* Potential derivative (d/ds_x)^dx (d/ds_y)^dy (d/ds_z)^dz <a|v_C|b> at R_C,
 * with finite Gaussian nucleus exponent xi (> 0) or point nucleus (xi <= 0).
 * Positive bare potential (+v_C, without -Z_C). */
void gint_1e_pot_deriv_gauss(const GintContext *ctx, const GintPair *pair,
                             const double Rc[3], double xi,
                             int dx, int dy, int dz, double *buf);

/* Bare 1-center potential <a|v_C|b> (xi <= 0: point nucleus, xi > 0: Gaussian) */
void gint_1e_pot_center_gauss(const GintContext *ctx, const GintPair *pair,
                              const double Rc[3], double xi, double *vbuf);

/* Total nuclear attraction sum_A (-Z_A) <a|v_A|b>.
 * atm_xi: [natm] per-atom Gaussian nucleus exponent (NULL or <=0 -> point nucleus). */
void gint_1e_nuc_gauss(const GintContext *ctx, const GintMol *mol,
                       const GintPair *pair, const double *atm_xi, double *vbuf);

/* Per-atom bare potential <a|v_A|b> -> buf[iatm * (nci*ncj) + j*nci + i] */
void gint_1e_nuc_raw_gauss(const GintContext *ctx, const GintMol *mol,
                           const GintPair *pair, const double *atm_xi, double *vbuf);

/* Electric field (3 comps) and EFG (6 comps) at R_C with optional Gaussian nucleus */
void gint_1e_efield_gauss(const GintContext *ctx, const GintPair *pair,
                          const double Rc[3], double xi, double *ebuf);
void gint_1e_efg_gauss(const GintContext *ctx, const GintPair *pair,
                       const double Rc[3], double xi, double *gbuf);

/*
 * Relativistic small-component potential W = (sigma.p) v_C (sigma.p) for one center R_C:
 *   buf[0 * nci*ncj + j*nci + i] = W_0 = sum_a <d_a mu | v_C | d_a nu>
 *   buf[1 * nci*ncj + j*nci + i] = W_x = <d_y mu | v_C | d_z nu> - <d_z mu | v_C | d_y nu>
 *   buf[2 * nci*ncj + j*nci + i] = W_y = <d_z mu | v_C | d_x nu> - <d_x mu | v_C | d_z nu>
 *   buf[3 * nci*ncj + j*nci + i] = W_z = <d_x mu | v_C | d_y nu> - <d_y mu | v_C | d_x nu>
 * Positive bare potential (+v_C, without -Z_C). xi <= 0: point nucleus; xi > 0: Gaussian.
 * Recommended: build pair with gint_pair_create2(ctx, mol, ish, jsh, 1, 1).
 */
void gint_1e_spvsp_center(const GintContext *ctx, const GintPair *pair,
                          const double Rc[3], double xi, double *buf);

/* Total nuclear W = sum_A (-Z_A) W^(A) -> buf[p * (nci*ncj) + j*nci + i] (p=0..3).
 * Matches libcint int1e_spnucsp_spinor when contracted with (1, i*sigma_x, i*sigma_y, i*sigma_z). */
void gint_1e_spvsp_nuc(const GintContext *ctx, const GintMol *mol,
                       const GintPair *pair, const double *atm_xi, double *buf);

/* Per-atom bare W^(A) (without -Z_A) -> buf[(iatm * 4 + p) * (nci*ncj) + j*nci + i] */
void gint_1e_spvsp_nuc_raw(const GintContext *ctx, const GintMol *mol,
                           const GintPair *pair, const double *atm_xi, double *buf);

/* ============================================================================
 * P2. Relativistic Coulomb Two-Electron Integrals: (SS|LL) and (SS|SS)
 * ============================================================================
 * Electron-pair distributions (bare Cartesian, 1/(4c^2) applied by caller):
 *   Omega^L(mu, nu)   = mu * nu
 *   Omega^S_0(mu, nu) = sum_a (d_a mu)(d_a nu)
 *   Omega^S_k(mu, nu) = sum_{a,b} eps_{kab} (d_a mu)(d_b nu)   (k = x,y,z -> p = 1,2,3)
 *
 * Output layout (column-major quartet index qidx = ((id*ncc + ic)*ncb + ib)*nca + ia):
 *   gint_2e_ssll : 4  components: buf[p * ntot + qidx],           p = 0,1,2,3
 *   gint_2e_ssss : 16 components: buf[(q * 4 + p) * ntot + qidx], p,q = 0,1,2,3
 * Recommended: build S-pairs with gint_pair_create2(ctx, mol, ish, jsh, 1, 1).
 * ============================================================================ */

void gint_2e_ssll(const GintContext *ctx,
                  const GintPair *pair_ab, const GintPair *pair_cd,
                  double *buf);

void gint_2e_ssss(const GintContext *ctx,
                  const GintPair *pair_ab, const GintPair *pair_cd,
                  double *buf);

/* ============================================================================
 * P3 & P4. Relativistic Gaunt and Breit Gauge Two-Electron Integrals
 * ============================================================================
 * Ordered LS-pair distribution g_a(mu, nu) = mu * (d_a nu), a = 0(x), 1(y), 2(z).
 * Recommended: build LS-pairs with gint_pair_create2(ctx, mol, ish, jsh, 0, 1).
 *
 *   gint_2e_gaunt    : 9  components G_{ab} = (mu d_a nu | 1/r12 | lam d_b sig)
 *                      Layout: buf[(a * 3 + b) * ntot + qidx]  (a, b = 0,1,2)
 *   gint_2e_gaunt_16 : 16 components C_{pq} = sum_a sum_{j,l} U^p_{aj} U^q_{al} G_{jl}
 *                      with U^0_{aj} = delta_{aj}, U^k_{aj} = eps_{ajk}.
 *                      Layout: buf[(q * 4 + p) * ntot + qidx]  (p, q = 0..3)
 *                      (Caller applies phase -i for p=0, sigma_k for p=k, and Gaunt sign -1.)
 *   gint_2e_gauge    : 16 components C_{pq} = sum_{a,b,j,l} U^p_{aj} U^q_{bl}
 *                                             (mu d_j nu | d_a d_b r12 | lam d_l sig)
 *                      Layout: buf[(q * 4 + p) * ntot + qidx]  (p, q = 0..3)
 * ============================================================================ */

void gint_2e_gaunt(const GintContext *ctx,
                   const GintPair *pair_ab, const GintPair *pair_cd,
                   double *buf);

void gint_2e_gaunt_16(const GintContext *ctx,
                      const GintPair *pair_ab, const GintPair *pair_cd,
                      double *buf);

void gint_2e_gauge(const GintContext *ctx,
                   const GintPair *pair_ab, const GintPair *pair_cd,
                   double *buf);

/* ============================================================================
 * Shell-Pair Schwarz Upper Bounds: sqrt(max_{comp, i, j} |(ij|ij)|)
 * ============================================================================ */

double gint_rel_schwarz_ll(const GintContext *ctx, const GintPair *pair_ab);
double gint_rel_schwarz_ss(const GintContext *ctx, const GintPair *pair_ab);
double gint_rel_schwarz_ls(const GintContext *ctx, const GintPair *pair_ab);

/* ============================================================================
 * P6. Relativistic One-Electron Property Integrals (gint_rel_1e.c)
 * ============================================================================
 * Bare Cartesian layout (column-major, bra index i fastest):
 *   gint_1e_nuc_mag_center : 9 comps  <mu | (r - R_N)_a / |r - R_N|^3 | d_j nu>
 *                            (or finite Gaussian magnetization distribution xi > 0)
 *                            Layout: buf[(a * 3 + j) * (nci*ncj) + j_ao*nci + i_ao]
 *   gint_1e_mag_dip        : 9 comps  <mu | (r - O)_a | d_j nu>
 *                            Layout: buf[(a * 3 + j) * (nci*ncj) + j_ao*nci + i_ao]
 *   gint_1e_dip_ss         : 12 comps <d_i mu | (r - O)_a | d_j nu> contracted into Omega^S_p
 *                            Layout: buf[(a * 4 + p) * (nci*ncj) + j_ao*nci + i_ao]
 *                            (a = 0,1,2 for x,y,z; p = 0,1,2,3 for 1, x, y, z)
 * ============================================================================ */

void gint_1e_nuc_mag_center(const GintContext *ctx, const GintPair *pair,
                            const double Rn[3], double xi, double *buf);

void gint_1e_mag_dip(const GintPair *pair, const double origin[3], double *buf);

void gint_1e_dip_ss(const GintPair *pair, const double origin[3], double *buf);

/* ============================================================================
 * Multi-Component Spherical Harmonic Transformation Helpers
 *
 * Applies the Cartesian-to-spherical transform of the ORIGINAL shell angular
 * momenta (la, lb, [lc, ld]) to each spatial component independently (since
 * d_i commutes with the fixed linear c2s transform).
 * Supports GINT_SPH_LIBCINT, GINT_SPH_STD_M, and GINT_SPH_LEANFS.
 * ============================================================================ */

void gint_rel_transform_1e(const GintContext *ctx, int la, int lb,
                           GintSphOrder order, int ncomp,
                           const double *src_cart, double *dst_sph);

void gint_rel_transform_2e(const GintContext *ctx, int la, int lb, int lc, int ld,
                           GintSphOrder order, int ncomp,
                           const double *src_cart, double *dst_sph);

#ifdef __cplusplus
}
#endif

#endif /* GINT_REL_H */
