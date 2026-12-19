/*
 * ============================================================================
 * gint_basis.c  --  Molecular geometry and contracted GTO shell management
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <string.h>

GintMol *gint_mol_create(int natm, const double *atm_charge, const double *atm_xyz,
                         int nshell) {
    if (natm < 0 || nshell < 0) return NULL;

    GintMol *mol = (GintMol *)calloc(1, sizeof(GintMol));
    if (!mol) return NULL;

    mol->natm   = natm;
    mol->nshell = nshell;
    mol->max_l  = 0;

    if (natm > 0) {
        mol->atm_charge = (double *)malloc((size_t)natm * sizeof(double));
        mol->atm_xyz    = (double *)malloc((size_t)natm * 3u * sizeof(double));
        if (!mol->atm_charge || !mol->atm_xyz) {
            gint_mol_destroy(mol);
            return NULL;
        }
        memcpy(mol->atm_charge, atm_charge, (size_t)natm * sizeof(double));
        memcpy(mol->atm_xyz,    atm_xyz,    (size_t)natm * 3u * sizeof(double));
    }

    if (nshell > 0) {
        mol->shells = (GintShell *)calloc((size_t)nshell, sizeof(GintShell));
        if (!mol->shells) {
            gint_mol_destroy(mol);
            return NULL;
        }
    }
    return mol;
}

int gint_mol_set_shell(GintMol *mol, int ish, int atm_idx, int l,
                       int nprim, const double *exp, const double *coef) {
    if (!mol || ish < 0 || ish >= mol->nshell) return -1;
    if (atm_idx < 0 || atm_idx >= mol->natm || l < 0 || nprim <= 0) return -1;

    GintShell *sh = &mol->shells[ish];
    free(sh->exp);
    free(sh->coef);

    sh->atm_idx = atm_idx;
    sh->l       = l;
    sh->nprim   = nprim;
    sh->exp     = (double *)malloc((size_t)nprim * sizeof(double));
    sh->coef    = (double *)malloc((size_t)nprim * sizeof(double));
    if (!sh->exp || !sh->coef) return -1;

    memcpy(sh->exp,  exp,  (size_t)nprim * sizeof(double));
    memcpy(sh->coef, coef, (size_t)nprim * sizeof(double));

    if (l > mol->max_l) mol->max_l = l;
    return 0;
}

void gint_mol_destroy(GintMol *mol) {
    if (!mol) return;
    if (mol->shells) {
        for (int i = 0; i < mol->nshell; i++) {
            free(mol->shells[i].exp);
            free(mol->shells[i].coef);
        }
        free(mol->shells);
    }
    free(mol->atm_charge);
    free(mol->atm_xyz);
    free(mol);
}
