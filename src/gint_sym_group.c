/*
 * ============================================================================
 * gint_sym_group.c  --  Spatial symmetry groups (closed-form linear & .gsym)
 * ============================================================================
 * References:
 *   - [LeanFS SE 1]   Coupling matrix B^(x y -> z), exchange sign s(x, y, z)
 *   - [LeanFS SE 11]  Closed-form couplings for Cinfv and Dinfh (every Lambda)
 *   - LeanFS tables/lf/<G>.json (shell-contract 1.46, Apache-2.0) converted via
 *     tools/lf2gintsym.py to flat .gsym files.
 * ============================================================================
 */
#include "gint_sym.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define GINT_SYM_MAX_B (GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM)

typedef struct {
    int    x, y, z, sym;
    double B[GINT_SYM_MAX_B];
} GintSymCoup;

struct GintSymGroup {
    char         name[32];
    bool         is_linear;
    bool         has_inversion;
    int          nops;
    double      *ops;      /* [nops * 9] row-major 3x3 orthogonal matrices */

    /* Table-group fields (unused for linear groups) */
    int          nirr;
    char       (*labels)[32];
    int         *dims;
    int         *parities; /* +1 (g), -1 (u), 0 (none) */
    double     **tau;      /* [nirr], each [nops * dim * dim] */
    int          ncoup;
    GintSymCoup *coups;
    int         *cpidx;    /* [nirr^3] -> index into coups, or -1 */
};

/* ============================================================================
 * 1. Closed-form linear groups Cinfv and Dinfh [LeanFS SE 11]
 * ============================================================================ */

static const char *const LIN_NAMES[8] = {
    "Pi", "Delta", "Phi", "Gamma", "H", "I", "K", "L"
};

static const double LIN_R2 = 0.70710678118654752440084436210485; /* 1 / sqrt(2) */

static const double LIN_TAU_I1[1]  = { 1.0 };
static const double LIN_TAU_M1[1]  = { -1.0 };
static const double LIN_TAU_I2[4]  = { 1.0, 0.0, 0.0, 1.0 };
static const double LIN_TAU_M2[4]  = { -1.0, 0.0, 0.0, -1.0 };

static inline int lin_base(const GintSymGroup *grp, int irrep) {
    return grp->has_inversion ? (irrep >> 1) : irrep;
}

static inline int lin_par_bit(const GintSymGroup *grp, int irrep) {
    return grp->has_inversion ? (irrep & 1) : 0; /* 0 = g (+1), 1 = u (-1) */
}

/* [LeanFS SE 11] Cinfv coupling B^(x y -> z)[(i * dy + j) * dz + q] */
static int cinfv_coupling(int x, int y, int z, double *B) {
    int dx = (x < 2) ? 1 : 2;
    int dy = (y < 2) ? 1 : 2;
    int dz = (z < 2) ? 1 : 2;
    int a  = (x < 2) ? 0 : (x - 1);
    int b  = (y < 2) ? 0 : (y - 1);
    int lz = (z < 2) ? 0 : (z - 1);

    memset(B, 0, (size_t)(dx * dy * dz) * sizeof(double));
#define E(i_, j_, q_) B[((i_) * dy + (j_)) * dz + (q_)]

    if (x == 0) { /* Sigma+ (x) y -> y */
        if (z != y) return 0;
        for (int i = 0; i < dy; i++) E(0, i, i) = 1.0;
        return 1;
    }
    if (y == 0) { /* x (x) Sigma+ -> x */
        if (z != x) return 0;
        for (int i = 0; i < dx; i++) E(i, 0, i) = 1.0;
        return 1;
    }
    if (x == 1 && y == 1) { /* Sigma- (x) Sigma- -> Sigma+ */
        if (z != 0) return 0;
        E(0, 0, 0) = 1.0;
        return 1;
    }
    if (x == 1) { /* Sigma- (x) b -> b: c = sigma s, s = -sigma c */
        if (z != y) return 0;
        E(0, 1, 0) =  1.0;
        E(0, 0, 1) = -1.0;
        return 1;
    }
    if (y == 1) { /* a (x) Sigma- -> a: c = s sigma, s = -c sigma */
        if (z != x) return 0;
        E(1, 0, 0) =  1.0;
        E(0, 0, 1) = -1.0;
        return 1;
    }
    /* Both a > 0 and b > 0 */
    if (z >= 2 && lz == a + b) { /* c = r(cc - ss), s = r(cs + sc) */
        E(0, 0, 0) =  LIN_R2;
        E(1, 1, 0) = -LIN_R2;
        E(0, 1, 1) =  LIN_R2;
        E(1, 0, 1) =  LIN_R2;
        return 1;
    }
    if (a == b) {
        if (z == 0) { /* a (x) a -> Sigma+: r(cc + ss) */
            E(0, 0, 0) = LIN_R2;
            E(1, 1, 0) = LIN_R2;
            return 1;
        }
        if (z == 1) { /* a (x) a -> Sigma-: r(cs - sc) */
            E(0, 1, 0) =  LIN_R2;
            E(1, 0, 0) = -LIN_R2;
            return 1;
        }
        return 0;
    }
    if (z >= 2 && lz == abs(a - b)) { /* a (x) b -> |a - b| */
        E(0, 0, 0) = LIN_R2;
        E(1, 1, 0) = LIN_R2;
        if (a > b) { /* s = r(sc - cs) */
            E(1, 0, 1) =  LIN_R2;
            E(0, 1, 1) = -LIN_R2;
        } else {     /* s = r(cs - sc) */
            E(0, 1, 1) =  LIN_R2;
            E(1, 0, 1) = -LIN_R2;
        }
        return 1;
    }
#undef E
    return 0;
}

static int cinfv_products(int x, int y, int *z, int max_z) {
    int a = (x < 2) ? 0 : (x - 1);
    int b = (y < 2) ? 0 : (y - 1);
    int cand[3], nc = 0;

    if (x < 2 && y < 2) {
        cand[nc++] = (x == y) ? 0 : 1;
    } else if (x < 2) {
        cand[nc++] = y;
    } else if (y < 2) {
        cand[nc++] = x;
    } else {
        if (a == b) {
            cand[nc++] = 0;
            cand[nc++] = 1;
        } else {
            cand[nc++] = abs(a - b) + 1;
        }
        cand[nc++] = a + b + 1;
    }
    int n = (nc < max_z) ? nc : max_z;
    for (int i = 0; i < n; i++) z[i] = cand[i];
    return n;
}

GintSymGroup *gint_sym_group_linear(bool inversion) {
    GintSymGroup *g = (GintSymGroup *)calloc(1, sizeof(GintSymGroup));
    if (!g) return NULL;

    snprintf(g->name, sizeof(g->name), "%s", inversion ? "Dinfh" : "Cinfv");
    g->is_linear     = true;
    g->has_inversion = inversion;
    g->nops          = inversion ? 2 : 1;
    g->nirr          = -1;

    g->ops = (double *)calloc((size_t)g->nops * 9u, sizeof(double));
    if (!g->ops) { free(g); return NULL; }
    /* op 0: identity I_3 */
    g->ops[0] = 1.0; g->ops[4] = 1.0; g->ops[8] = 1.0;
    if (inversion) {
        /* op 1: inversion -I_3 [LeanFS SE 17.6 (c)] */
        g->ops[9 + 0] = -1.0; g->ops[9 + 4] = -1.0; g->ops[9 + 8] = -1.0;
    }
    return g;
}

int gint_sym_linear_irrep(const GintSymGroup *grp, char kind, int lambda, int parity) {
    if (!grp || !grp->is_linear) return -1;
    int base = -1;
    if (kind == '+') base = 0;
    else if (kind == '-') base = 1;
    else if (kind == 'E' && lambda >= 1) base = lambda + 1;
    else return -1;

    if (!grp->has_inversion) return base;
    int pbit = (parity < 0) ? 1 : 0; /* +1 -> g(0), -1 -> u(1) */
    return 2 * base + pbit;
}

/* ============================================================================
 * 2. Point-group .gsym loader
 * ============================================================================ */

GintSymGroup *gint_sym_group_load(const char *gsym_path) {
    FILE *fp = fopen(gsym_path, "r");
    if (!fp) return NULL;

    GintSymGroup *g = (GintSymGroup *)calloc(1, sizeof(GintSymGroup));
    if (!g) { fclose(fp); return NULL; }

    char w[256], ckind[64], cver[64];
    int fmt_ver = 0;

    if (fscanf(fp, "%255s %d", w, &fmt_ver) != 2 || strcmp(w, "gintsym") != 0 || fmt_ver != 1)
        goto fail;

    /* Check shell-contract major version == 1 */
    if (fscanf(fp, "%255s %63s %63s", w, ckind, cver) != 3 ||
        strcmp(w, "contract") != 0 || strcmp(ckind, "shell-contract") != 0 ||
        cver[0] != '1' || (cver[1] != '.' && cver[1] != '\0'))
        goto fail;

    /* Skip "source ..." line */
    if (fscanf(fp, " source %*[^\n]") != 0) goto fail;

    if (fscanf(fp, " name %31s", g->name) != 1) goto fail;
    if (fscanf(fp, " nops %d", &g->nops) != 1 || g->nops < 1) goto fail;

    g->ops = (double *)malloc((size_t)g->nops * 9u * sizeof(double));
    if (!g->ops) goto fail;
    for (int s = 0; s < g->nops * 9; s++) {
        if (fscanf(fp, "%lf", &g->ops[s]) != 1) goto fail;
    }

    if (fscanf(fp, " nirr %d", &g->nirr) != 1 || g->nirr < 1) goto fail;
    g->labels   = calloc((size_t)g->nirr, sizeof(*g->labels));
    g->dims     = (int *)calloc((size_t)g->nirr, sizeof(int));
    g->parities = (int *)calloc((size_t)g->nirr, sizeof(int));
    g->tau      = (double **)calloc((size_t)g->nirr, sizeof(double *));
    if (!g->labels || !g->dims || !g->parities || !g->tau) goto fail;

    for (int i = 0; i < g->nirr; i++) {
        if (fscanf(fp, " irrep %31s %d %d", g->labels[i], &g->dims[i], &g->parities[i]) != 3)
            goto fail;
        int d = g->dims[i];
        if (d < 1 || d > GINT_SYM_MAX_DIM) goto fail;
        if (g->parities[i] != 0) g->has_inversion = true;
        g->tau[i] = (double *)malloc((size_t)g->nops * (size_t)d * (size_t)d * sizeof(double));
        if (!g->tau[i]) goto fail;
        for (int k = 0; k < g->nops * d * d; k++) {
            if (fscanf(fp, "%lf", &g->tau[i][k]) != 1) goto fail;
        }
    }

    if (fscanf(fp, " ncoup %d", &g->ncoup) != 1 || g->ncoup < 0) goto fail;
    g->coups = (GintSymCoup *)calloc((size_t)(g->ncoup > 0 ? g->ncoup : 1), sizeof(GintSymCoup));
    int n3 = g->nirr * g->nirr * g->nirr;
    g->cpidx = (int *)malloc((size_t)n3 * sizeof(int));
    if (!g->coups || !g->cpidx) goto fail;
    for (int i = 0; i < n3; i++) g->cpidx[i] = -1;

    for (int c = 0; c < g->ncoup; c++) {
        GintSymCoup *cp = &g->coups[c];
        if (fscanf(fp, "%d %d %d %d", &cp->x, &cp->y, &cp->z, &cp->sym) != 4) goto fail;
        if (cp->x < 0 || cp->x >= g->nirr || cp->y < 0 || cp->y >= g->nirr ||
            cp->z < 0 || cp->z >= g->nirr) goto fail;
        int m = g->dims[cp->x] * g->dims[cp->y] * g->dims[cp->z];
        for (int k = 0; k < m; k++) {
            if (fscanf(fp, "%lf", &cp->B[k]) != 1) goto fail;
        }
        g->cpidx[(cp->x * g->nirr + cp->y) * g->nirr + cp->z] = c;
    }

    fclose(fp);
    return g;

fail:
    fclose(fp);
    gint_sym_group_destroy(g);
    return NULL;
}

void gint_sym_group_destroy(GintSymGroup *grp) {
    if (!grp) return;
    free(grp->ops);
    if (grp->tau) {
        for (int i = 0; i < grp->nirr; i++) free(grp->tau[i]);
        free(grp->tau);
    }
    free(grp->labels);
    free(grp->dims);
    free(grp->parities);
    free(grp->coups);
    free(grp->cpidx);
    free(grp);
}

/* ============================================================================
 * 3. Query API
 * ============================================================================ */

const char *gint_sym_group_name(const GintSymGroup *grp) { return grp ? grp->name : ""; }
bool        gint_sym_is_linear(const GintSymGroup *grp)  { return grp ? grp->is_linear : false; }
bool        gint_sym_has_inversion(const GintSymGroup *grp) { return grp ? grp->has_inversion : false; }
int         gint_sym_nops(const GintSymGroup *grp)       { return grp ? grp->nops : 0; }
int         gint_sym_nirr(const GintSymGroup *grp)       { return grp ? grp->nirr : 0; }

const double *gint_sym_op3x3(const GintSymGroup *grp, int s) {
    if (!grp || s < 0 || s >= grp->nops) return NULL;
    return grp->ops + (size_t)s * 9u;
}

int gint_sym_dim(const GintSymGroup *grp, int irrep) {
    if (!grp || irrep < 0) return 0;
    if (grp->is_linear) {
        return (lin_base(grp, irrep) < 2) ? 1 : 2;
    }
    return (irrep < grp->nirr) ? grp->dims[irrep] : 0;
}

int gint_sym_parity(const GintSymGroup *grp, int irrep) {
    if (!grp || irrep < 0) return 0;
    if (grp->is_linear) {
        if (!grp->has_inversion) return 0;
        return (lin_par_bit(grp, irrep) == 0) ? 1 : -1;
    }
    return (irrep < grp->nirr) ? grp->parities[irrep] : 0;
}

const char *gint_sym_label(const GintSymGroup *grp, int irrep, char *buf, size_t n) {
    if (!grp || irrep < 0 || !buf || n == 0) return "";
    if (!grp->is_linear) {
        if (irrep >= grp->nirr) { buf[0] = '\0'; return buf; }
        snprintf(buf, n, "%s", grp->labels[irrep]);
        return buf;
    }
    int b = lin_base(grp, irrep);
    const char *p = grp->has_inversion ? (lin_par_bit(grp, irrep) ? "u" : "g") : "";
    if (b == 0)      snprintf(buf, n, "Sigma%s+", p);
    else if (b == 1) snprintf(buf, n, "Sigma%s-", p);
    else if (b <= 9) snprintf(buf, n, "%s%s", LIN_NAMES[b - 2], p);
    else             snprintf(buf, n, "E%d%s", b - 1, p);
    return buf;
}

int gint_sym_find(const GintSymGroup *grp, const char *label) {
    if (!grp || !label) return -1;
    if (!grp->is_linear) {
        for (int i = 0; i < grp->nirr; i++) {
            if (strcmp(grp->labels[i], label) == 0) return i;
        }
        return -1;
    }
    /* Parse Cinfv / Dinfh labels matching lflinear.py */
    int pbit = 0;
    char tmp[64];
    snprintf(tmp, sizeof(tmp), "%s", label);
    size_t len = strlen(tmp);
    if (strncmp(tmp, "Sigma", 5) == 0) {
        const char *rest = tmp + 5;
        if (grp->has_inversion) {
            if (rest[0] == 'g') pbit = 0;
            else if (rest[0] == 'u') pbit = 1;
            else return -1;
            rest++;
        }
        int base = (strcmp(rest, "+") == 0) ? 0 : ((strcmp(rest, "-") == 0) ? 1 : -1);
        if (base < 0) return -1;
        return grp->has_inversion ? (2 * base + pbit) : base;
    }
    if (grp->has_inversion) {
        if (len < 2) return -1;
        if (tmp[len - 1] == 'g') pbit = 0;
        else if (tmp[len - 1] == 'u') pbit = 1;
        else return -1;
        tmp[len - 1] = '\0';
    }
    for (int i = 0; i < 8; i++) {
        if (strcmp(tmp, LIN_NAMES[i]) == 0) {
            int base = i + 2;
            return grp->has_inversion ? (2 * base + pbit) : base;
        }
    }
    if (tmp[0] == 'E' && tmp[1] >= '1' && tmp[1] <= '9') {
        int lam = atoi(tmp + 1);
        if (lam >= 1) {
            int base = lam + 1;
            return grp->has_inversion ? (2 * base + pbit) : base;
        }
    }
    return -1;
}

const double *gint_sym_tau(const GintSymGroup *grp, int irrep, int s) {
    if (!grp || s < 0 || s >= grp->nops || irrep < 0) return NULL;
    if (grp->is_linear) {
        int d = gint_sym_dim(grp, irrep);
        int neg = (s == 1 && grp->has_inversion && lin_par_bit(grp, irrep) == 1);
        if (d == 1) return neg ? LIN_TAU_M1 : LIN_TAU_I1;
        return neg ? LIN_TAU_M2 : LIN_TAU_I2;
    }
    if (irrep >= grp->nirr) return NULL;
    int d = grp->dims[irrep];
    return grp->tau[irrep] + (size_t)s * (size_t)d * (size_t)d;
}

int gint_sym_coupling(const GintSymGroup *grp, int x, int y, int z, double *B) {
    if (!grp || x < 0 || y < 0 || z < 0) return 0;
    if (grp->is_linear) {
        if (grp->has_inversion && ((lin_par_bit(grp, x) ^ lin_par_bit(grp, y)) != lin_par_bit(grp, z)))
            return 0;
        return cinfv_coupling(lin_base(grp, x), lin_base(grp, y), lin_base(grp, z), B);
    }
    if (x >= grp->nirr || y >= grp->nirr || z >= grp->nirr) return 0;
    int k = grp->cpidx[(x * grp->nirr + y) * grp->nirr + z];
    if (k < 0) return 0;
    int m = grp->dims[x] * grp->dims[y] * grp->dims[z];
    memcpy(B, grp->coups[k].B, (size_t)m * sizeof(double));
    return 1;
}

int gint_sym_products(const GintSymGroup *grp, int x, int y, int *z, int max_z) {
    if (!grp || x < 0 || y < 0 || max_z <= 0) return 0;
    if (grp->is_linear) {
        int bz[4];
        int nb = cinfv_products(lin_base(grp, x), lin_base(grp, y), bz, 4);
        int pz = grp->has_inversion ? (lin_par_bit(grp, x) ^ lin_par_bit(grp, y)) : 0;
        int n = (nb < max_z) ? nb : max_z;
        for (int i = 0; i < n; i++) {
            z[i] = grp->has_inversion ? (2 * bz[i] + pz) : bz[i];
        }
        return n;
    }
    if (x >= grp->nirr || y >= grp->nirr) return 0;
    int n = 0;
    for (int k = 0; k < grp->nirr && n < max_z; k++) {
        if (grp->cpidx[(x * grp->nirr + y) * grp->nirr + k] >= 0) z[n++] = k;
    }
    return n;
}

/* [LeanFS SE 1, 5] s(x, y, z): B^(y x -> z)[(j, i), q] = s * B^(x y -> z)[(i, j), q] */
int gint_sym_swap_sign(const GintSymGroup *grp, int x, int y, int z) {
    double Bxy[GINT_SYM_MAX_B], Byx[GINT_SYM_MAX_B];
    if (!gint_sym_coupling(grp, x, y, z, Bxy)) return 0;
    if (!gint_sym_coupling(grp, y, x, z, Byx)) return 0;
    int dx = gint_sym_dim(grp, x), dy = gint_sym_dim(grp, y), dz = gint_sym_dim(grp, z);
    for (int i = 0; i < dx; i++) {
        for (int j = 0; j < dy; j++) {
            for (int q = 0; q < dz; q++) {
                double v1 = Bxy[(i * dy + j) * dz + q];
                double v2 = Byx[(j * dx + i) * dz + q];
                if (fabs(v1) > 1.0e-6) {
                    return (v1 * v2 > 0.0) ? 1 : -1;
                }
            }
        }
    }
    return 0;
}
