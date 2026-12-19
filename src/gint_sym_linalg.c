/*
 * ============================================================================
 * gint_sym_linalg.c  --  Small dense linear algebra for symmetry orbital setup
 * ============================================================================
 * Two backends selectable at compile time:
 *   - Default (zero external dependencies):
 *       Self-contained C11 cyclic Jacobi symmetric eigensolver (gint_sym_eigh)
 *       and partial-pivoting Gaussian elimination (gint_sym_solve).
 *   - With -DGINT_USE_LAPACK (link -llapack -lblas):
 *       Delegates to Fortran LAPACK dsyev_ / dgesv_ for large systems.
 * ============================================================================
 */
#include "gint_sym.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifdef GINT_USE_LAPACK

/* Standard Fortran LAPACK signatures (LP64 32-bit int, trailing underscore) */
extern void dsyev_(const char *jobz, const char *uplo, const int *n,
                   double *a, const int *lda, double *w,
                   double *work, const int *lwork, int *info);
extern void dgesv_(const int *n, const int *nrhs, double *a, const int *lda,
                   int *ipiv, double *b, const int *ldb, int *info);

int gint_sym_eigh(int n, const double *A, double *w, double *V) {
    if (n <= 0) return 0;
    /* Copy symmetric A into col-major buffer (identical since A is symmetric) */
    double *ac = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    if (!ac) return -1;
    memcpy(ac, A, (size_t)n * (size_t)n * sizeof(double));

    char jobz = 'V', uplo = 'U';
    int lda = n, info = 0, lwork = -1;
    double wquery = 0.0;
    dsyev_(&jobz, &uplo, &n, ac, &lda, w, &wquery, &lwork, &info);
    if (info != 0) { free(ac); return info; }

    lwork = (int)wquery + 1;
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    if (!work) { free(ac); return -1; }

    dsyev_(&jobz, &uplo, &n, ac, &lda, w, work, &lwork, &info);
    free(work);
    if (info != 0) { free(ac); return info; }

    /* Convert col-major eigenvectors ac[col*n + row] -> row-major V[row*n + col] */
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            V[row * n + col] = ac[col * n + row];
        }
    }
    free(ac);
    return 0;
}

int gint_sym_solve(int n, int nrhs, const double *A, const double *B, double *X) {
    if (n <= 0 || nrhs <= 0) return 0;
    double *ac = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    double *bc = (double *)malloc((size_t)n * (size_t)nrhs * sizeof(double));
    int    *ip = (int    *)malloc((size_t)n * sizeof(int));
    if (!ac || !bc || !ip) { free(ac); free(bc); free(ip); return -1; }

    /* Row-major -> col-major */
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) ac[c * n + r] = A[r * n + c];
        for (int c = 0; c < nrhs; c++) bc[c * n + r] = B[r * nrhs + c];
    }

    int info = 0;
    dgesv_(&n, &nrhs, ac, &n, ip, bc, &n, &info);

    if (info == 0) {
        for (int r = 0; r < n; r++) {
            for (int c = 0; c < nrhs; c++) X[r * nrhs + c] = bc[c * n + r];
        }
    }
    free(ac); free(bc); free(ip);
    return info;
}

#else /* Pure C11 self-contained implementation (zero external deps) */

/*
 * Cyclic Jacobi eigensolver for real symmetric n x n matrix A (row-major).
 * Produces ascending eigenvalues w[0..n-1] and orthonormal eigenvectors in
 * columns of V (row-major: V[row * n + col]).
 */
int gint_sym_eigh(int n, const double *A, double *w, double *V) {
    if (n <= 0) return 0;
    double *a = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    if (!a) return -1;

    /* Symmetrize input slightly to guard against tiny floating asymmetry */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            a[i * n + j] = 0.5 * (A[i * n + j] + A[j * n + i]);
            V[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    const int max_sweeps = 100;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double off = 0.0;
        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = a[p * n + q];
                off += apq * apq;
            }
        }
        if (off <= 1.0e-30 * (double)n) break;

        double thresh = (sweep < 3) ? (0.2 * sqrt(off) / ((double)n * (double)n)) : 0.0;

        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = a[p * n + q];
                if (fabs(apq) <= thresh) continue;

                double app = a[p * n + p];
                double aqq = a[q * n + q];
                if (fabs(apq) <= 1.0e-16 * (fabs(app) + fabs(aqq))) {
                    a[p * n + q] = 0.0;
                    a[q * n + p] = 0.0;
                    continue;
                }

                double tau = (aqq - app) / (2.0 * apq);
                double t   = (tau >= 0.0)
                           ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                           : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
                double c   = 1.0 / sqrt(1.0 + t * t);
                double s   = t * c;
                double rho = s / (1.0 + c);

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) continue;
                    double arp = a[r * n + p];
                    double arq = a[r * n + q];
                    double nrp = arp - s * (arq + rho * arp);
                    double nrq = arq + s * (arp - rho * arq);
                    a[r * n + p] = a[p * n + r] = nrp;
                    a[r * n + q] = a[q * n + r] = nrq;
                }
                for (int r = 0; r < n; r++) {
                    double vrp = V[r * n + p];
                    double vrq = V[r * n + q];
                    V[r * n + p] = vrp - s * (vrq + rho * vrp);
                    V[r * n + q] = vrq + s * (vrp - rho * vrq);
                }
            }
        }
    }

    for (int i = 0; i < n; i++) w[i] = a[i * n + i];
    free(a);

    /* Sort eigenvalues ascending (and corresponding columns of V) */
    for (int i = 0; i < n - 1; i++) {
        int min_idx = i;
        for (int j = i + 1; j < n; j++) {
            if (w[j] < w[min_idx]) min_idx = j;
        }
        if (min_idx != i) {
            double tmp = w[i]; w[i] = w[min_idx]; w[min_idx] = tmp;
            for (int r = 0; r < n; r++) {
                double vt = V[r * n + i];
                V[r * n + i] = V[r * n + min_idx];
                V[r * n + min_idx] = vt;
            }
        }
    }
    return 0;
}

/* Gaussian elimination with partial pivoting for A X = B (all row-major) */
int gint_sym_solve(int n, int nrhs, const double *A, const double *B, double *X) {
    if (n <= 0 || nrhs <= 0) return 0;
    double *lu = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    if (!lu) return -1;
    memcpy(lu, A, (size_t)n * (size_t)n * sizeof(double));
    memcpy(X,  B, (size_t)n * (size_t)nrhs * sizeof(double));

    for (int k = 0; k < n; k++) {
        int piv = k;
        double maxv = fabs(lu[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(lu[i * n + k]);
            if (v > maxv) { maxv = v; piv = i; }
        }
        if (maxv < 1.0e-15) { free(lu); return -1; }

        if (piv != k) {
            for (int j = k; j < n; j++) {
                double t = lu[k * n + j]; lu[k * n + j] = lu[piv * n + j]; lu[piv * n + j] = t;
            }
            for (int j = 0; j < nrhs; j++) {
                double t = X[k * nrhs + j]; X[k * nrhs + j] = X[piv * nrhs + j]; X[piv * nrhs + j] = t;
            }
        }

        double inv_akk = 1.0 / lu[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double fac = lu[i * n + k] * inv_akk;
            if (fac == 0.0) continue;
            for (int j = k + 1; j < n; j++) lu[i * n + j] -= fac * lu[k * n + j];
            for (int j = 0; j < nrhs; j++)  X[i * nrhs + j] -= fac * X[k * nrhs + j];
        }
    }

    for (int i = n - 1; i >= 0; i--) {
        double inv_aii = 1.0 / lu[i * n + i];
        for (int c = 0; c < nrhs; c++) {
            double s = X[i * nrhs + c];
            for (int j = i + 1; j < n; j++) s -= lu[i * n + j] * X[j * nrhs + c];
            X[i * nrhs + c] = s * inv_aii;
        }
    }

    free(lu);
    return 0;
}

#endif /* GINT_USE_LAPACK */
