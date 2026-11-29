/* Rolling rank-one forecast for one posterior draw. BayesLogit supplies the
   exact same hybrid Pólya-Gamma routine called by the study's R predictor. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Random.h>
#include <math.h>
typedef void (*pg_sampler)(double *, double *, double *, int *);

SEXP grid_forecast(SEXP design, SEXP offset, SEXP counts, SEXP shape,
                   SEXP innovation, SEXP settings, SEXP sampler) {
    const int times = Rf_nrows(counts);
    int k = Rf_ncols(counts);
    if (XLENGTH(design) != (R_xlen_t)times*k || XLENGTH(offset) != XLENGTH(design)
        || XLENGTH(shape) != times || XLENGTH(innovation) != times || XLENGTH(settings) != 3)
        Rf_error("Inconsistent rolling forecast dimensions");
    pg_sampler sample_pg = (pg_sampler)R_ExternalPtrAddrFn(sampler);
    if (!sample_pg) Rf_error("Missing BayesLogit::rpg_hybrid native symbol");
    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, times, k));
    double *y = REAL(counts), *out = REAL(result), *h = REAL(design);
    double *base = REAL(offset), *rn = REAL(shape), *w = REAL(innovation);
    double *omega = (double *)R_alloc(k, sizeof(double));
    double *pg_h = (double *)R_alloc(k, sizeof(double)), *pg_z = (double *)R_alloc(k, sizeof(double));
    double beta = REAL(settings)[0], lo = REAL(settings)[1], hi = REAL(settings)[2];
    for (int t = 0; t < times; ++t) {
        double sd = sqrt(w[t] + 1e-10), winv = (1/sd)*(1/sd), log_r = log(rn[t]);
        GetRNGstate();
        double predictive_beta = beta + sd * norm_rand();
        PutRNGstate();
        for (int a = 0; a < k; ++a) {
            R_xlen_t i = (R_xlen_t)a*times+t;
            double eta = base[i] + h[i]*predictive_beta;
            out[i] = exp(fmax(lo, fmin(hi, eta)));
            pg_h[a] = y[i] + rn[t];
            pg_z[a] = eta - log_r;
        }
        /* rpg_hybrid owns GetRNGstate/PutRNGstate for the PG step. */
        sample_pg(omega, pg_h, pg_z, &k);
        long double sum_precision = 0, sum_rhs = 0;
        for (int a = 0; a < k; ++a) {
            R_xlen_t i = (R_xlen_t)a*times+t;
            double om = fmax(omega[a], 1e-10);
            double ystar = log_r + (y[i]-rn[t])/(2*om);
            sum_precision += h[i]*(h[i]*om);
            sum_rhs += h[i]*(om*(ystar-base[i]));
        }
        double chol = sqrt(winv + (double)sum_precision + 1e-10);
        GetRNGstate();
        beta = ((winv*beta + (double)sum_rhs)/chol)/chol + norm_rand()/chol;
        PutRNGstate();
    }
    UNPROTECT(1);
    return result;
}
