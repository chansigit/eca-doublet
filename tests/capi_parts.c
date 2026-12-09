/* Test hooks: capi.c's ports of numpy, pandas, scikit-learn and scikit-image, exported for tests/test_capi.py. */
#include "../eca_doublet/capi.c"

int edt_hvg_mask(int32_t ng, const double *mean, const double *disp, uint8_t *hvg) { return ed_hvg_mask(ng, mean, disp, hvg); }
int edt_pairs(int64_t n_obs, int64_t n_sim, uint32_t seed, int64_t *pa, int64_t *pb) { return ed_pairs(n_obs, n_sim, seed, pa, pb); }
double edt_threshold(const double *v, int64_t n) { return ed_threshold(v, n); }
int edt_median_pos(const float *v, int64_t n, float *med) { return ed_median_pos(v, n, med); }
double edt_pairwise_sq(const double *a, int64_t n) { return ed_pairwise_sq(a, n); }
