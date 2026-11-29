#ifndef RIGOR_IV_H
#define RIGOR_IV_H

typedef struct {
    long double lo;
    long double hi;
} iv_ld;

void rigor_compute_SD(
    double a_lo_d, double a_hi_d,
    int npp, const double *yk_lo_d, const double *yk_hi_d,
    const double *wk_lo_d, const double *wk_hi_d,
    const double *rk_hi_d, const double *rk_lo_lo_d, const double *rk_lo_hi_d,
    int Nmax, int N_D_max,
    double *S_mid, double *S_rad,
    double *D_mid, double *D_rad);

double rigor_verify_schur_Bw(
    double a_lo_d, double a_hi_d,
    int npp, const double *yk_lo_d, const double *yk_hi_d, const double *absW_hi_d,
    const double *w, int N_grid);

double rigor_stage_t1_mu2(
    double c_lo_d, double c_hi_d, double a_lo_d, double a_hi_d,
    double B_w, int is_odd, int N_top, double *eps_arch_out);

void rigor_taylor_tail(
    int is_odd, int N_mid, int N_top, int Z2, int Zmom, int KT,
    double a_lo_d, double a_hi_d, const double *absW_hi_d, int npp,
    const double *S_mid, const double *S_rad,
    double *V_mid_out, double *M_mid_out,
    double *rem_sq_ub_out, double *V_norm_sq_ub_out, double *delta_tay_frob_out);

int rigor_gap_bounds(double mu2, double mu, double eta, double rem_sq_ub,
                     double *inv_gap_hi, double *inv_gap_sqrt_hi,
                     double *coeff_tay_hi, double *rem_diag_hi);

double rigor_sqrt_up(double x);
double rigor_sum_sq_up(const double *arr, size_t n);

double rigor_compute_rump_shift(
    int dim, const double *X_diag,
    double C1_frob, double B_frob, int K_ex, int n_chunks,
    double V_norm_sq_ub, double M_frob, double delta_tay_frob,
    double coeff_tay_hi, double inv_gap_hi, double inv_gap_sqrt_hi,
    double eps_S_c1, double eps_D_c1, double eps_S_all,
    double *c_rump_out, double *r_rump_out);

int rigor_shift_diag_down(double *X, int dim, double s_total);

#endif
