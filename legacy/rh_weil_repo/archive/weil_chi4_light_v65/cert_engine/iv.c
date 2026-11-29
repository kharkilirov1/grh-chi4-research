/*
 * iv.c - Fast rigorous outward-rounded fixed-point interval linear algebra on mpz_t (scale 2^P).
 *
 * Representation:
 *   An interval [lo, hi] represents the real interval [lo * 2^-P, hi * 2^-P],
 *   where lo, hi are mpz_t integers with lo <= hi.
 *
 * Operations:
 *   add, sub: exact on fixed-point integers.
 *   mul:      outward-rounded via mpz_fdiv_q_2exp (floor) / mpz_cdiv_q_2exp (ceil) by P.
 *   div:      outward-rounded (a * 2^P) / b using mpz_fdiv_q / mpz_cdiv_q.
 *   sqrt:     outward-rounded sqrt(a * 2^P) using mpz_sqrt + remainder check for ceil.
 *
 * Input file format (text, whitespace-separated tokens):
 *   N P MODE
 *     N    : matrix dimension (int >= 1)
 *     P    : fixed-point bit precision (unsigned long >= 1)
 *     MODE : 0 = Cholesky + Linv + frob_sq (returns 1/frob_sq as [lo, hi] and frob_sq as [lo, hi])
 *            1 = Cholesky + Linv + frob_sq + proj_frob_sq (reads vector v of N pairs [lo hi] in ORIGINAL coordinates or REVERSED? See below!)
 *            2 = Interval Rayleigh quotient of vector v on matrix A (reads N pairs [lo hi] in ORIGINAL coordinates)
 *            3 = Cholesky + Linv + frob_sq + proj_frob_sq + dump L_rev and Linv_rev (for validation against reference)
 *
 *   Followed by N*N pairs (lo hi) in row-major order (ORIGINAL coordinates: index 0..N-1).
 *   For MODE 1 or 3, followed by N pairs (lo hi) for unit vector v in ORIGINAL coordinates
 *     (iv.c reverses v internally to match reverse-ordered Cholesky P A P = L L^T!).
 *   For MODE 2, followed by N pairs (lo hi) for vector v in ORIGINAL coordinates (need not be unit; divides by ||v||^2).
 *
 * Output format (text to stdout):
 *   STATUS OK (or ERR <msg>)
 *   frob_sq <lo> <hi>            (for MODE 0, 1, 3)
 *   inv_frob_sq <lo> <hi>        (for MODE 0, 1, 3; i.e. 1 / frob_sq)
 *   proj_frob_sq <lo> <hi>       (for MODE 1, 3)
 *   inv_proj_frob_sq <lo> <hi>   (for MODE 1, 3; i.e. 1 / proj_frob_sq)
 *   rayleigh <lo> <hi>           (for MODE 2)
 *   (and for MODE 3: L_rev and Linv_rev entries)
 */

#include <stdio.h>
#include <gmp.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    mpz_t lo;
    mpz_t hi;
} iv_t;

typedef struct {
    mpz_t t1, t2, t3, t4, p1, p2, s1, s2, rem;
    mpz_t acc_lo, acc_hi;
    mpz_t num, den;
} iv_scratch_t;

static void iv_scratch_init(iv_scratch_t *sc) {
    mpz_init(sc->t1);
    mpz_init(sc->t2);
    mpz_init(sc->t3);
    mpz_init(sc->t4);
    mpz_init(sc->p1);
    mpz_init(sc->p2);
    mpz_init(sc->s1);
    mpz_init(sc->s2);
    mpz_init(sc->rem);
    mpz_init(sc->acc_lo);
    mpz_init(sc->acc_hi);
    mpz_init(sc->num);
    mpz_init(sc->den);
}

static void iv_scratch_clear(iv_scratch_t *sc) {
    mpz_clear(sc->t1);
    mpz_clear(sc->t2);
    mpz_clear(sc->t3);
    mpz_clear(sc->t4);
    mpz_clear(sc->p1);
    mpz_clear(sc->p2);
    mpz_clear(sc->s1);
    mpz_clear(sc->s2);
    mpz_clear(sc->rem);
    mpz_clear(sc->acc_lo);
    mpz_clear(sc->acc_hi);
    mpz_clear(sc->num);
    mpz_clear(sc->den);
}

static inline void iv_init(iv_t *x) {
    mpz_init(x->lo);
    mpz_init(x->hi);
}

static inline void iv_clear(iv_t *x) {
    mpz_clear(x->lo);
    mpz_clear(x->hi);
}

static inline void iv_set(iv_t *dst, const iv_t *src) {
    mpz_set(dst->lo, src->lo);
    mpz_set(dst->hi, src->hi);
}

static inline void iv_set_zero(iv_t *x) {
    mpz_set_ui(x->lo, 0);
    mpz_set_ui(x->hi, 0);
}

static inline void iv_set_one(iv_t *x, unsigned long P) {
    mpz_set_ui(x->lo, 1);
    mpz_mul_2exp(x->lo, x->lo, P);
    mpz_set(x->hi, x->lo);
}

static inline void iv_add(iv_t *dst, const iv_t *a, const iv_t *b) {
    mpz_add(dst->lo, a->lo, b->lo);
    mpz_add(dst->hi, a->hi, b->hi);
}

static inline void iv_sub(iv_t *dst, const iv_t *a, const iv_t *b) {
    mpz_sub(dst->lo, a->lo, b->hi);
    mpz_sub(dst->hi, a->hi, b->lo);
}

static inline void iv_neg(iv_t *dst, const iv_t *a, iv_scratch_t *sc) {
    mpz_neg(sc->t1, a->hi);
    mpz_neg(sc->t2, a->lo);
    mpz_set(dst->lo, sc->t1);
    mpz_set(dst->hi, sc->t2);
}

/* dst = a * b (unscaled products min/max, then floor/ceil >> P). Safe if dst aliases a or b. */
static void iv_mul(iv_t *dst, const iv_t *a, const iv_t *b, unsigned long P, iv_scratch_t *sc) {
    mpz_mul(sc->t1, a->lo, b->lo);
    mpz_mul(sc->t2, a->lo, b->hi);
    mpz_mul(sc->t3, a->hi, b->lo);
    mpz_mul(sc->t4, a->hi, b->hi);

    /* min -> s1, max -> s2 */
    mpz_set(sc->s1, sc->t1);
    mpz_set(sc->s2, sc->t1);

    if (mpz_cmp(sc->t2, sc->s1) < 0) mpz_set(sc->s1, sc->t2);
    if (mpz_cmp(sc->t2, sc->s2) > 0) mpz_set(sc->s2, sc->t2);

    if (mpz_cmp(sc->t3, sc->s1) < 0) mpz_set(sc->s1, sc->t3);
    if (mpz_cmp(sc->t3, sc->s2) > 0) mpz_set(sc->s2, sc->t3);

    if (mpz_cmp(sc->t4, sc->s1) < 0) mpz_set(sc->s1, sc->t4);
    if (mpz_cmp(sc->t4, sc->s2) > 0) mpz_set(sc->s2, sc->t4);

    mpz_fdiv_q_2exp(dst->lo, sc->s1, P);
    mpz_cdiv_q_2exp(dst->hi, sc->s2, P);
}

/* Accumulate unscaled product interval of (a * b) into (acc_lo, acc_hi).
 * Avoids intermediate 2^P shifts inside dot products! */
static inline void iv_fma_unscaled(mpz_t acc_lo, mpz_t acc_hi, const iv_t *a, const iv_t *b, iv_scratch_t *sc) {
    int sa_lo = mpz_sgn(a->lo);
    int sa_hi = mpz_sgn(a->hi);
    int sb_lo = mpz_sgn(b->lo);
    int sb_hi = mpz_sgn(b->hi);

    if (sa_lo >= 0 && sb_lo >= 0) {
        mpz_mul(sc->p1, a->lo, b->lo);
        mpz_mul(sc->p2, a->hi, b->hi);
        mpz_add(acc_lo, acc_lo, sc->p1);
        mpz_add(acc_hi, acc_hi, sc->p2);
    } else if (sa_hi <= 0 && sb_hi <= 0) {
        mpz_mul(sc->p1, a->hi, b->hi);
        mpz_mul(sc->p2, a->lo, b->lo);
        mpz_add(acc_lo, acc_lo, sc->p1);
        mpz_add(acc_hi, acc_hi, sc->p2);
    } else if (sa_lo >= 0 && sb_hi <= 0) {
        mpz_mul(sc->p1, a->hi, b->lo);
        mpz_mul(sc->p2, a->lo, b->hi);
        mpz_add(acc_lo, acc_lo, sc->p1);
        mpz_add(acc_hi, acc_hi, sc->p2);
    } else if (sa_hi <= 0 && sb_lo >= 0) {
        mpz_mul(sc->p1, a->lo, b->hi);
        mpz_mul(sc->p2, a->hi, b->lo);
        mpz_add(acc_lo, acc_lo, sc->p1);
        mpz_add(acc_hi, acc_hi, sc->p2);
    } else {
        mpz_mul(sc->t1, a->lo, b->lo);
        mpz_mul(sc->t2, a->lo, b->hi);
        mpz_mul(sc->t3, a->hi, b->lo);
        mpz_mul(sc->t4, a->hi, b->hi);

        mpz_set(sc->s1, sc->t1);
        mpz_set(sc->s2, sc->t1);
        if (mpz_cmp(sc->t2, sc->s1) < 0) mpz_set(sc->s1, sc->t2);
        if (mpz_cmp(sc->t2, sc->s2) > 0) mpz_set(sc->s2, sc->t2);
        if (mpz_cmp(sc->t3, sc->s1) < 0) mpz_set(sc->s1, sc->t3);
        if (mpz_cmp(sc->t3, sc->s2) > 0) mpz_set(sc->s2, sc->t3);
        if (mpz_cmp(sc->t4, sc->s1) < 0) mpz_set(sc->s1, sc->t4);
        if (mpz_cmp(sc->t4, sc->s2) > 0) mpz_set(sc->s2, sc->t4);

        mpz_add(acc_lo, acc_lo, sc->s1);
        mpz_add(acc_hi, acc_hi, sc->s2);
    }
}

/* Accumulate unscaled square of a into (acc_lo, acc_hi) */
static inline void iv_fsq_unscaled(mpz_t acc_lo, mpz_t acc_hi, const iv_t *a, iv_scratch_t *sc) {
    int s_lo = mpz_sgn(a->lo);
    int s_hi = mpz_sgn(a->hi);
    if (s_lo >= 0) {
        mpz_mul(sc->p1, a->lo, a->lo);
        mpz_mul(sc->p2, a->hi, a->hi);
    } else if (s_hi <= 0) {
        mpz_mul(sc->p1, a->hi, a->hi);
        mpz_mul(sc->p2, a->lo, a->lo);
    } else {
        mpz_set_ui(sc->p1, 0);
        mpz_mul(sc->t1, a->lo, a->lo);
        mpz_mul(sc->t2, a->hi, a->hi);
        mpz_set(sc->p2, (mpz_cmp(sc->t1, sc->t2) >= 0) ? sc->t1 : sc->t2);
    }
    mpz_add(acc_lo, acc_lo, sc->p1);
    mpz_add(acc_hi, acc_hi, sc->p2);
}

/* dst = a / b, requires 0 not in b. Safe if dst aliases a or b. */
__attribute__((unused))
static int iv_div(iv_t *dst, const iv_t *a, const iv_t *b, unsigned long P, iv_scratch_t *sc) {
    if (mpz_sgn(b->lo) <= 0 && mpz_sgn(b->hi) >= 0) {
        return -1; /* division by interval containing 0 */
    }
    /* Compute a * 2^P / b:
     * Four corners: a->lo/b->lo, a->lo/b->hi, a->hi/b->lo, a->hi/b->hi.
     * Take floor of each for lo-candidates, ceil of each for hi-candidates.
     */
    mpz_t lo_cand, hi_cand;
    mpz_init(lo_cand);
    mpz_init(hi_cand);

    const mpz_t *as[2] = { &a->lo, &a->hi };
    const mpz_t *bs[2] = { &b->lo, &b->hi };
    int first = 1;
    for (int ia = 0; ia < 2; ia++) {
        mpz_mul_2exp(sc->num, *as[ia], P);
        for (int ib = 0; ib < 2; ib++) {
            mpz_fdiv_q(sc->t1, sc->num, *bs[ib]);
            mpz_cdiv_q(sc->t2, sc->num, *bs[ib]);
            if (first) {
                mpz_set(lo_cand, sc->t1);
                mpz_set(hi_cand, sc->t2);
                first = 0;
            } else {
                if (mpz_cmp(sc->t1, lo_cand) < 0) mpz_set(lo_cand, sc->t1);
                if (mpz_cmp(sc->t2, hi_cand) > 0) mpz_set(hi_cand, sc->t2);
            }
        }
    }
    mpz_set(dst->lo, lo_cand);
    mpz_set(dst->hi, hi_cand);
    mpz_clear(lo_cand);
    mpz_clear(hi_cand);
    return 0;
}

/* Fast division when b is known strictly positive (b->lo > 0) and a >= 0 or general a, using sign cases */
static int iv_div_pos_b(iv_t *dst, const iv_t *a, const iv_t *b, unsigned long P, iv_scratch_t *sc) {
    if (mpz_sgn(b->lo) <= 0) return -1;
    /* b_lo > 0, b_hi >= b_lo > 0 */
    int sa_lo = mpz_sgn(a->lo);
    int sa_hi = mpz_sgn(a->hi);
    if (sa_lo >= 0) {
        /* min is a_lo / b_hi, max is a_hi / b_lo */
        mpz_mul_2exp(sc->num, a->lo, P);
        mpz_fdiv_q(sc->t1, sc->num, b->hi);
        mpz_mul_2exp(sc->num, a->hi, P);
        mpz_cdiv_q(sc->t2, sc->num, b->lo);
    } else if (sa_hi <= 0) {
        /* min is a_lo / b_lo, max is a_hi / b_hi */
        mpz_mul_2exp(sc->num, a->lo, P);
        mpz_fdiv_q(sc->t1, sc->num, b->lo);
        mpz_mul_2exp(sc->num, a->hi, P);
        mpz_cdiv_q(sc->t2, sc->num, b->hi);
    } else {
        /* a_lo < 0 < a_hi: min is a_lo / b_lo, max is a_hi / b_lo */
        mpz_mul_2exp(sc->num, a->lo, P);
        mpz_fdiv_q(sc->t1, sc->num, b->lo);
        mpz_mul_2exp(sc->num, a->hi, P);
        mpz_cdiv_q(sc->t2, sc->num, b->lo);
    }
    mpz_set(dst->lo, sc->t1);
    mpz_set(dst->hi, sc->t2);
    return 0;
}

/* dst = sqrt(a), requires a->lo >= 0. Outward rounded:
 * lo = floor(sqrt(a->lo * 2^P))
 * hi = ceil(sqrt(a->hi * 2^P)) */
static int iv_sqrt(iv_t *dst, const iv_t *a, unsigned long P, iv_scratch_t *sc) {
    if (mpz_sgn(a->lo) < 0) return -1;
    mpz_mul_2exp(sc->t1, a->lo, P);
    mpz_sqrt(dst->lo, sc->t1);

    mpz_mul_2exp(sc->t1, a->hi, P);
    mpz_sqrtrem(dst->hi, sc->rem, sc->t1);
    if (mpz_sgn(sc->rem) != 0) {
        mpz_add_ui(dst->hi, dst->hi, 1);
    }
    return 0;
}

/* Read matrix and optional vector from file */
int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <input_file>\n", argv[0]);
        return 1;
    }
    FILE *fp = fopen(argv[1], "r");
    if (!fp) {
        perror("fopen");
        return 1;
    }

    int N = 0;
    unsigned long P = 0;
    int mode = 0;
    if (fscanf(fp, "%d %lu %d", &N, &P, &mode) != 3 || N <= 0 || P == 0) {
        fprintf(stdout, "ERR invalid_header\n");
        fclose(fp);
        return 1;
    }

    size_t nn = (size_t)N * (size_t)N;
    iv_t *A = malloc(nn * sizeof(iv_t));
    if (!A) {
        fprintf(stdout, "ERR oom_A\n");
        fclose(fp);
        return 1;
    }
    for (size_t i = 0; i < nn; i++) {
        iv_init(&A[i]);
        if (gmp_fscanf(fp, "%Zd %Zd", A[i].lo, A[i].hi) != 2) {
            fprintf(stdout, "ERR read_A\n");
            fclose(fp);
            return 1;
        }
        if (mpz_cmp(A[i].lo, A[i].hi) > 0) {
            fprintf(stdout, "ERR invalid_interval_A\n");
            fclose(fp);
            return 1;
        }
    }

    iv_t *v_orig = NULL;
    if (mode == 1 || mode == 2 || mode == 3 || mode == 4) {
        if (mode == 1 || mode == 2 || mode == 3) {
            v_orig = malloc((size_t)N * sizeof(iv_t));
            if (!v_orig) {
                fprintf(stdout, "ERR oom_v\n");
                fclose(fp);
                return 1;
            }
            for (int i = 0; i < N; i++) {
                iv_init(&v_orig[i]);
                if (gmp_fscanf(fp, "%Zd %Zd", v_orig[i].lo, v_orig[i].hi) != 2) {
                    fprintf(stdout, "ERR read_v\n");
                    fclose(fp);
                    return 1;
                }
                if (mpz_cmp(v_orig[i].lo, v_orig[i].hi) > 0) {
                    fprintf(stdout, "ERR invalid_interval_v\n");
                    fclose(fp);
                    return 1;
                }
            }
        }
    }

    iv_scratch_t sc;
    iv_scratch_init(&sc);

    int effective_mode = mode;
    if (mode == 4) {
        /* MODE 4: Qred rank-k subtraction + Cholesky (+ optional proj_frob if has_v)
         * Format after A:
         *   has_v K_exact K_tay
         *   inv_mu_lo inv_mu_hi
         *   one_plus_eta_over_mu_lo one_plus_eta_over_mu_hi
         *   rem_diag_lo rem_diag_hi
         *   B_exact: N x K_exact pairs (row-major: row i, col r)
         *   V: N x K_tay pairs (row-major: row i, col r)
         *   M_gram: K_tay x K_tay pairs (exact Gram G + weighted CS diagonal, already symmetric)
         *   (if has_v == 1): v_orig of length N pairs
         */
        int has_v = 0, K_exact = 0, K_tay = 0;
        if (fscanf(fp, "%d %d %d", &has_v, &K_exact, &K_tay) != 3) {
            fprintf(stdout, "ERR read_mode4_hdr\n");
            fclose(fp);
            return 1;
        }
        iv_t inv_mu, coeff_tay, rem_diag;
        iv_init(&inv_mu);
        iv_init(&coeff_tay);
        iv_init(&rem_diag);
        if (gmp_fscanf(fp, "%Zd %Zd %Zd %Zd %Zd %Zd",
                       inv_mu.lo, inv_mu.hi,
                       coeff_tay.lo, coeff_tay.hi,
                       rem_diag.lo, rem_diag.hi) != 6) {
            fprintf(stdout, "ERR read_mode4_scalars\n");
            fclose(fp);
            return 1;
        }

        size_t bx_sz = (size_t)N * (size_t)K_exact;
        iv_t *B_exact = bx_sz ? malloc(bx_sz * sizeof(iv_t)) : NULL;
        for (size_t i = 0; i < bx_sz; i++) {
            iv_init(&B_exact[i]);
            if (gmp_fscanf(fp, "%Zd %Zd", B_exact[i].lo, B_exact[i].hi) != 2) {
                fprintf(stdout, "ERR read_B_exact\n");
                fclose(fp);
                return 1;
            }
        }

        size_t v_sz = (size_t)N * (size_t)K_tay;
        iv_t *V_mat = v_sz ? malloc(v_sz * sizeof(iv_t)) : NULL;
        for (size_t i = 0; i < v_sz; i++) {
            iv_init(&V_mat[i]);
            if (gmp_fscanf(fp, "%Zd %Zd", V_mat[i].lo, V_mat[i].hi) != 2) {
                fprintf(stdout, "ERR read_V\n");
                fclose(fp);
                return 1;
            }
        }

        size_t g_sz = (size_t)K_tay * (size_t)K_tay;
        iv_t *M_gram = g_sz ? malloc(g_sz * sizeof(iv_t)) : NULL;
        for (size_t i = 0; i < g_sz; i++) {
            iv_init(&M_gram[i]);
            if (gmp_fscanf(fp, "%Zd %Zd", M_gram[i].lo, M_gram[i].hi) != 2) {
                fprintf(stdout, "ERR read_M_gram\n");
                fclose(fp);
                return 1;
            }
        }

        if (has_v == 1) {
            v_orig = malloc((size_t)N * sizeof(iv_t));
            for (int i = 0; i < N; i++) {
                iv_init(&v_orig[i]);
                if (gmp_fscanf(fp, "%Zd %Zd", v_orig[i].lo, v_orig[i].hi) != 2) {
                    fprintf(stdout, "ERR read_v_mode4\n");
                    fclose(fp);
                    return 1;
                }
            }
            effective_mode = 1;
        } else if (has_v == 2) {
            effective_mode = 6;
        } else {
            effective_mode = 0;
        }

        /* Precompute W_mat = V_mat * M_gram (N x K_tay) */
        iv_t *W_mat = v_sz ? malloc(v_sz * sizeof(iv_t)) : NULL;
        for (int i = 0; i < N; i++) {
            iv_t *Vi = &V_mat[(size_t)i * K_tay];
            iv_t *Wi = &W_mat[(size_t)i * K_tay];
            for (int c = 0; c < K_tay; c++) {
                iv_init(&Wi[c]);
                mpz_set_ui(sc.acc_lo, 0);
                mpz_set_ui(sc.acc_hi, 0);
                for (int r = 0; r < K_tay; r++) {
                    iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Vi[r], &M_gram[(size_t)r * K_tay + c], &sc);
                }
                mpz_fdiv_q_2exp(Wi[c].lo, sc.acc_lo, P);
                mpz_cdiv_q_2exp(Wi[c].hi, sc.acc_hi, P);
            }
        }

        /* Update A[i][j] -= inv_mu * sum(B_exact[i]*B_exact[j]) + coeff_tay * sum(W_mat[i]*V_mat[j]) (+ rem_diag if i==j) */
        iv_t term1, term2, tmp1, tmp2;
        iv_init(&term1);
        iv_init(&term2);
        iv_init(&tmp1);
        iv_init(&tmp2);

        for (int i = 0; i < N; i++) {
            iv_t *Bi = B_exact ? &B_exact[(size_t)i * K_exact] : NULL;
            iv_t *Wi = W_mat ? &W_mat[(size_t)i * K_tay] : NULL;
            for (int j = i; j < N; j++) {
                iv_t *Bj = B_exact ? &B_exact[(size_t)j * K_exact] : NULL;
                iv_t *Vj = V_mat ? &V_mat[(size_t)j * K_tay] : NULL;

                /* term1 = inv_mu * sum_r Bi[r]*Bj[r] */
                if (K_exact > 0) {
                    mpz_set_ui(sc.acc_lo, 0);
                    mpz_set_ui(sc.acc_hi, 0);
                    for (int r = 0; r < K_exact; r++) {
                        iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Bi[r], &Bj[r], &sc);
                    }
                    mpz_fdiv_q_2exp(tmp1.lo, sc.acc_lo, P);
                    mpz_cdiv_q_2exp(tmp1.hi, sc.acc_hi, P);
                    iv_mul(&term1, &inv_mu, &tmp1, P, &sc);
                } else {
                    iv_set_zero(&term1);
                }

                /* term2 = coeff_tay * sum_r Wi[r]*Vj[r] */
                if (K_tay > 0) {
                    mpz_set_ui(sc.acc_lo, 0);
                    mpz_set_ui(sc.acc_hi, 0);
                    for (int r = 0; r < K_tay; r++) {
                        iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Wi[r], &Vj[r], &sc);
                    }
                    mpz_fdiv_q_2exp(tmp2.lo, sc.acc_lo, P);
                    mpz_cdiv_q_2exp(tmp2.hi, sc.acc_hi, P);
                    iv_mul(&term2, &coeff_tay, &tmp2, P, &sc);
                } else {
                    iv_set_zero(&term2);
                }

                iv_add(&tmp1, &term1, &term2);
                if (i == j) {
                    iv_add(&tmp1, &tmp1, &rem_diag);
                }
                iv_sub(&A[(size_t)i * N + j], &A[(size_t)i * N + j], &tmp1);
                if (j != i) {
                    iv_set(&A[(size_t)j * N + i], &A[(size_t)i * N + j]);
                }
            }
        }

        iv_clear(&term1);
        iv_clear(&term2);
        iv_clear(&tmp1);
        iv_clear(&tmp2);
        iv_clear(&inv_mu);
        iv_clear(&coeff_tay);
        iv_clear(&rem_diag);
        if (B_exact) { for (size_t i = 0; i < bx_sz; i++) iv_clear(&B_exact[i]); free(B_exact); }
        if (V_mat)   { for (size_t i = 0; i < v_sz; i++) iv_clear(&V_mat[i]); free(V_mat); }
        if (W_mat)   { for (size_t i = 0; i < v_sz; i++) iv_clear(&W_mat[i]); free(W_mat); }
        if (M_gram)  { for (size_t i = 0; i < g_sz; i++) iv_clear(&M_gram[i]); free(M_gram); }
    }
    fclose(fp);
    mode = effective_mode;

    if (mode == 2) {
        /* Interval Rayleigh quotient: (v^T A v) / (v^T v) */
        iv_t *Av = malloc((size_t)N * sizeof(iv_t));
        for (int i = 0; i < N; i++) {
            iv_init(&Av[i]);
            mpz_set_ui(sc.acc_lo, 0);
            mpz_set_ui(sc.acc_hi, 0);
            iv_t *Ai = &A[(size_t)i * N];
            for (int j = 0; j < N; j++) {
                iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Ai[j], &v_orig[j], &sc);
            }
            mpz_fdiv_q_2exp(Av[i].lo, sc.acc_lo, P);
            mpz_cdiv_q_2exp(Av[i].hi, sc.acc_hi, P);
        }

        iv_t num, den, ray;
        iv_init(&num);
        iv_init(&den);
        iv_init(&ray);

        mpz_set_ui(sc.acc_lo, 0);
        mpz_set_ui(sc.acc_hi, 0);
        for (int i = 0; i < N; i++) {
            iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &v_orig[i], &Av[i], &sc);
        }
        mpz_fdiv_q_2exp(num.lo, sc.acc_lo, P);
        mpz_cdiv_q_2exp(num.hi, sc.acc_hi, P);

        mpz_set_ui(sc.acc_lo, 0);
        mpz_set_ui(sc.acc_hi, 0);
        for (int i = 0; i < N; i++) {
            iv_fsq_unscaled(sc.acc_lo, sc.acc_hi, &v_orig[i], &sc);
        }
        mpz_fdiv_q_2exp(den.lo, sc.acc_lo, P);
        mpz_cdiv_q_2exp(den.hi, sc.acc_hi, P);

        if (iv_div_pos_b(&ray, &num, &den, P, &sc) != 0) {
            fprintf(stdout, "ERR zero_norm_rayleigh\n");
            return 1;
        }
        gmp_printf("STATUS OK\nrayleigh %Zd %Zd\n", ray.lo, ray.hi);

        iv_clear(&num);
        iv_clear(&den);
        iv_clear(&ray);
        for (int i = 0; i < N; i++) iv_clear(&Av[i]);
        free(Av);
        for (int i = 0; i < N; i++) iv_clear(&v_orig[i]);
        free(v_orig);
        for (size_t i = 0; i < nn; i++) iv_clear(&A[i]);
        free(A);
        iv_scratch_clear(&sc);
        return 0;
    }

    /* MODE 0, 1, 3: Reverse-ordered Cholesky P * A * P = L * L^T
     * Store lower-triangular L as array of rows, row i has length (i+1).
     */
    size_t tri_len = (size_t)N * ((size_t)N + 1) / 2;
    iv_t *L = malloc(tri_len * sizeof(iv_t));
    if (!L) {
        fprintf(stdout, "ERR oom_L\n");
        return 1;
    }
    for (size_t idx = 0; idx < tri_len; idx++) iv_init(&L[idx]);

    #define L_AT(i, j) (L[(size_t)(i) * ((size_t)(i) + 1) / 2 + (size_t)(j)])

    iv_t s_iv, one_iv;
    iv_init(&s_iv);
    iv_init(&one_iv);
    iv_set_one(&one_iv, P);

    for (int i = 0; i < N; i++) {
        int ri = N - 1 - i;
        iv_t *Ai_rev = &A[(size_t)ri * N];
        for (int j = 0; j < i; j++) {
            int rj = N - 1 - j;
            /* acc = sum_{k=0}^{j-1} L[i][k] * L[j][k] */
            mpz_set_ui(sc.acc_lo, 0);
            mpz_set_ui(sc.acc_hi, 0);
            iv_t *Li_row = &L_AT(i, 0);
            iv_t *Lj_row = &L_AT(j, 0);
            for (int k = 0; k < j; k++) {
                iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Li_row[k], &Lj_row[k], &sc);
            }
            /* Convert acc (scaled by 2^{2P}) to 2^P outward:
             * s = A_rev[i][j] - acc_2P
             * s.lo = A_rev.lo - ceil(acc_hi / 2^P)
             * s.hi = A_rev.hi - floor(acc_lo / 2^P)
             */
            mpz_fdiv_q_2exp(sc.t1, sc.acc_lo, P);
            mpz_cdiv_q_2exp(sc.t2, sc.acc_hi, P);
            mpz_sub(s_iv.lo, Ai_rev[rj].lo, sc.t2);
            mpz_sub(s_iv.hi, Ai_rev[rj].hi, sc.t1);

            if (iv_div_pos_b(&L_AT(i, j), &s_iv, &L_AT(j, j), P, &sc) != 0) {
                fprintf(stdout, "ERR not_pd_div row %d col %d\n", i, j);
                return 1;
            }
        }
        /* Diagonal: s_diag = Ai_rev[ri] - sum_{k=0}^{i-1} L[i][k]^2 */
        mpz_set_ui(sc.acc_lo, 0);
        mpz_set_ui(sc.acc_hi, 0);
        iv_t *Li_row = &L_AT(i, 0);
        for (int k = 0; k < i; k++) {
            iv_fsq_unscaled(sc.acc_lo, sc.acc_hi, &Li_row[k], &sc);
        }
        mpz_fdiv_q_2exp(sc.t1, sc.acc_lo, P);
        mpz_cdiv_q_2exp(sc.t2, sc.acc_hi, P);
        mpz_sub(s_iv.lo, Ai_rev[ri].lo, sc.t2);
        mpz_sub(s_iv.hi, Ai_rev[ri].hi, sc.t1);

        if (mpz_sgn(s_iv.lo) <= 0) {
            gmp_fprintf(stdout, "ERR not_pd row %d diag %Zd %Zd\n", i, s_iv.lo, s_iv.hi);
            return 1;
        }
        if (iv_sqrt(&L_AT(i, i), &s_iv, P, &sc) != 0) {
            fprintf(stdout, "ERR sqrt_fail row %d\n", i);
            return 1;
        }
    }

    /* Keep a pointer to A if mode == 5 (Rayleigh UB via Cholesky ground vector) */
    int want_rayleigh_auto = (mode == 5);
    iv_t *A_save = want_rayleigh_auto ? A : NULL;

    if (!want_rayleigh_auto) {
        /* Free A early to save memory */
        for (size_t i = 0; i < nn; i++) iv_clear(&A[i]);
        free(A);
    }

    /* Compute Linv (lower-triangular, packed identically) and frob_sq = ||L^{-1}||_F^2. */
    iv_t *Linv = malloc(tri_len * sizeof(iv_t));
    if (!Linv) {
        fprintf(stdout, "ERR oom_Linv\n");
        return 1;
    }
    for (size_t idx = 0; idx < tri_len; idx++) iv_init(&Linv[idx]);
    #define LINV_AT(i, j) (Linv[(size_t)(i) * ((size_t)(i) + 1) / 2 + (size_t)(j)])

    mpz_t frob_acc_lo, frob_acc_hi;
    mpz_init_set_ui(frob_acc_lo, 0);
    mpz_init_set_ui(frob_acc_hi, 0);

    for (int j = 0; j < N; j++) {
        if (iv_div_pos_b(&LINV_AT(j, j), &one_iv, &L_AT(j, j), P, &sc) != 0) {
            fprintf(stdout, "ERR linv_diag %d\n", j);
            return 1;
        }
        iv_fsq_unscaled(frob_acc_lo, frob_acc_hi, &LINV_AT(j, j), &sc);

        for (int i = j + 1; i < N; i++) {
            mpz_set_ui(sc.acc_lo, 0);
            mpz_set_ui(sc.acc_hi, 0);
            iv_t *Li_row = &L_AT(i, 0);
            for (int k = j; k < i; k++) {
                iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Li_row[k], &LINV_AT(k, j), &sc);
            }
            mpz_fdiv_q_2exp(sc.t1, sc.acc_lo, P);
            mpz_cdiv_q_2exp(sc.t2, sc.acc_hi, P);
            mpz_neg(s_iv.lo, sc.t2);
            mpz_neg(s_iv.hi, sc.t1);

            if (iv_div_pos_b(&LINV_AT(i, j), &s_iv, &L_AT(i, i), P, &sc) != 0) {
                fprintf(stdout, "ERR linv_off %d %d\n", i, j);
                return 1;
            }
            iv_fsq_unscaled(frob_acc_lo, frob_acc_hi, &LINV_AT(i, j), &sc);
        }
    }

    iv_t frob_sq, inv_frob_sq;
    iv_init(&frob_sq);
    iv_init(&inv_frob_sq);
    mpz_fdiv_q_2exp(frob_sq.lo, frob_acc_lo, P);
    mpz_cdiv_q_2exp(frob_sq.hi, frob_acc_hi, P);
    mpz_clear(frob_acc_lo);
    mpz_clear(frob_acc_hi);

    if (iv_div_pos_b(&inv_frob_sq, &one_iv, &frob_sq, P, &sc) != 0) {
        fprintf(stdout, "ERR inv_frob_sq\n");
        return 1;
    }

    fprintf(stdout, "STATUS OK\n");
    gmp_printf("frob_sq %Zd %Zd\n", frob_sq.lo, frob_sq.hi);
    gmp_printf("inv_frob_sq %Zd %Zd\n", inv_frob_sq.lo, inv_frob_sq.hi);

    if (mode == 6 || want_rayleigh_auto) {
        /* Compute approximate ground-state vector v_orig via 12 steps of inverse iteration on midpoint of Linv_rev.
         * Note: v_orig only serves as a trial/projection vector, so midpoint point-valued mpz_t approximation
         * converted to point interval [v, v] is 100% rigorous for both Rayleigh UB and Cauchy interlacing LB! */
        v_orig = malloc((size_t)N * sizeof(iv_t));
        mpz_t *v_rev = malloc((size_t)N * sizeof(mpz_t));
        mpz_t *y_tmp = malloc((size_t)N * sizeof(mpz_t));
        mpz_t *w_tmp = malloc((size_t)N * sizeof(mpz_t));
        for (int i = 0; i < N; i++) {
            iv_init(&v_orig[i]);
            mpz_init(v_rev[i]);
            mpz_init(y_tmp[i]);
            mpz_init(w_tmp[i]);
            /* init v_rev[i] = round(2^P / (N - i)) */
            mpz_set_ui(sc.t1, 1);
            mpz_mul_2exp(sc.t1, sc.t1, P);
            mpz_fdiv_q_ui(v_rev[i], sc.t1, (unsigned long)(N - i));
        }

        mpz_t mid_ij, norm_sq, norm;
        mpz_init(mid_ij);
        mpz_init(norm_sq);
        mpz_init(norm);
        for (int it = 0; it < 12; it++) {
            /* y = Linv_mid * v_rev */
            for (int i = 0; i < N; i++) {
                mpz_set_ui(sc.acc_lo, 0);
                iv_t *Linv_i = &LINV_AT(i, 0);
                for (int j = 0; j <= i; j++) {
                    mpz_add(mid_ij, Linv_i[j].lo, Linv_i[j].hi);
                    mpz_fdiv_q_2exp(mid_ij, mid_ij, 1);
                    mpz_addmul(sc.acc_lo, mid_ij, v_rev[j]);
                }
                mpz_fdiv_q_2exp(y_tmp[i], sc.acc_lo, P);
            }
            /* w = Linv_mid^T * y */
            mpz_set_ui(norm_sq, 0);
            for (int j = 0; j < N; j++) {
                mpz_set_ui(sc.acc_lo, 0);
                for (int i = j; i < N; i++) {
                    iv_t *Linv_i = &LINV_AT(i, 0);
                    mpz_add(mid_ij, Linv_i[j].lo, Linv_i[j].hi);
                    mpz_fdiv_q_2exp(mid_ij, mid_ij, 1);
                    mpz_addmul(sc.acc_lo, mid_ij, y_tmp[i]);
                }
                mpz_fdiv_q_2exp(w_tmp[j], sc.acc_lo, P);
                mpz_addmul(norm_sq, w_tmp[j], w_tmp[j]);
            }
            mpz_fdiv_q_2exp(norm_sq, norm_sq, P);
            mpz_mul_2exp(norm_sq, norm_sq, P);
            mpz_sqrt(norm, norm_sq);
            if (mpz_sgn(norm) <= 0) break;
            for (int i = 0; i < N; i++) {
                mpz_mul_2exp(sc.t1, w_tmp[i], P);
                mpz_fdiv_q(v_rev[i], sc.t1, norm);
            }
        }
        for (int i = 0; i < N; i++) {
            mpz_set(v_orig[N - 1 - i].lo, v_rev[i]);
            mpz_set(v_orig[N - 1 - i].hi, v_rev[i]);
            mpz_clear(v_rev[i]);
            mpz_clear(y_tmp[i]);
            mpz_clear(w_tmp[i]);
        }
        free(v_rev);
        free(y_tmp);
        free(w_tmp);
        mpz_clear(mid_ij);
        mpz_clear(norm_sq);
        mpz_clear(norm);

        if (want_rayleigh_auto) {
            /* Compute interval Rayleigh quotient on A_save using v_orig */
            iv_t *Av = malloc((size_t)N * sizeof(iv_t));
            for (int i = 0; i < N; i++) {
                iv_init(&Av[i]);
                mpz_set_ui(sc.acc_lo, 0);
                mpz_set_ui(sc.acc_hi, 0);
                iv_t *Ai = &A_save[(size_t)i * N];
                for (int j = 0; j < N; j++) {
                    iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Ai[j], &v_orig[j], &sc);
                }
                mpz_fdiv_q_2exp(Av[i].lo, sc.acc_lo, P);
                mpz_cdiv_q_2exp(Av[i].hi, sc.acc_hi, P);
            }
            iv_t num, den, ray;
            iv_init(&num);
            iv_init(&den);
            iv_init(&ray);
            mpz_set_ui(sc.acc_lo, 0);
            mpz_set_ui(sc.acc_hi, 0);
            for (int i = 0; i < N; i++) iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &v_orig[i], &Av[i], &sc);
            mpz_fdiv_q_2exp(num.lo, sc.acc_lo, P);
            mpz_cdiv_q_2exp(num.hi, sc.acc_hi, P);
            mpz_set_ui(sc.acc_lo, 0);
            mpz_set_ui(sc.acc_hi, 0);
            for (int i = 0; i < N; i++) iv_fsq_unscaled(sc.acc_lo, sc.acc_hi, &v_orig[i], &sc);
            mpz_fdiv_q_2exp(den.lo, sc.acc_lo, P);
            mpz_cdiv_q_2exp(den.hi, sc.acc_hi, P);
            if (iv_div_pos_b(&ray, &num, &den, P, &sc) != 0) {
                fprintf(stdout, "ERR ray_auto_div\n");
                return 1;
            }
            gmp_printf("rayleigh %Zd %Zd\n", ray.lo, ray.hi);
            iv_clear(&num);
            iv_clear(&den);
            iv_clear(&ray);
            for (int i = 0; i < N; i++) iv_clear(&Av[i]);
            free(Av);
            for (size_t i = 0; i < nn; i++) iv_clear(&A_save[i]);
            free(A_save);
        }
    }

    if (mode == 1 || mode == 3 || mode == 6 || want_rayleigh_auto) {
        /* Reverse v_orig -> v_rev, and normalize to unit interval vector v_unit_rev */
        iv_t *v_unit_rev = malloc((size_t)N * sizeof(iv_t));
        for (int i = 0; i < N; i++) iv_init(&v_unit_rev[i]);

        mpz_set_ui(sc.acc_lo, 0);
        mpz_set_ui(sc.acc_hi, 0);
        for (int i = 0; i < N; i++) {
            iv_fsq_unscaled(sc.acc_lo, sc.acc_hi, &v_orig[i], &sc);
        }
        iv_t v_norm_sq, v_norm;
        iv_init(&v_norm_sq);
        iv_init(&v_norm);
        mpz_fdiv_q_2exp(v_norm_sq.lo, sc.acc_lo, P);
        mpz_cdiv_q_2exp(v_norm_sq.hi, sc.acc_hi, P);
        if (iv_sqrt(&v_norm, &v_norm_sq, P, &sc) != 0 || mpz_sgn(v_norm.lo) <= 0) {
            fprintf(stdout, "ERR v_norm_zero\n");
            return 1;
        }
        for (int i = 0; i < N; i++) {
            if (iv_div_pos_b(&v_unit_rev[i], &v_orig[N - 1 - i], &v_norm, P, &sc) != 0) {
                fprintf(stdout, "ERR v_unit_div\n");
                return 1;
            }
        }
        iv_clear(&v_norm_sq);
        iv_clear(&v_norm);

        mpz_t proj_acc_lo, proj_acc_hi;
        mpz_init_set_ui(proj_acc_lo, 0);
        mpz_init_set_ui(proj_acc_hi, 0);

        iv_t dot_i, prod_iv, proj_ij;
        iv_init(&dot_i);
        iv_init(&prod_iv);
        iv_init(&proj_ij);

        for (int i = 0; i < N; i++) {
            iv_t *Linv_i = &LINV_AT(i, 0);
            mpz_set_ui(sc.acc_lo, 0);
            mpz_set_ui(sc.acc_hi, 0);
            for (int k = 0; k <= i; k++) {
                iv_fma_unscaled(sc.acc_lo, sc.acc_hi, &Linv_i[k], &v_unit_rev[k], &sc);
            }
            mpz_fdiv_q_2exp(dot_i.lo, sc.acc_lo, P);
            mpz_cdiv_q_2exp(dot_i.hi, sc.acc_hi, P);

            for (int j = 0; j <= i; j++) {
                iv_mul(&prod_iv, &dot_i, &v_unit_rev[j], P, &sc);
                iv_sub(&proj_ij, &Linv_i[j], &prod_iv);
                iv_fsq_unscaled(proj_acc_lo, proj_acc_hi, &proj_ij, &sc);
            }
            for (int j = i + 1; j < N; j++) {
                iv_mul(&prod_iv, &dot_i, &v_unit_rev[j], P, &sc);
                iv_fsq_unscaled(proj_acc_lo, proj_acc_hi, &prod_iv, &sc);
            }
        }

        iv_t proj_frob_sq, inv_proj_frob_sq;
        iv_init(&proj_frob_sq);
        iv_init(&inv_proj_frob_sq);
        mpz_fdiv_q_2exp(proj_frob_sq.lo, proj_acc_lo, P);
        mpz_cdiv_q_2exp(proj_frob_sq.hi, proj_acc_hi, P);
        mpz_clear(proj_acc_lo);
        mpz_clear(proj_acc_hi);

        if (iv_div_pos_b(&inv_proj_frob_sq, &one_iv, &proj_frob_sq, P, &sc) != 0) {
            fprintf(stdout, "ERR inv_proj_frob_sq\n");
            return 1;
        }

        gmp_printf("proj_frob_sq %Zd %Zd\n", proj_frob_sq.lo, proj_frob_sq.hi);
        gmp_printf("inv_proj_frob_sq %Zd %Zd\n", inv_proj_frob_sq.lo, inv_proj_frob_sq.hi);

        iv_clear(&dot_i);
        iv_clear(&prod_iv);
        iv_clear(&proj_ij);
        iv_clear(&proj_frob_sq);
        iv_clear(&inv_proj_frob_sq);
        for (int i = 0; i < N; i++) iv_clear(&v_unit_rev[i]);
        free(v_unit_rev);
    }

    if (mode == 3) {
        fprintf(stdout, "L_rev\n");
        for (int i = 0; i < N; i++) {
            for (int j = 0; j <= i; j++) {
                gmp_printf("%d %d %Zd %Zd\n", i, j, L_AT(i, j).lo, L_AT(i, j).hi);
            }
        }
        fprintf(stdout, "Linv_rev\n");
        for (int i = 0; i < N; i++) {
            for (int j = 0; j <= i; j++) {
                gmp_printf("%d %d %Zd %Zd\n", i, j, LINV_AT(i, j).lo, LINV_AT(i, j).hi);
            }
        }
    }

    iv_clear(&frob_sq);
    iv_clear(&inv_frob_sq);
    iv_clear(&s_iv);
    iv_clear(&one_iv);
    for (size_t idx = 0; idx < tri_len; idx++) {
        iv_clear(&L[idx]);
        iv_clear(&Linv[idx]);
    }
    free(L);
    free(Linv);
    if (v_orig) {
        for (int i = 0; i < N; i++) iv_clear(&v_orig[i]);
        free(v_orig);
    }
    iv_scratch_clear(&sc);
    return 0;
}
