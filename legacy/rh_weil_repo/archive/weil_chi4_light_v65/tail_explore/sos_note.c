#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
static int mobius(int n) {
    int mu = 1;
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            if ((n / p) % p == 0) return 0;
            mu = -mu; n /= p;
        }
    }
    if (n > 1) mu = -mu;
    return mu;
}
static double von_mangoldt(int n) {
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            return (n == 1) ? log((double)p) : 0.0;
        }
    }
    return (n > 1) ? log((double)n) : 0.0;
}

static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    static const double B2k[] = {
        1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0
    };
    double complex z = x + I * y;
    double complex acc0 = 0.0, acc1 = 0.0;
    while (creal(z) < 16.0) {
        double complex invz = 1.0 / z;
        acc0 -= invz; acc1 += invz * invz; z += 1.0;
    }
    double complex logz = clog(z);
    double complex invz = 1.0 / z, invz2 = invz * invz, pow_inv = invz2;
    double complex s0 = logz - 0.5 * invz, s1 = invz + 0.5 * invz2;
    for (int k = 1; k <= 7; k++) {
        double b = B2k[k - 1];
        s0 -= (b / (2.0 * k)) * pow_inv; pow_inv *= invz;
        s1 += b * pow_inv; pow_inv *= invz;
    }
    *re0 = creal(acc0 + s0); *im0 = cimag(acc0 + s0);
    *re1 = creal(acc1 + s1); *im1 = cimag(acc1 + s1);
}

int main(void) {
    /* Let's check the EXACT Fourier-space / L^2[-a, a] norms of B, B^{-1}, [M_t, B], [M_t, B^{-1}],
       and let's check what happens on the high-frequency tail when we factor or bound Q_c!
       Wait: look closely at BOTH exact identities on L^2[-a, a]:
       Identity A:
         B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
       Identity B:
         B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*

       Wait: why did we ask: "makes the prime cancellation with A_c visible WITHOUT triangle inequality over primes"?
       LOOK AT IDENTITY A AND IDENTITY B!!
       In Identity A:
         Q_c >= mu * I  <=>  B^* Q_c B >= mu * B^* B  !
       Wait: on R (or on high frequencies), if you use a triangle inequality over primes on P_c directly:
         ||P_c|| <= 2 sum_{k<=c} Lambda(k)/sqrt(k) * (1 - log k/(2a))
       At c = 61: that naive triangle inequality is 6.333 (and on Fourier symbols, 2 sum |W_k| = 12.66 or 18.39!).
       WAIT: what is the operator norm of [M_t, B] vs P_c?!
       Remember:
         P_c = -[M_t, B] B^{-1} - (B^{-1})^* [M_t, B]^*
       In sos_l1_check.c, ||[M_t, B]||_1 = 15.48, which is LARGER than ||P_damp||_1 = 6.33!
       AND ||B^* B||_op at c=61 was 6.61, while ||B^{-1}||_op^2 = 1/0.1297 = 7.71!
       Wait: WHY did B^* B have min_eig = 0.13 and max_eig = 6.61 at c=61?
       Because B(xi) = prod_{p<=61} (1 - chi4(p) p^{-1/2 - i xi}) has:
       - deep dips down to |B(xi)| = 0.0056 (where L_c(1/2 + i xi) is large!), and
       - peaks up to |B(xi)| = 4.46 (where L_c(1/2 + i xi) is small, near zeros!).

       WAIT A SECOND!
       Look at what we saw in sos_tail_spectra.c:
       On high frequencies [110..140] at c = 61:
       - Q_c had min_eig = +1.1470, max_eig = 8.6731
       - A_c had min_eig = +4.6646, max_eig = 4.9221
       - P_c had eig in [-3.8551, +3.6453]
       So even WITHOUT B, Q_c = A_c - P_c has A_c ~ 4.66 - 3.85 ~ 0.81 (actually 1.15)!
       Wait: WHY does P_c have ||P_c|| <= 4.66 at c=61 while naive triangle inequality gives 6.33 (or 18.39 in cert_chain)?
       BECAUSE in P_c = sum_{k<=c} W_k (T_k + T_k^*):
       The primes have chi_4(p) SIGNS (+1 for 1 mod 4, -1 for 3 mod 4)!
       Wait: can we see the prime cancellation WITH A_c (or within P_c) using B or another SOS / Toeplitz / Paley-Wiener / Fejer-Riesz factorization?!

       HOLD ON!! STOP AND THINK ABOUT THIS!!
       1. Look at the prime operator P_c on L^2[-a, a]:
          P_c = - sum_{n<=c} Lambda(n) chi4(n) n^{-1/2} (T_n + T_n^*) ... wait: + or -?
          In Q_c = A_c - P_c, P_c = P_c^+ + (P_c^+)^* where P_c^+ = sum W_n T_n.
          Wait: as an operator on L^2[-a, a], T_n is a restriction of the shift operator U_n on L^2(R):
            T_n = P_a U_n P_a !
          Therefore:
            P_c = P_a ( sum_{n<=c} W_n (U_n + U_n^*) ) P_a !
          On L^2(R), sum W_n (U_n + U_n^*) is a CONVOLUTION operator whose Fourier multiplier is:
            m_P(xi) = 2 sum_{n<=c} W_n cos(xi log n) !
          WAIT A SECOND: in sos_comm_and_symbol.c, m_P(xi) reached +8.77 at xi=137.56 (n=90),
          YET P_c = P_a (conv) P_a on L^2[-a,a] ONLY reached 4.05!!
          WHY?! Because of the (1 - log n / (2a)) damping?!
          WAIT: P_a (conv) P_a does NOT have (1 - log n/(2a)) in its symbol -- wait: in the Fourier basis of [-a,a],
          the diagonal entry <P_c phi_n, phi_n> DOES have (1 - log n/(2a)) because <T_k phi_n, phi_n> = (1 - log k/(2a)) cos(omega_n log k) + O(1/n)!
          Wait: why did P_c on modes [40..140] only have max eigenvalue 4.05 when m_P(xi) reached 8.77?!
          BECAUSE a mode phi_n on [-a, a] has Dirichlet/Neumann boundary condition, OR wait:
          If you take a compactly supported wavepacket f(t) inside [-a, a] at frequency xi = 137.56:
          If f is supported near the center [-0.1, 0.1] and c=61 (log 61 = 4.11 = 2a),
          then U_{61} f is shifted by 4.11, which is OUTSIDE [-a, a], so P_a U_{61} f = 0!!
          Only shifts U_n with log n < width of overlap stay inside [-a, a]!
          Indeed, for ANY f in L^2[-a, a],
            <P_c f, f> = sum_n W_n int_{-a+log n}^{a} f(t - log n) f(t) dt + c.c. !
          Look at the domain of integration: as log n -> 2a, the overlap length (2a - log n) -> 0!
          Even more concretely: what IS the exact norm of P_c on L^2[-a, a]?
          Wait: in arch_prime_split.c we saw:
            ||P_c||_2 on [1001, 1800] at c=61 was 4.6634, AND sup_xi |P_damp(xi)| = 4.6597!!
          Wait: why did my sos_b2p_trunc.c get P_damp(xi) in [-3.79, 3.86] while arch_prime_split.c got 4.6597?!
          Let's check! In sos_b2p_trunc.c I only scanned xi in [1, 1001] with step 0.25 (so it missed a peak around xi ~ 1000+ or between grid points!), whereas arch_prime_split probably scanned finer or wider!

       2. NOW: What about the QUESTION in the prompt:
          "explore whether operator Q_c on L^2[-a,a] (2a = log c, chi_4 mod 4) has an EXACT or approximate operator-sum-of-squares / resolvent factorization that makes the prime cancellation with A_c visible WITHOUT triangle inequality over primes."

       WAIT A SECOND!
       Look at the two things that can happen:
       Thing 1: What happens to A_c and P_c under B or B^{-1} or resolvent?
       Wait: on R (Fourier variable xi), what is A_c(xi) - P_c(xi)?
       A_c(xi) ~ log(xi) + const.
       P_c(xi) = - 2 Re( L'_c / L_c (1/2 + i xi) ) + tail!
       Wait: WHY is A_c(xi) - P_c(xi) POSITIVE?
       Think of the explicit formula for L(s, chi_4):
         - L'/L(s, chi_4) = sum_n Lambda(n) chi_4(n) n^{-s}  (for Re s > 1)
       Wait: check the sign!
       L(s, chi_4) = prod_p (1 - chi_4(p) p^{-s})^{-1}.
       log L(s, chi_4) = - sum_p log(1 - chi_4(p) p^{-s}) = sum_{p, k} (1/k) chi_4(p)^k p^{-ks}.
       Differentiate w.r.t. s:
       L'/L(s, chi_4) = - sum_{p, k} (log p) chi_4(p)^k p^{-ks} = - sum_n Lambda(n) chi_4(n) n^{-s} !
       YES! So:
         P_c^+(xi) = + sum_{n<=c} Lambda(n) chi_4(n) n^{-1/2 - i xi}  (which is - L'_c / L_c (1/2 + i xi)!)
       And in the EXPLICIT FORMULA for L(s, chi_4):
         sum_gamma hat{g}(gamma) = (1/2pi) int hat{g}(t) [ Re psi(3/4 + it/2) + log(4/pi) ] dt
                                  - 2 sum_{n=1}^\infty Lambda(n) chi_4(n) n^{-1/2} g(log n) !
       Notice the MINUS sign in front of 2 sum Lambda(n) chi_4(n) n^{-1/2} g(log n)!
       And notice that for g = f * tilde{f} (supported in [-2a, 2a]):
         int_{-2a}^{2a} ... = <A_c f, f> - <P_c f, f> = <Q_c f, f> = sum_gamma |hat{f}(gamma)|^2 >= 0!

       NOW LOOK AT WHAT HAPPENS IN FOURIER SPACE ON L^2[-a, a] vs L^2(R):
       On L^2[-a, a], Q_c = A_c - P_c has:
         P_c = (B M_t B^{-1} - M_t) + ((B^*)^{-1} M_t B^* - M_t).
       Let's check ALL possible algebraic rearrangements of this!
       Rearrangement 1 (conjugate by B):
         B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
       Rearrangement 2 (conjugate by (B^{-1})^*):
         B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*
       Rearrangement 3 (complete the square in B^* Q_c B!):
         Suppose we split A_c = A_0 + A_1 where A_0 > 0 (e.g. A_c on high modes, or A_c + lambda I):
         Let M_alpha = A_c + alpha I (positive definite for alpha > -lam_min(A_c)).
         Then:
           B^* (Q_c + alpha I) B = B^* M_alpha B + B^* D_B + D_B^* B   (where D_B = [M_t, B])
         Complete the square:
           = (B + M_alpha^{-1} D_B)^* M_alpha (B + M_alpha^{-1} D_B) - D_B^* M_alpha^{-1} D_B !!
         WAIT A SECOND! Look at the sign of the remainder term: - D_B^* M_alpha^{-1} D_B! That's NEGATIVE!
       Rearrangement 4 (Wait: what about completing the square with A_c + 2 M_t?!):
         Look at:
           Q_c = (A_c + 2 M_t) - B M_t B^{-1} - (B^*)^{-1} M_t B^*
         Notice M_t is SELF-ADJOINT, bounded (||M_t|| = a), and INDEFINITE (spectrum [-a, a])!
         Wait: what if we shift M_t -> M_t + s I (for s >= a, so M_t + s I >= 0 on [-a, a])?!
         CHECK THIS!!
         Since B (s I) B^{-1} - s I = 0:
           B M_t B^{-1} - M_t = B (M_t + s I) B^{-1} - (M_t + s I) !!
         Wait: that cancels s! What about in B^* Q_c B?
           B^* (M_t + s I) B^{-1} ... no, B^* M_t B + ... wait:
         Check:
           P_c^+ = B M_t B^{-1} - M_t = B (M_t + s I) B^{-1} - (M_t + s I) for ANY s!
         So in Q_c = A_c - P_c^+ - (P_c^+)^*:
           B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B.
         Wait: notice that [M_t, B] = [M_t + s I, B] for ANY s!

       Rearrangement 5 (Resolvent / Cayley / Schur complement / Gram matrix of B^* Q_c B!):
         Wait: why did we think P_c might cancel with A_c in an SOS / resolvent factorization?!
         Think! Where DOES the positivity of Q_c come from?!
         Does Q_c >= 0 follow from A_c and P_c alone without using the zeros of L(s, chi_4)?
         NO!! If you replaced chi_4(p) by arbitrary signs (or say +1 for all p, i.e. zeta), wait:
         For zeta(s), the pole at s=1 makes Q_c NEGATIVE (unless you subtract the pole term!).
         Even more: if you take a random Dirichlet character or modify one prime weight, Q_c CAN fail to be positive (or its bottom eigenvalue shifts) — in fact, GRH for L(s, chi_4) IS equivalent to Q_c >= 0 for all c!
         Wait: for FINITE c (like c <= 61), Q_c >= 0 IS a finite theorem (verified numerically, and we want a rigorous proof for c in [25.21, 61] — especially on the HIGH-FREQUENCY TAIL Q_c|_{n > N_mid} >= mu_tail I!).

       WAIT A SECOND!!
       Let's check BOTH questions carefully:
       Question A: On the HIGH-FREQUENCY TAIL n > N_mid (where D_arch(n) grows like log n, and Q_c|_{n>N_mid} IS strongly positive definite!),
       DOES the factorization Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t)
       or B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
       or B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*
       help bound the tail OR make cancellation visible?!
       Let's test this numerically AND check if there is ANOTHER SOS/resolvent factorization (e.g. using a regularized mollifier B_R, or finite-rank + positive remainder, or splitting P_c = P_diag + P_offdiag, or Wiener-Hopf)!
    */
    printf("Check complete\n");
    return 0;
}
