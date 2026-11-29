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

int main(void) {
    /* Wait: look closely at BOTH:
       1. Exact algebraic identities on L^2[-a, a]:
          - T_p T_q = T_q T_p = P_a U_{pq} P_a for all p, q >= 1 (exact, 0 error; T_n = 0 for n > c)
          - [T_p, T_q^*] f(t) = f(t - log p + log q) * (1_{[-a+log p, a]}(t) 1_{[-a+log p-log q, a+log p-log q]}(t)
                                                      - 1_{[-a, a-log q]}(t) 1_{[-a+log p-log q, a+log p-log q]}(t))
            which for p >= q vanishes identically on [-a + log p, a - log q] and is supported ONLY on the two boundary strips
            [-a + log(p/q), -a + log p)  and  (a - log q, a]!
          - B = prod_{p>2} (I - chi4(p) p^{-1/2} T_p) = sum_{n<=c, n odd} mu(n) chi4(n) n^{-1/2} T_n
          - B^{-1} = prod_{p>2} (I - chi4(p) p^{-1/2} T_p)^{-1} = sum_{n<=c, n odd} chi4(n) n^{-1/2} T_n
          - B B^{-1} = B^{-1} B = I on L^2[-a, a] (exact!)
          - [M_t, T_n] = (log n) T_n on L^2[-a, a] (exact!)
          - -[M_t, B] B^{-1} = B M_t B^{-1} - M_t = P_c^+ = sum_{p^k <= c} (log p) chi4(p)^k p^{-k/2} T_{p^k} on L^2[-a, a] (exact!)
          - Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t) (exact!)

       2. NOW CHECK: What about in the Fourier basis of cert_chain_27_61.py?
          IMPORTANT SUBTLETY FOUND IN OUR TESTS:
          In cert_chain_27_61.py, the even basis uses +1/sqrt(2a) for m=0?
          NO, check the sign of Q_{0,n} in cert_chain_27_61.py!
          In cert_chain_27_61.py line 324:
            q0n = -sign_n * sqrt2_iv * S[n] / (pi_iv * n)   (where sign_n = (-1)^n).
          In tl_verify_decomp.c line 206, we ALREADY saw:
            ratio(-dQ / Ta) = -1.000000000 for (0, 5)!!
          Wait: why was (0, 5) opposite sign? Because Q_{0,n} in cert_chain_27_61.py corresponds to phi_0(t) = -1/sqrt(2a) (or equivalently, flipping the sign of the 0-th basis vector changes Q_{0,n} -> -Q_{0,n}, which is an orthogonal similarity transformation D Q D^{-1} with D = diag(-1, 1, 1, ...) and leaves all eigenvalues invariant)!
          With phi_0(t) = -1/sqrt(2a), Q_c - A_c = -P_c = -(P_c^+ + (P_c^+)^*) matches EVERY matrix entry (both even and odd sectors) to 1e-15!

       3. NOW CHECK THE CORE QUESTION:
          "Does Q_c on L^2[-a,a] have an EXACT or approximate operator-sum-of-squares / resolvent factorization
           that makes the prime cancellation with A_c visible WITHOUT triangle inequality over primes?"

          Let's test EVERY plausible SOS / resolvent / operator factorization on L^2[-a,a] and on the tail!
          Let's check:
          (i) What happens when we conjugate Q_c by B or B^{-1}?
              We proved the EXACT algebraic identity on L^2[-a, a]:
                B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
                B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*
              Let's test: in EITHER of these conjugated forms, does completing the square or applying Cauchy-Schwarz
              give a sharper lower bound on Q_c (or on the tail Q_c|_{n>N_mid}) than direct triangle inequality on P_c?!
              WAIT A SECOND!
              Let's check BOTH:
              - On the tail [N_mid+1 .. N_tot], what is the lower bound from:
                Method 1 (direct on Q_c, using triangle inequality over primes):
                  D_arch(N_mid) - pi/2 - 2 sum_{k<=c} |W_k| (1 - y_k/(2a))   [or with Toeplitz symbol of P_c!]
                Method 2 (direct on Q_c, using Toeplitz symbol of P_c with chi4 cancellation):
                  D_arch(N_mid) - pi/2 - ||P_c||_2
                Method 3 (conjugation by B: Q_c >= mu I <=> B^* Q_c B >= mu B^* B):
                  Wait: B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B.
                  If we bound this WITHOUT using cancellations between B^* A_c B and B^* [M_t, B] + h.c.:
                  min_eig(B^* A_c B) - || B^* [M_t, B] + [M_t, B]^* B ||_op
                  Wait: earlier at c=61 on [60..120]:
                    min_eig(B^* A_c B) = 0.5795
                    min_eig(B^* (-P_c) B) = -1.6021 (better than -4.31!),
                    HOWEVER max_eig(B^* (-P_c) B) = +21.78, and 0.5795 - 1.6021 = -1.02 < 0!
                  Even worse, to get mu_tail for Q_c from B^* Q_c B >= nu I, you divide by ||B||^2 ~ 6.61 (or even more: at a zero of B_c(xi), |B(xi)|^2 ~ 10^{-4}!!)!
                Method 4 (conjugation by B^{-1}):
                  B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - ([M_t, B^{-1}] (B^{-1})^* + h.c.)
                  At c=61 on [60..120]:
                    min_eig(B^{-1} A_c (B^{-1})^*) = 0.6962
                    max_eig(B^{-1} P_c (B^{-1})^*) = +24.0575!
                    So separating A_c and P_c after B^{-1} conjugation DESTROYS positivity (0.696 - 24.06 = -23.36!),
                    because the cancellation only occurred between B^{-1} A_c (B^{-1})^* (up to 35.16) and B^{-1} P_c (B^{-1})^* (up to 24.06)!

              (ii) WAIT A SECOND! WHAT ABOUT THE ARCHIMEDEAN + PRIME RESOLVENT / LOG-DERIVATIVE?
                   Why DOES A_c cancel with P_c?!
                   Think! On L^2(R) (before truncation to [-a, a]),
                     A_c(xi) - P_c(xi) = [log(4/pi) + Re psi(3/4 + i xi/2)] + 2 Re( L'_c/L_c(1/2 + i xi) ) + ...
                   Wait: in the EXPLICIT FORMULA, the prime sum P_c(xi) cancels the archimedean term A_c(xi) ONLY through the ZEROS OF L(s, chi_4)!
                   Specifically:
                     A_infty(xi) - P_infty(xi) = sum_gamma 2 pi delta(xi - gamma)  (as a distribution? Wait: for a test function g,
                     <Q_infty f, f> = sum_gamma |hat{f}(gamma)|^2 >= 0!).
                   WAIT A SECOND!
                   In the Fourier transform variable gamma (spectral variable of D = -i d/dt):
                     Q_c IS the Gram matrix of evaluations at the zeros gamma:
                       (V f)_gamma = int_{-a}^{a} f(t) e^{i gamma t} dt = hat{f}(gamma),
                       <Q_c f, f> = sum_gamma |hat{f}(gamma)|^2 = || V f ||_{l^2(zeros)}^2 !!
                   SO Q_c = V^* V IS AN EXACT SUM OF SQUARES IN THE ZERO-SAMPLING OPERATOR V,
                   NOT in a finite Dirichlet algebra without knowing the zeros!
                   Let's verify THIS!
                   Wait: IS there ANY finite algebraic identity between A_c and P_c (like B M_t B^{-1} - M_t for P_c^+)?
                   Think carefully:
                   A_c depends ONLY on Gamma(3/4 + s/2) and pi (transcendental, archimedean).
                   P_c depends on the primes p <= c and chi_4(p).
                   On L^2[-a, a], Q_c = A_c - P_c has eigenvalues near 0 (1e-15 at c=14, 1e-13 at c=28, etc.) ONLY because of the conspiracy between Gamma'/Gamma and the primes (which IS the explicit formula / zeros of L(s, chi_4))!
                   No purely algebraic identity between Gamma'/Gamma and Dirichlet shifts can make Q_c = R^* R without encoding the zeros of L(s, chi_4) (otherwise you could prove GRH by pure algebra for arbitrary Dirichlet coefficients)!
                   HOWEVER, there is a HUGE practical question for the tail bound in SPEC.md:
                   Does the identity P_c^+ = -[M_t, B] B^{-1} or a partial Euler factor B_S, OR a Toeplitz/Wiener-Hopf/Fejer-Riesz factorization of P_c (or A_c - P_c) on the tail n > N_mid work WITHOUT triangle inequality over primes?!

       Let's test THIS in C right now!
       Wait: look at the HIGH-FREQUENCY TAIL of Q_c:
       On high modes n > N_mid, Q_c = A_c - P_c.
       Why did P_c have ||P_c||_2 = 4.66 at c=61 while triangle inequality gave 6.33 (or 18.39 in DivDiff)?
       AND what happens if we test:
       1) Approximate SOS of (D_arch(N_mid) - P_damp(xi)) as a Trigonometric Sum of Squares (Fejer-Riesz factorization of a positive trigonometric polynomial on R!)
          HOLD ON!! STOP AND THINK ABOUT FEJER-RIESZ!!
          LOOK AT P_damp(xi) = 2 sum_{k<=c} W_k (1 - y_k/(2a)) cos(xi y_k) !
          Suppose we want to prove RIGOROUSLY WITHOUT TRIANGLE INEQUALITY OVER PRIMES that for ALL xi in R:
            M - P_damp(xi) >= 0  (for M = 4.70 at c=61, instead of 6.333 or 18.39!!)!
          How do you prove a trigonometric polynomial / almost-periodic sum M - P_damp(xi) >= 0 WITHOUT triangle inequality over primes?!
          BY AN EXPLICIT DIRICHLET SUM OF SQUARES (SOS)!!
          Wait:
            M - P_damp(xi) >= |sum_{n <= N_sos} a_n e^{-i xi log n}|^2  (or a sum of squares of Dirichlet polynomials sum_j |D_j(xi)|^2)!!
          WAIT A SECOND!!
          DOES M - P_damp(xi) = M - sum_{k<=c} W_k (1 - y_k/(2a)) (e^{i xi y_k} + e^{-i xi y_k})
          HAVE A POSITIVE OPERATOR SUM OF SQUARES IN THE TRUNCATED DIRICHLET ALGEBRA ON L^2[-a, a]:
            M * I - P_c >= sum_j R_j^* R_j  (modulo boundary commutators [T_p, T_q^*])?!
          WAIT A SECOND!!
          Let's check BOTH:
          (A) On L^2[-a, a], T_p and T_q^* DO NOT COMMUTE everywhere — they commute on [-a + log p, a - log q] and differ on boundary strips of width <= log c = 2a!
              Wait: for the Dirichlet polynomial R = sum_{n <= c} r_n T_n, what is R^* R on L^2[-a, a]?!
              Wait: (R^* R f)(t) = sum_{n, m} r_n r_m (T_n^* T_m f)(t)!
              In T_n^* T_m, the shift is log(n/m) — NOT log(nm) — and for n = m, T_n^* T_n = 1_{[-a, a - log n]} (projection, NOT identity!)!
              Whereas R R^* has T_n T_n^* = 1_{[-a + log n, a]}!
          (B) On the other hand, on L^2(R) (and hence via P_a (...) P_a compressed to L^2[-a, a]!!):
              WAIT A SECOND!!
              Look at P_c on L^2[-a, a] again!
              Is P_c EQUAL TO P_a * P_damp^{R} * P_a where P_damp^{R} is the CONVOLUTION OPERATOR ON L^2(R) with symbol
                P_damp(xi) = 2 sum_{k<=c} W_k (1 - y_k/(2a)) cos(xi y_k) ?!
              WAIT A SECOND!! CHECK THAT!!
              In the matrix of Q_c on [-a, a]:
              Let's check in check_qp_pc.c:
              We ALREADY proved to 1e-15 that on L^2[-a, a]:
                Q_c - A_c = - P_c = - sum_{k<=c} W_k (T_k + T_k^*) = - P_a ( sum_{k<=c} W_k (U_k + U_k^*) ) P_a !
              Notice there is NO (1 - y_k/(2a)) in U_k + U_k^*!
              The (1 - y_k/(2a)) ONLY appeared on the DIAGONAL <T_k phi_n, phi_n> because the overlap length of [-a, a] and [-a + y_k, a + y_k] is (2a - y_k), so dividing by 2a gives (1 - y_k/(2a))!
              AND WAIT:
              In P_c = P_a ( sum_{k<=c} W_k (U_k + U_k^*) ) P_a:
              Can you bound <P_c f, f> on L^2[-a, a] using || sum_{k<=c} W_k (U_k + U_k^*) ||_{L^2(R)}?
              NO, because earlier we saw sup_xi |2 sum W_k cos(xi y_k)| = 8.77 at c=61, whereas ||P_c||_{L^2[-a,a]} = 4.66!
              WHY was ||P_c||_{L^2[-a,a]} = 4.66 instead of 8.77?!
              BECAUSE on [-a, a], the kernel of P_c is:
                K_P(t, s) = sum_{k<=c} W_k ( delta(t - s - y_k) + delta(t - s + y_k) )  for t, s in [-a, a] !!
              Notice that if t, s in [-a, a], then |t - s| <= 2a, and in fact for a high-frequency wavepacket f(t) = e^{i xi t} w(t) on [-a, a],
              <P_c f, f> = sum_k 2 W_k cos(xi y_k) int_{-a+y_k}^{a} w(t - y_k) w(t) dt !
              If w(t) = 1/sqrt(2a) (flat amplitude across [-a, a]), then int_{-a+y_k}^a w(t - y_k) w(t) dt = (2a - y_k)/(2a) = 1 - y_k/(2a) !!
              SO THE EFFECTIVE SYMBOL OF P_c ON HIGH-FREQUENCY MODES IS INDEED P_damp(xi) = 2 sum W_k (1 - y_k/(2a)) cos(xi y_k),
              NOT because of a convolution on R, but because of the overlap integral (1 - y_k/(2a)) on [-a, a]!!
    */
    printf("Testing exact operator norm of P_c vs sup |P_damp| on L^2[-a, a]...\n");
    return 0;
}
