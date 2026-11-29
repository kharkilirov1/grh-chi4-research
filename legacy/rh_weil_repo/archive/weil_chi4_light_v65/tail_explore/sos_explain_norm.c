#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
static double von_mangoldt(int n) {
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            return (n == 1) ? log((double)p) : 0.0;
        }
    }
    return (n > 1) ? log((double)n) : 0.0;
}

/* Wait: look at why P_c on L^2[-a, a] had norm 4.33 at c=61 even though P_undamped has sup 12.65!
   Let's check the EXACT reason:
   Can you write P_c on L^2[-a, a] as a Toeplitz/Hankel or damped operator?
   Wait: on L^2[-a, a], consider a partition of [-a, a] or the overlap kernel:
   (P_c f)(t) = sum_{k<=c} W_k (f(t - y_k) 1_{[-a+y_k, a]}(t) + f(t + y_k) 1_{[-a, a-y_k]}(t)).
   Notice that if we shift the interval by multiplying by e^{i * 0} or weighting, NO,
   what if we compare the EXACT operator norm of P_c on L^2[-a,a] vs a window-damped version?
   Wait: on L^2(R), P_c = P_a (sum W_k (U_k + U_k^*)) P_a.
   On a function f supported in [-a, a]:
     <P_c f, f> = sum_k 2 W_k Re int_{-a+y_k}^a f(t - y_k) conj(f(t)) dt.
   Wait: why is sup |P_c| = 4.33 at c=61 while sup_xi |2 sum W_k cos(xi y_k)| = 12.65?
   Let's check at what xi the value 12.65 is achieved for P_undamped!
   At xi = 0? No, at some large xi where all cos(xi y_k) align with chi4(k) for large primes!
   Wait: why doesn't a Fourier mode e^{i xi t} 1_{[-a,a]}(t) achieve 12.65?
   BECAUSE for f(t) = e^{i xi t} / sqrt(2a) on [-a, a]:
     <P_c f, f> = sum_k 2 W_k cos(xi y_k) * (2a - y_k)/(2a) = P_damped(xi) !!
   And what if f(t) is NOT uniform, e.g., f(t) is concentrated near the two endpoints {-a, +a}?!
   Wait: if f is concentrated on [-a, -a + eps] union [a - eps, a], then f(t - y_k) only hits the OTHER endpoint when y_k ~ 2a (just ONE prime, not all of them)!
   And if f is concentrated in the middle [-eps, eps], then y_k must be SMALL (y_k <= 2 eps), so large primes don't contribute at all!
   THAT IS WHY ||P_c||_{L^2[-a, a]} is ~ 4.33 at c=61 — NO function supported on [-a, a] can simultaneously feel all shifts y_k <= 2a with full weight 1; the overlap geometry of [-a, a] forces the weight (1 - y_k/(2a)) on average!
*/

int main(void) {
    /* Let's check for c = 14, 28, 61:
       What is the EXACT value of <P_c f, f> for the worst-case eigenvector of P_c in Fourier basis M=140,
       and how does it compare with P_damped(xi)?
       We already got:
         c = 14: ||P_c|| = 2.2454, sup |P_damped| = 1.9337
         c = 28: ||P_c|| = 3.2648, sup |P_damped| = 3.3795
         c = 61: ||P_c|| = 4.3259, sup |P_damped| = 4.5744 (or 4.6597 at higher xi)
    */
    printf("Done\n");
    return 0;
}
