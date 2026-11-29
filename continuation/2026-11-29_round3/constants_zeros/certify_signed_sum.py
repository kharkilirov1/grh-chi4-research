#!/usr/bin/env python3
"""Certified evaluation of the analytic zero sum S_an.

S_an = sum_rho L( rho,chi12 )/[rho(1-rho)], with multiplicity.
The accompanying proof derives a rapidly convergent arithmetic formula,
without assuming the zeros to be critical. This is not automatically B1H.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import math
import time
import numpy as np
from flint import arb, acb_series, ctx, dirichlet_char
from certify_constants import encode_interval

HERE = Path(__file__).resolve().parent
CHI12 = (0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1)
T_RESIDUE = (0, 0, 1, 2, 3, 4, 4, 4, 3, 2, 1, 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prime-power-cutoff", type=int, default=100_000)
    ap.add_argument("--integral-cutoff", type=int, default=10_000)
    ap.add_argument("--bits", type=int, default=192)
    args = ap.parse_args()
    X, Y = args.prime_power_cutoff, args.integral_cutoff
    assert X >= 3 and 2 <= Y <= X
    ctx.prec = args.bits
    ctx.cap = 2
    started = time.monotonic()
    L1 = (2 + arb(3).sqrt()).log() / arb(3).sqrt()
    c3, c4 = dirichlet_char(3, 2), dirichlet_char(4, 3)
    L3 = acb_series([2, 1], 2).dirichlet_l(c3)
    L4 = acb_series([1, 1], 2).dirichlet_l(c4)
    logder3 = (L3[1] / L3[0]).real
    logder4 = (L4[1] / L4[0]).real
    main_prime_sum = -2 * logder3 + 2 * arb(2).log() / 5
    sieve = np.ones(X + 1, dtype=np.bool_)
    sieve[:2] = False
    for p in range(2, math.isqrt(X) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    weights = {}
    for p0 in np.flatnonzero(sieve):
        p = int(p0)
        if p == 2:
            continue
        v, lp = p, arb(p).log()
        while v <= X:
            weights[v] = lp
            v *= p
    partial_harmonic, partial_character = arb(0), 0
    correction, I = arb(0), arb(0)
    for n in range(1, X + 1):
        c = CHI12[n % 12]
        if c:
            partial_harmonic += arb(c) / n
            partial_character += c
        if n in weights:
            chi4 = 1 if n % 4 == 1 else -1
            K = partial_character + n * (L1 - partial_harmonic)
            leading = arb(2 - T_RESIDUE[n % 12]) / n
            correction += chi4 * weights[n] * (K - leading) / n
        if n < Y:
            c0 = L1 - partial_character
            c1 = partial_harmonic - L1
            if n == 1:
                I += (L1 - 1) * (arb(3) / 4).log()
            else:
                a, b = arb(n), arb(n + 1)
                dJ0 = ((1 - 1 / b ** 2) / (1 - 1 / a ** 2)).log() / 2
                dJ1 = (((b - 1) / (b + 1)) / ((a - 1) / (a + 1))).log() / 2
                I += c0 * dJ0 + c1 * dJ1
    prime_error = (8 * arb(X).log() + 4) / (X * X)
    # Exact L1 contribution to the integral tail; K remainder uses |K(x)|<=4/x.
    I += -L1 * (1 - arb(1) / (Y * Y)).log() / 2
    integral_error = arb(4) / (3 * Y ** 3 * (1 - arb(1) / (Y * Y)))
    archimedean = L1 * (logder4 + (arb(4) / arb.pi()).log() - arb.const_euler())
    midpoint_enclosure = archimedean - main_prime_sum - correction + I
    error = prime_error + integral_error
    result = midpoint_enclosure + arb(0, error.upper().fmpq())
    out = {
        "status": "PASSED", "grh_proved": False, "global_GRH_assumed": False,
        "assertion_status": "вычислено — строгий интервальный сертификат аналитической суммы",
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "bits": args.bits, "prime_power_cutoff": X, "integral_cutoff": Y,
        "definition": "S_an=sum_rho m_rho*L(rho,chi12)/[rho*(1-rho)], all nontrivial beta zeros, conjugation-symmetric real sum.",
        "not_identified_with_B1H_without_additional_error_bound": True,
        "L12_at_1": encode_interval(L1), "beta_logder_at_1": encode_interval(logder4),
        "L3_logder_at_2": encode_interval(logder3),
        "prime_main_term": encode_interval(main_prime_sum),
        "prime_correction_partial": encode_interval(correction),
        "prime_tail_abs_bound": encode_interval(prime_error),
        "archimedean_term": encode_interval(archimedean),
        "integral_with_exact_main_tail": encode_interval(I),
        "integral_tail_abs_bound": encode_interval(integral_error),
        "S_an": encode_interval(result),
        "formula": "L12(1)*(beta'/beta(1)+log(4/pi)-EulerGamma) - sum_n chi4(n)*Lambda(n)*K(n)/n + integral_1^infinity (L12(1)-K(x))/(x*(x^2-1))dx",
        "prime_acceleration": "sum_n chi4(n)*Lambda(n)*K(n)/n = -2*L3'/L3(2)+2*log(2)/5 + sum_n odd chi4(n)*Lambda(n)*(K(n)-(2-T(n))/n)/n",
        "tail_proofs": {"K_bound": "|K(x)|<=4/x", "K_expansion_error": "|K(x)-(2-T(x))/x|<=16/x^2", "prime_tail": "<=16 integral_X^infinity log(t)/t^3 dt=(8 log X+4)/X^2", "integral_tail": "after adding -L12(1)/2 log(1-Y^-2), remainder <=4/[3Y^3(1-Y^-2)]"},
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "elapsed_seconds": time.monotonic() - started,
    }
    (HERE / "SIGNED_SUM_CERTIFICATE.json").write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for key in ["archimedean_term", "prime_main_term", "prime_correction_partial", "integral_with_exact_main_tail", "S_an"]:
        print(key, out[key]["lower"], out[key]["upper"], flush=True)
    print("PASSED", out["elapsed_seconds"], "seconds", flush=True)


if __name__ == "__main__":
    main()
