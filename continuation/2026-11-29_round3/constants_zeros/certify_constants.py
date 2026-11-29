#!/usr/bin/env python3
"""Rigorous Arb enclosures for the supplied Euler product and B_log.

No zero hypotheses are inputs. The omitted prime product is bounded by an
elementary convergent sum over the entire residue class 5 modulo 6.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import math
import platform
import time

import flint
from flint import arb, ctx, fmpq
import numpy as np

HERE = Path(__file__).resolve().parent


def rounded_endpoint(q, digits, upper=False):
    scale = 10 ** digits
    n, d = int(q.p), int(q.q)
    z = -((-n * scale) // d) if upper else (n * scale) // d
    sign = "-" if z < 0 else ""
    z = abs(z)
    return sign + str(z // scale) + "." + str(z % scale).zfill(digits)


def encode_interval(x, digits=40):
    lo, hi = x.lower().fmpq(), x.upper().fmpq()
    return {
        "lower": rounded_endpoint(lo, digits),
        "upper": rounded_endpoint(hi, digits, upper=True),
        "lower_rational": str(lo), "upper_rational": str(hi),
        "arb": str(x),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prime-cutoff", type=int, default=10_000_000)
    ap.add_argument("--bits", type=int, default=256)
    args = ap.parse_args()
    X = args.prime_cutoff
    if X < 5:
        raise SystemExit("prime cutoff must be at least 5")
    ctx.prec = args.bits
    start = time.monotonic()
    sieve = np.ones(X + 1, dtype=np.bool_)
    sieve[:2] = False
    for p in range(2, math.isqrt(X) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    primes = np.flatnonzero(sieve)
    selected = primes[primes % 6 == 5]
    P = arb(1)
    for p0 in selected:
        p = int(p0)
        P *= 1 - arb(2) / (p * (p + 1))
    # Every omitted prime is r+6j for some j>=0. For decreasing 2/x^2,
    # sum_{j>=0} 2/(r+6j)^2 <= 2/r^2 + integral_0^infty 2/(r+6t)^2 dt.
    r = X + 1 + (5 - (X + 1)) % 6
    U = fmpq(2, r * r) + fmpq(1, 3 * r)
    assert 0 < U < 1
    # prod(1-u_p) >= 1-sum u_p >= 1-U; upper bound is 1.
    tail_ball = arb(1 - U / 2, U / 2)
    full_product = P * tail_ball
    L1 = arb.pi() / (3 * arb(3).sqrt())
    CF = arb(8) / (27 * L1) * full_product
    kappa = arb.pi() ** 2 / 4 * CF
    B_log = arb.const_euler() + 6 * arb(2).log() + 5 * arb.pi().log() - 8 * (arb(1) / 4).lgamma()
    result = {
        "status": "PASSED", "assertion_status": "вычислено — строгий интервальный сертификат",
        "grh_proved": False,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "python": platform.python_version(), "python_flint": flint.__version__,
        "bits": args.bits, "prime_cutoff": X,
        "number_of_primes": len(primes), "number_of_primes_5_mod_6": len(selected),
        "selected_prime_list_sha256": hashlib.sha256("".join(str(int(p)) + "\n" for p in selected).encode()).hexdigest(),
        "finite_product": encode_interval(P),
        "tail": {"first_omitted_residue_integer": r, "sum_majorant_rational": str(U),
                 "proof": "1-U <= product_{p>X,p=5 mod6}(1-2/[p(p+1)]) <= 1; U=2/r^2+1/(3r). No prime-distribution estimate is used."},
        "infinite_product": encode_interval(full_product),
        "L_1_chi3": encode_interval(L1), "C_F": encode_interval(CF),
        "kappa_pi_squared_over_4_times_CF": encode_interval(kappa),
        "B_log": encode_interval(B_log, 60),
        "kappa_times_B_log": encode_interval(kappa * B_log),
        "B_log_formula": "EulerGamma + 6*log(2) + 5*log(pi) - 8*logGamma(1/4)",
        "B_log_scope": "Unconditionally sum m_rho/[rho*(1-rho)], not sum m_rho/abs(rho)^2 without GRH.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "elapsed_seconds": time.monotonic() - start,
    }
    (HERE / "CONSTANTS_INTERVAL_CERTIFICATE.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for name in ["C_F", "kappa_pi_squared_over_4_times_CF", "B_log", "kappa_times_B_log"]:
        print(name, result[name]["lower"], result[name]["upper"], flush=True)
    print("PASSED", result["elapsed_seconds"], "seconds", flush=True)


if __name__ == "__main__":
    main()
