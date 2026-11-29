#!/usr/bin/env python3
"""Independent finite checks of the joint-energy response.

No source archive from the answer's author was available.
Large-cutoff values are binary64 diagnostics, not interval enclosures.
The full-period small-cutoff norms use mpmath at 80 decimal digits.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import digamma

HERE = Path(__file__).resolve().parent
mp.mp.dps = 80
CUTS = (22027, 65536, 262144, 1048576)
REFERENCES = {
    22027: (0.0341580799852, 0.000297591703873),
    65536: (0.0282956850429, 0.000229693583309),
    262144: (0.0209275914818, 0.000198213461026),
    1048576: (0.0173329109348, 0.000135046943468),
}
BOUNDARY_TOL = 2e-9
WINDOW_TOL = 2e-11


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def arithmetic_table(limit):
    prime = np.ones(limit + 1, dtype=np.bool_)
    prime[:2] = False
    for p in range(2, math.isqrt(limit) + 1):
        if prime[p]:
            prime[p*p::p] = False
    mu = np.ones(limit + 1, dtype=np.int8)
    mu[0] = 0
    for p in np.flatnonzero(prime):
        mu[p::p] *= -1
        square = int(p)*int(p)
        if square <= limit:
            mu[square::square] = 0
    indices = np.arange(limit + 1)
    character = np.zeros(limit + 1, dtype=np.int8)
    character[1::4] = 1
    character[3::4] = -1
    return mu, mu * character


def R_mp(M):
    ell = M + (M % 2 == 0)
    return mp.mpf(chi(ell))/4 * (
        mp.digamma(mp.mpf(ell+2)/4) - mp.digamma(mp.mpf(ell)/4))


def harmonic_tail_table(last):
    """Backward recurrence, with one remote endpoint computed at 80 digits."""
    result = np.empty(last + 1, dtype=np.float64)
    result[0] = np.nan
    result[last] = float(R_mp(last))
    for m in range(last - 1, 0, -1):
        result[m] = result[m+1] + chi(m)/m
    return result


def step_tail_integral_period(z):
    """Integrate S on [4j+1,4j+3); infinite interval sums use digamma."""
    q = np.floor(z/4).astype(np.int64)
    remainder = z - 4*q
    inactive_before = remainder < 1
    active = (remainder >= 1) & (remainder < 3)
    next_q = q + (~inactive_before)
    result = 0.25*(digamma(next_q+0.75)-digamma(next_q+0.25))
    result[active] += 1/z[active] - 1/(4*q[active]+3)
    return result


def step_tail_integral_R(z):
    """Right-continuous version I_S(z)=R(floor z+1)+S(z)/z, valid at jumps."""
    floor = np.floor(z).astype(np.int64)
    tails = harmonic_tail_table(int(floor.max())+2)
    state = ((floor % 4 == 1) | (floor % 4 == 2)).astype(np.float64)
    return tails[floor+1] + state/z


def boundary_and_window(D, a, U):
    T = math.log(D)
    delta = math.sqrt(math.log(T))/(T*T)
    ns = np.arange(1, D+1, dtype=np.float64)
    coefficient = a[1:D+1].astype(np.float64)*np.log(D/ns)/T
    coefficient[-1] = 0.0
    nz = coefficient != 0
    n = ns[nz]
    c = coefficient[nz]
    z = n*delta
    period_integrals = step_tail_integral_period(z)
    recurrence_integrals = step_tail_integral_R(z)
    period_linear = math.fsum(c*period_integrals)
    recurrence_linear = math.fsum(c*recurrence_integrals)
    boundary_period = delta*period_linear**2
    boundary_recurrence = delta*recurrence_linear**2

    w = np.zeros(D+1, dtype=np.float64)
    w[1:] = coefficient/ns
    suffix = np.cumsum(w[::-1], dtype=np.float64)[::-1]
    first = D//3
    first_width = 1-(D % 3)/3
    tails = suffix[first+1:D+1]
    first_window_suffix = math.fsum(tails[1:]**2) + first_width*tails[0]**2

    # On x in [j,j+1), the integral of [U(u)-U(x)]du/u is constant.
    js = np.arange(first, D, dtype=np.float64)
    U_cells = U[first:D]
    log_lengths = np.log1p(1/js)
    integrated_U = np.cumsum((U_cells*log_lengths)[::-1])[::-1]
    signed_increment = integrated_U-U_cells*np.log(D/js)
    first_window_increments = (
        math.fsum(signed_increment[1:]**2)
        + first_width*signed_increment[0]**2)/(T*T)

    beta = math.pi/4
    C = math.fsum(w[1:])
    q = beta*C
    Umin = float(U[1:D+1].min())
    Umax = float(U[1:D+1].max())
    b_E2 = 24*math.exp(-T)*T*T/math.log(T) + (
        math.pi**2/4)*math.exp(-T)/(T*T)
    sqrt_bound = (math.pi/2)*math.sqrt(delta)+15/(T*math.sqrt(delta))+math.sqrt(b_E2)
    full_bound = 256/math.sqrt(math.log(T))
    supplied_B, supplied_W = REFERENCES[D]
    row = {
        "D": D, "T": T, "delta": delta, "D_times_delta": D*delta,
        "boundary_period_integral": boundary_period,
        "boundary_harmonic_recurrence": boundary_recurrence,
        "boundary_route_difference": abs(boundary_period-boundary_recurrence),
        "boundary_supplied": supplied_B,
        "boundary_supplied_difference": abs(boundary_recurrence-supplied_B),
        "boundary_linear_period": period_linear,
        "boundary_linear_recurrence": recurrence_linear,
        "max_point_kernel_difference": float(np.max(np.abs(period_integrals-recurrence_integrals))),
        "first_window_suffix": first_window_suffix,
        "first_window_U_increments": first_window_increments,
        "first_window_route_difference": abs(first_window_suffix-first_window_increments),
        "first_window_supplied": supplied_W,
        "first_window_supplied_difference": abs(first_window_suffix-supplied_W),
        "max_increment_identity_difference": float(np.max(np.abs(signed_increment-T*tails))),
        "q_D": q, "q_D_rate_bound": (1+2/beta)/T,
        "U_min_over_1_through_D": Umin, "U_max_over_1_through_D": Umax,
        "U_upper_bound": 2/beta,
        "boundary_sqrt_bound_20": sqrt_bound,
        "boundary_bound_A": full_bound,
        "scalar_window_upper_bound": (4/(beta*beta))*D*(
            2-(math.log(3)**2+2*math.log(3)+2)/3)/(T*T),
    }
    checks = {
        "boundary_routes_agree": row["boundary_route_difference"] <= BOUNDARY_TOL,
        "boundary_matches_displayed_value": row["boundary_supplied_difference"] <= BOUNDARY_TOL,
        "window_routes_agree": row["first_window_route_difference"] <= WINDOW_TOL,
        "window_matches_displayed_value": row["first_window_supplied_difference"] <= WINDOW_TOL,
        "window_inside_remaining_interval": D*delta > 3,
        "U_within_elementary_bounds": Umin >= -1e-12 and Umax <= 2/beta+1e-12,
        "q_rate_finite_check": abs(q-1) <= row["q_D_rate_bound"]+1e-12,
        "sqrt_majorant_finite_check": math.sqrt(boundary_recurrence) <= sqrt_bound+1e-12,
        "full_majorant_finite_check": boundary_recurrence < full_bound,
        "window_scalar_majorant_finite_check": first_window_suffix <= row["scalar_window_upper_bound"]+1e-12,
    }
    checks = {name:bool(value) for name,value in checks.items()}
    row["checks"] = checks
    row["passed"] = all(checks.values())
    return row


def full_period_norm(D, a):
    c = {n:mp.mpf(int(a[n]))*mp.log(mp.mpf(D)/n)/mp.log(D)
         for n in range(1,D) if a[n]}
    period = 4*math.lcm(*c)
    norm = mp.mpf(0)
    for j in range(1,period):
        # S(y/n) is constant on each unit interval.
        value = mp.fsum(v for n,v in c.items() if (j//n) % 4 in (1,2))
        if value:
            norm += value*value*(mp.digamma(mp.mpf(j+1)/period)
                                 -mp.digamma(mp.mpf(j)/period))/period
    return c, period, norm


def discrete_tail_check(D, a, N=200000):
    c_mp, period, full = full_period_norm(D, a)
    table = harmonic_tail_table(N+2)
    js = np.arange(1,N+1,dtype=np.int64)
    K = np.zeros(N,dtype=np.float64)
    for n,v in c_mp.items():
        K += float(v)/n*table[(js+n-1)//n]
    partial = math.fsum(K*K)
    gap = float(full-mp.mpf(partial))
    rho = 3*(1-math.pi/4)
    L = math.fsum(abs(float(v)) for v in c_mp.values())
    bound = rho*rho*L*L/(N-1)
    references = {
        5: (0.856301201410154,1.1114261e-6,3.5967710e-6),
        11:(0.874598697422556,1.1595638e-6,8.7873230e-6),
    }
    expected_J,expected_gap,expected_bound = references[D]
    return {
        "D":D,"N":N,"period":period,"working_precision_digits_full_norm":80,
        "J_full_period":mp.nstr(full,55),
        "K_partial_norm_binary64":partial,"gap":gap,"rho":rho,
        "L_D":L,"tail_upper_bound":bound,
        "supplied_J":expected_J,"supplied_gap":expected_gap,
        "supplied_tail_bound":expected_bound,
        "J_supplied_difference":abs(float(full)-expected_J),
        "gap_supplied_difference":abs(gap-expected_gap),
        "bound_supplied_difference":abs(bound-expected_bound),
        "passed":bool(gap>=-2e-13 and gap<=bound+2e-13
            and abs(float(full)-expected_J)<=2e-12
            and abs(gap-expected_gap)<=2e-13
            and abs(bound-expected_bound)<=2e-13),
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",default=str(HERE/"joint_boundary_numeric_checks.json"))
    args=parser.parse_args()
    expected=HERE/"EXPECTATIONS.md"
    if not expected.exists():
        raise SystemExit("Frozen expectations file is required")
    _,a=arithmetic_table(max(CUTS))
    U=np.zeros(len(a),dtype=np.float64)
    U[1:]=np.cumsum(a[1:]/np.arange(1,len(a),dtype=np.float64))
    boundaries=[boundary_and_window(D,a,U) for D in CUTS]
    discrete=[discrete_tail_check(D,a) for D in (5,11)]
    report={
        "status":"PASSED_FINITE_DIAGNOSTICS" if all(r["passed"] for r in boundaries+discrete) else "FAILED",
        "scope":"Independent pasted-text verification; original ZIP not available.",
        "infinite_bound_machine_verified":False,
        "full_norm_bounded_subsequence_proved":False,
        "precision_note":"Binary64 diagnostics; 80-digit full-period J is not an interval certificate.",
        "expectations_sha256":hashlib.sha256(expected.read_bytes()).hexdigest(),
        "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "boundary_tolerance":BOUNDARY_TOL,
        "first_window_tolerance":WINDOW_TOL,
        "boundary_and_first_window":boundaries,
        "discrete_norm":discrete,
    }
    Path(args.output).write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"status":report["status"],"boundary_cutoffs":list(CUTS),
       "discrete_cutoffs":[5,11],
       "max_boundary_route_difference":max(r["boundary_route_difference"] for r in boundaries),
       "max_window_route_difference":max(r["first_window_route_difference"] for r in boundaries)},indent=2))
    return 0 if report["status"]=="PASSED_FINITE_DIAGNOSTICS" else 1


if __name__=="__main__":
    raise SystemExit(main())
