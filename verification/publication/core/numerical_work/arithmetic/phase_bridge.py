#!/usr/bin/env python3
"""Exact formula diagnostics for the true chi4 phase module.

The identities have elementary proofs in PHASE_BRIDGE.md. Numerical values use
70-digit mpmath, not interval arithmetic and not a GRH certificate.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import math
import mpmath as mp
import numpy as np
from scipy.special import digamma

mp.mp.dps = 70
HERE = Path(__file__).resolve().parent


def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def chi12(n):
    r = n % 12
    return 1 if r in (1, 11) else (-1 if r in (5, 7) else 0)


def S(q):
    q = Fraction(q)
    r = q-4*(q//4)
    if r in (1, 3):
        return Fraction(1, 2)
    return Fraction(int(1 < r < 3))


def H12(u):
    # Evaluated off its jumps below.
    k = math.floor(u)
    return (0, 1, 1, 1, 1, 0, 0, -1, -1, -1, -1, 0)[k % 12]


def fmt(v):
    return mp.nstr(v, 45)


def mpf(q):
    q = Fraction(q)
    return mp.mpf(q.numerator)/q.denominator


@lru_cache(None)
def psi_q(q):
    return mp.digamma(mpf(q))


def interval_weight(a, b, period):
    return (psi_q(Fraction(b)/period)-psi_q(Fraction(a)/period))/period


def phase_gram_3():
    gram = mp.matrix(3)
    means = mp.matrix(3, 1)
    for j in range(1, 13):
        u = Fraction(2*j+1, 2)
        vals = [mpf(S((u+4*k)/3)) for k in range(3)]
        w = interval_weight(j, j+1, 12)
        for a in range(3):
            means[a] += w*vals[a]
            for b in range(3):
                gram[a, b] += w*vals[a]*vals[b]
    L = mp.log(2+mp.sqrt(3))
    expected = mp.matrix([
        [mp.pi/12,
         mp.pi*(mp.sqrt(3)-1)/24-mp.log(3)/8+mp.sqrt(3)*L/12,
         mp.pi*(mp.sqrt(3)-1)/24+mp.log(3)/8-mp.sqrt(3)*L/12],
        [0, 1-mp.pi/6+mp.sqrt(3)*L/6, 1-mp.pi*(2+mp.sqrt(3))/12],
        [0, 0, 1-mp.pi/6-mp.sqrt(3)*L/6],
    ])
    for i in range(3):
        for j in range(i):
            expected[i, j] = expected[j, i]
    assert mp.norm(gram-expected) < mp.mpf('1e-60')
    assert mp.norm(means-mp.matrix([expected[i, i] for i in range(3)])) < mp.mpf('1e-60')
    return gram, means


def build_C(n):
    # Lewis--Zagier finite cotangent identity; same normalization as parent audit.
    h = mp.matrix(n)
    for j in range(1, n+1):
        coeff = [(k, chi4(k)*mp.cot(mp.pi*k/(4*j))) for k in range(1, 2*j, 2)]
        for i in range(1, n+1):
            h[i-1, j-1] = mp.fsum(mpf(S(Fraction(k*i, j)))*v for k, v in coeff)
    return h+h.T


def cross_G_H12(n, k):
    # Both functions are periodic of period 4n in u=1/x when 3 divides n.
    period = 4*n
    edges = {Fraction(j) for j in range(1, period+2)}
    for odd in range(1, 4*k+3, 2):
        q = Fraction(n*odd, k)
        if 1 < q < period+1:
            edges.add(q)
    edges = sorted(edges)
    ans = mp.mpf(0)
    for a, b in zip(edges, edges[1:]):
        u = (a+b)/2
        value = S(Fraction(k, n)*u)*H12(u)
        if value:
            ans += mpf(value)*interval_weight(a, b, period)
    return ans


def projected_gram(n):
    assert n % 3 == 0
    C = build_C(n)
    A = mp.pi*C/(4*n)
    b = mp.matrix([mp.pi*k/(4*n) for k in range(1, n+1)])
    h = mp.matrix([cross_G_H12(n, k) for k in range(1, n+1)])
    Ab = mp.lu_solve(A, b)
    Ah = mp.lu_solve(A, h)
    delta = 1-(b.T*Ab)[0]
    epsilon = mp.pi/(2*mp.sqrt(3))-(h.T*Ah)[0]
    eta = mp.log(2+mp.sqrt(3))/mp.sqrt(3)-(b.T*Ah)[0]
    assert delta > 0 and epsilon > 0
    assert delta*epsilon-eta**2 > 0
    phase_res_1 = delta+epsilon/4+eta
    phase_res_2 = delta+epsilon/4-eta
    cross_phase = delta-epsilon/4
    return dict(N=n, delta4=fmt(delta), epsilon12=fmt(epsilon), cross_eta=fmt(eta),
                correlation=fmt(eta/mp.sqrt(delta*epsilon)),
                inadmissible_H12_relative_gain=fmt(eta**2/(delta*epsilon)),
                phase1_residual_norm2=fmt(phase_res_1),
                phase2_residual_norm2=fmt(phase_res_2),
                phase_cross=fmt(cross_phase),
                residual_gram_determinant=fmt(delta*epsilon-eta**2))


def rough_character_candidate(M):
    T = 4*M
    j = np.arange(1, T+1, dtype=np.int64)
    chi = np.where(j % 2 == 0, 0, np.where(j % 4 == 1, 1, -1))
    vals = np.cumsum(chi*(np.gcd(j, M) == 1))
    weights = (digamma((j+1)/T)-digamma(j/T))/T
    mean = float(np.dot(vals, weights))
    norm2 = float(np.dot(vals*vals, weights))
    return dict(M=M, mean=mean, norm2=norm2, error2=norm2-2*mean+1,
                max_abs_value=int(np.max(np.abs(vals))), weights_sum=float(np.sum(weights)))


def common_period_data(M):
    divs = [d for d in range(1, M+1) if M % d == 0]
    period = 4*M
    seed = np.array([float(S(Fraction(2*j+1, 2*M))) for j in range(1, period+1)])
    values = []
    centered = []
    a = []
    for m in divs:
        projected = sum(np.roll(seed, -(4*M//m)*j) for j in range(m))/m
        old = np.array([float(S(Fraction(m*(2*j+1), 2*M))) for j in range(1, period+1)])
        am, bm = (m-chi4(m))/(2*m), chi4(m)/m
        assert np.max(np.abs(projected-(am+bm*old))) < 1e-14
        values.append(projected)
        centered.append(bm*old)
        a.append(am)
    j = np.arange(1, period+1)
    w = (digamma((j+1)/period)-digamma(j/period))/period
    vals = np.array(values).T
    cent = np.array(centered).T
    gram = vals.T@(w[:, None]*vals)
    gram_centered = cent.T@(w[:, None]*cent)
    trace_expected = math.pi/(4*M)*sum(1/m for m in divs)
    assert abs(np.trace(gram_centered)-trace_expected) < 1e-13
    return dict(M=M, divisors=divs, marked_coefficients=a,
                joint_gram=gram.tolist(),
                centered_trace=float(np.trace(gram_centered)),
                centered_trace_formula=trace_expected,
                joint_minus_marked_rank_one_norm=float(np.linalg.norm(gram-np.outer(a,a), 2)))


if __name__ == '__main__':
    # Exact rational-point checks of the finite-character decomposition.
    checks = 0
    for denominator in range(2, 10):
        for numerator in range(1, 12*denominator):
            u = Fraction(numerator, denominator)
            if u.denominator == 1:
                continue
            phi = [S((u+4*j)/3) for j in range(3)]
            assert phi[1]-phi[2] == H12(u)
            assert phi[0]+phi[1]+phi[2] == 2-S(u)
            checks += 1
    for m in (3, 5, 7, 9, 15):
        for ell in range(1, m):
            exact_modulus = mp.sin(mp.pi*ell*(m-1)/(2*m))**2/(m*mp.sin(mp.pi*ell/m)**2)
            for u in (Fraction(1, 3), Fraction(7, 3), Fraction(17, 4), Fraction(29, 5)):
                val = mp.fsum(mp.exp(-2j*mp.pi*ell*j/m)*mpf(S((u+4*j)/m)) for j in range(m))/mp.sqrt(m)
                assert abs(abs(val)**2-exact_modulus) < mp.mpf('1e-60')
    gram, means = phase_gram_3()
    rows = [projected_gram(n) for n in (3, 6, 12, 24, 48)]
    for prev, curr in zip(rows, rows[1:]):
        # A sufficient contraction test from the two actual residual directions.
        kappa = abs(mp.mpf(prev['correlation']))
        theta = mp.sqrt(mp.mpf(curr['epsilon12'])/mp.mpf(prev['epsilon12']))
        curr['previous_scale_transfer_theta'] = fmt(theta)
        curr['previous_scale_marked_kappa'] = fmt(kappa)
        curr['contraction_test_kappa_exceeds_theta'] = bool(kappa > theta)
        eps_drop = mp.mpf(prev['epsilon12'])-mp.mpf(curr['epsilon12'])
        eta_drop = mp.mpf(prev['cross_eta'])-mp.mpf(curr['cross_eta'])
        gain = eta_drop**2/eps_drop
        full_gain = mp.mpf(prev['delta4'])-mp.mpf(curr['delta4'])
        assert gain <= full_gain
        curr['admissible_H12_increment_gain'] = fmt(gain)
        curr['admissible_H12_relative_gain'] = fmt(gain/mp.mpf(prev['delta4']))
        curr['fraction_of_full_gain_captured'] = fmt(gain/full_gain)
    result = dict(status='exact identities; 70-digit diagnostics, not intervals; GRH not proved',
                  decomposition_checks=checks,
                  phase3_means=[fmt(x) for x in means],
                  phase3_gram=[[fmt(gram[i, j]) for j in range(3)] for i in range(3)],
                  projected_two_conductor_grams=rows,
                  common_period_data=[common_period_data(M) for M in (15,105)],
                  rough_character_candidates=[rough_character_candidate(M) for M in (3,15,105,1155,15015,255255)])
    (HERE/'phase_bridge_results.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
