"""Finite diagnostic audit; no claim of a uniform infinite norm bound."""
from __future__ import annotations
from pathlib import Path
import hashlib
import json
import math
import numpy as np
import mpmath as mp

HERE = Path(__file__).resolve().parent
CUTOFFS = (200, 400, 800, 1600, 3200, 6400)

def mobius(limit: int) -> np.ndarray:
    mu = np.ones(limit + 1, dtype=np.int8)
    mu[0] = 0
    prime = np.ones(limit + 1, dtype=bool)
    prime[:2] = False
    for p in range(2, limit + 1):
        if prime[p]:
            mu[p::p] *= -1
            mu[p*p::p*p] = 0
            prime[p*2::p] = False
    return mu

def chi_array(limit: int) -> np.ndarray:
    vals = np.zeros(limit + 1, dtype=np.int8)
    vals[1::4] = 1
    vals[3::4] = -1
    return vals

def energy_record(c: np.ndarray, D: int, chi: np.ndarray) -> dict:
    jump = np.zeros(2 * D + 1, dtype=float)
    for n in np.flatnonzero(c):
        jump[n::n] += c[n] * chi[1:2 * D // n + 1]
    block = np.cumsum(jump)[D:2 * D] - np.sum(c) / 2
    energy = float(np.dot(block, block))
    mean = float(np.mean(block))
    variance = float(np.dot(block - mean, block - mean))
    mean_energy = D * mean * mean
    residual = abs(energy - variance - mean_energy)
    assert residual <= 1e-10 * max(1.0, energy)
    return dict(energy=energy, mean=mean, variance=variance,
                mean_energy=mean_energy,
                mean_energy_fraction=mean_energy / energy,
                decomposition_residual=residual)

def direct_high_precision(D: int, mu: np.ndarray) -> dict:
    mp.mp.dps = 70
    coeff = []
    for n in range(1, D + 1, 2):
        if mu[n]:
            c = int(mu[n]) * (1 if n % 4 == 1 else -1)
            coeff.append((n, c * (1 - mp.log(n) / mp.log(D))))
    result = {}
    for label, unsigned in [('signed', False), ('unsigned', True)]:
        cc = [(n, abs(c) if unsigned else c) for n, c in coeff]
        vals = []
        for m in range(D, 2 * D):
            vals.append(mp.fsum(c * ((1 if m // n % 4 in (1, 2) else 0) - mp.mpf('0.5'))
                                for n, c in cc))
        energy = mp.fsum(v*v for v in vals)
        mean = mp.fsum(vals) / D
        variance = mp.fsum((v - mean)**2 for v in vals)
        assert abs(energy - variance - D*mean*mean) < mp.mpf('1e-60')
        result[label] = dict(energy=str(energy), mean=str(mean), variance=str(variance))
    return result

def exact_ceiling_d32(D: int) -> int:
    q = math.isqrt(D ** 3)
    return q if q*q == D**3 else q + 1

def main() -> None:
    mu = mobius(max(CUTOFFS))
    chi = chi_array(2 * max(CUTOFFS))
    records = []
    advertised_signed = (0.1047, 0.1971, 0.2076, 0.1150, 0.1077, 0.2031)
    advertised_unsigned = (0.00078, 0.00051, 0.00033, 0.000289, 0.000286, 0.000291)
    for D, signed_ad, unsigned_ad in zip(CUTOFFS, advertised_signed, advertised_unsigned):
        c = np.zeros(D + 1, dtype=float)
        c[1:] = mu[1:D+1] * chi[1:D+1] * (1 - np.log(np.arange(1, D+1)) / math.log(D))
        signed = energy_record(c, D, chi)
        unsigned = energy_record(np.abs(c), D, chi)
        signed_ratio = signed['energy'] * math.log(D)**2 / D**2
        unsigned_ratio = unsigned['energy'] * math.log(D)**2 / D**3
        entry = dict(D=D, signed=signed, unsigned=unsigned,
                     signed_ratio=signed_ratio, unsigned_ratio=unsigned_ratio,
                     unsigned_to_signed=unsigned['energy']/signed['energy'],
                     advertised_signed_ratio=signed_ad, advertised_unsigned_ratio=unsigned_ad,
                     signed_rounding_difference=signed_ratio-signed_ad,
                     unsigned_rounding_difference=unsigned_ratio-unsigned_ad)
        if D in (200, 400):
            hp = direct_high_precision(D, mu)
            entry['direct_70_dps'] = hp
            for label, data in [('signed', signed), ('unsigned', unsigned)]:
                err = abs(mp.mpf(str(data['energy'])) - mp.mpf(hp[label]['energy']))
                assert err / max(mp.mpf(1), mp.mpf(hp[label]['energy'])) < mp.mpf('1e-10')
                entry[f'{label}_relative_float_vs_mp_error'] = str(err / max(mp.mpf(1), mp.mpf(hp[label]['energy'])))
        records.append(entry)
    mp.mp.dps = 70
    tail = []
    for D in (2, 3, 4, 10, 100, 400):
        R = exact_ceiling_d32(D) - 1
        r = mp.mpf(R)
        numerator = 75*D/r + 150*D**3/r**2
        new = numerator / mp.log(D)**2
        old = (300*D/r + 400*D**3/r**2 + 3*mp.mpf(D)**4/(8*r**3)) / mp.log(D)**2
        tail.append(dict(D=D, R=R, numerator=str(numerator), new_bound=str(new),
                         old_bound=str(old), old_to_new=str(old/new)))
        assert numerator <= (mp.mpf(375) if D < 4 else mp.mpf(11700)/49)
    finite_max = max(((75*D/(exact_ceiling_d32(D)-1) + 150*D**3/(exact_ceiling_d32(D)-1)**2), D)
                     for D in range(2, 100001))
    finite_max_after4 = max(((75*D/(exact_ceiling_d32(D)-1) + 150*D**3/(exact_ceiling_d32(D)-1)**2), D)
                           for D in range(4, 100001))
    beta_prime_generic_diff = mp.diff(lambda s: mp.dirichlet(s, [0, 1, 0, -1]), 1)
    beta_prime = mp.dirichlet(1, [0, 1, 0, -1], derivative=1)
    beta_prime_gamma = mp.pi/4 * (mp.euler + 2*mp.log(2) + 3*mp.log(mp.pi)
                                  - 4*mp.loggamma(mp.mpf(1)/4))
    assert abs(beta_prime-beta_prime_gamma) < mp.mpf('1e-60')
    density = 4 / mp.pi**2
    alpha = mp.pi/4 - 1 - beta_prime
    beta = 1 - mp.pi/4
    profile = lambda t: mp.mpf('0.5') + alpha*t + beta*t*mp.log(t)
    integral = mp.quad(lambda t: profile(t)**2, [1,2])
    power_integral = lambda p: (mp.power(2, p+1)-1)/(p+1)
    expanded = (mp.mpf('0.25') + alpha*power_integral(1)
                + beta*mp.diff(power_integral, 1)
                + alpha**2*power_integral(2)
                + 2*alpha*beta*mp.diff(power_integral, 2)
                + beta**2*mp.diff(power_integral, 2, 2))
    assert abs(integral-expanded) < mp.mpf('1e-60')
    mean = mp.quad(profile, [1,2])
    unsigned_profile = dict(beta_prime_at_one=str(beta_prime),
                            beta_prime_gamma_identity=str(beta_prime_gamma),
                            beta_prime_independent_residual=str(abs(beta_prime-beta_prime_gamma)),
                            beta_prime_generic_diff_inaccurate=str(beta_prime_generic_diff),
                            beta_prime_generic_diff_error=str(beta_prime_generic_diff-beta_prime),
                            density=str(density),
                            limiting_energy_constant=str(density**2*integral),
                            limiting_mean_constant=str(density*mean),
                            limiting_mean_energy_constant=str(density**2*mean**2),
                            limiting_variance_constant=str(density**2*(integral-mean**2)),
                            limiting_mean_energy_fraction=str(mean**2/integral),
                            quadrature_vs_expansion_residual=str(abs(integral-expanded)))
    assert mp.mpf('0.00025') < density**2*integral < mp.mpf('0.00035')
    small_cutoff_controls = [dict(D=D, normalized_total_norm=str(mp.pi/4*mp.log(D)**2))
                             for D in (2,3)]
    assert all(mp.mpf(row['normalized_total_norm']) < mp.mpf(11700)/49 for row in small_cutoff_controls)
    result = dict(status='PASSED_FINITE_DIAGNOSTICS',
                  infinite_uniform_bound_proved=False,
                  methodology='Exact unit-cell integration; jump convolution float64, independent direct steps at 70 dps for D=200,400',
                  expectations_sha256=hashlib.sha256((HERE/'NUMERIC_EXPECTATIONS.md').read_bytes()).hexdigest(),
                  signed_unsigned=records, tail_majorants=tail,
                  coefficient_bound_algebra='D=2:375; D=3:207; D>=4:R>=7D^(3/2)/8, numerator<=11700/49<239',
                  finite_coefficient_max=dict(value=finite_max[0], D=finite_max[1]),
                  finite_coefficient_max_D_ge_4=dict(value=finite_max_after4[0], D=finite_max_after4[1]),
                  unsigned_profile=unsigned_profile,
                  uniform_239_small_case_controls=small_cutoff_controls,
                  data_dependence='No CSV or previous numerical outputs used')
    (HERE/'first_answer_numeric_checks.json').write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps({'status':result['status'], 'ratios':[{k:r[k] for k in ('D','signed_ratio','unsigned_ratio','unsigned_to_signed')} for r in records],
                      'tail_majorants':tail, 'maxima':[finite_max,finite_max_after4],
                      'unsigned_profile':unsigned_profile,
                      'uniform_239_small_case_controls':small_cutoff_controls}, ensure_ascii=False, indent=2))

if __name__ == '__main__':
    main()
