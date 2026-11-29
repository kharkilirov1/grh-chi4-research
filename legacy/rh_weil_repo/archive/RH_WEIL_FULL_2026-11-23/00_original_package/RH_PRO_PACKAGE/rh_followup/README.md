# Reproduce the RH/Weil follow-up

This directory contains the follow-up analysis of the user-supplied project.
Read `../rh_followup_report.md` for scope, conclusions, and limitations.
These computations do not prove RH or GRH.

## Layout and dependencies

Keep the archive's directory structure intact. In particular:

```
rh_corrected_engine.py
rh_audit_input/rh-weil-project/src/localized/
rh_followup/spectral/
rh_followup/convergence/
```

The scripts require Python 3 and mpmath. The saved runs used Python 3.12 and
mpmath 1.4.1. In a suitable Python environment:

```bash
python3 -m pip install mpmath==1.4.1
```

No internet access is needed for the experiments once mpmath is installed.
Matrix construction uses elementary prime-power sums and archimedean factors.
The completed Dirichlet L-functions are used for validation only.

## Run from the extracted archive's root

Independent convolution checks and sector comparison:

```bash
python3 rh_followup/spectral/independent_checks.py
```

Forty configurations using the corrected original engine:

```bash
python3 rh_followup/spectral/run_sweep.py --q 3 --dps 60
python3 rh_followup/spectral/run_sweep.py --q 4 --dps 60
```

Nine larger-basis calculations using the analytic moment engine:

```bash
python3 rh_followup/spectral/large_basis.py
```

Cross-character profile comparison (six configurations; a few minutes):

```bash
python3 rh_followup/convergence/validate_profile.py
```

A single configuration may be requested as `q:c:N:dps`, for example:

```bash
python3 rh_followup/convergence/validate_profile.py 4:40:90:110
```

Exact rational formal perturbation, then analysis of the stored profile runs:

```bash
python3 rh_followup/convergence/prolate_expansion.py
python3 rh_followup/convergence/summarize_profiles.py
```

The preliminary original-engine profile probe can also be repeated:

```bash
python3 rh_followup/convergence/probe.py
```

Scripts write their results beside themselves and overwrite the same-named
result files when rerun. Timings and last-place numerical digits may vary.

## Parameter conventions

- `c` is the prime-power cutoff; logarithmic support length is `log(c)`.
- `N` is the largest Fourier index: the even matrix has size `N+1`.
- The original `band` parameter sets
  `N = int(band * log(c) / (2*pi)) + 5`; it is not the matrix dimension.
- The Fourier transform must be centered before comparing values to the
  even completed L-function. Roots alone cannot detect the missing phase.
- `eps` always means the scalar-corrected value in the new result files.
- Direct quadrature and arbitrary precision are not interval certification.
- Polynomial residuals in `prolate_expansion.py` are exactly checked with
  rational arithmetic. Their asymptotic applicability to Weil minimizers is
  a separate, unresolved mathematical question.

The `q=3` implementation uses the real primitive odd character chi_-3;
`q=4` uses chi_4. Other conductors and the degree-two engine are not covered
by the new analytic matrix implementation.
