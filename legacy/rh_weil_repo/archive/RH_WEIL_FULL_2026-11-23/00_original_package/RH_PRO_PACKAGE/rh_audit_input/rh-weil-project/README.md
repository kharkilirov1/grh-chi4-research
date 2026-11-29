# RH via the localized Weil form and the Suzuki screw function — project repo

A cleaned, self-contained consolidation of two computational lines on the same object, with the
synthesis notes, the strategic attack map, and reproducible experiments. Filtered to the **validated**
engines and the experiments that stand behind stated results; scratch and the superseded Part-I
instrument are omitted (they remain in the original `rh-weil-engine.zip`).

## Honest scope

**No progress toward proving RH.** Everything constructive is unconditional at finite `a`; the RH
content sits in one limit that neither line closes. What the project delivers is a precise *map*: two
independent lines triangulating one structure, one genuine (modest) structural result, a disciplined
set of corrections, and a verified account of which attack routes are open vs. walled. See
`notes/unified_map.md` for the tagged claims and `ATTACK_MAP.md` for strategy.

## Layout

```
README.md            this file
ATTACK_MAP.md        strategy: the open core, machinery chain, verified walls, closed probes
notes/
  unified_map.md            both lines under one frame; the open problem reduced to two named facts
  convergence_rate.md       Line-A research note (rate, decoupling, the constant A, self-corrections)
  screw_function_report.md  Line-B report (screw function, Direction 1 positivity)
src/
  localized/         Line A — localized Weil form A_a engines (validated: chi4, chi3, deg2, zeta)
  screw/             Line B — Suzuki screw function Psi (validated) + its basis deps
experiments/         reproducible scripts, each mapped to a result below
```

## Engines (all arbitrary-precision, mpmath)

Line A `src/localized/`: `chimod.py` (χ₄), `chi3mod.py` (χ₋₃), `deg2mod.py` (deg-2, elliptic 11a1),
`rh_weil_prolate_hp.py` (ζ, has pole). Only these explicit paths are validated.
Line B `src/screw/`: `rh_weil_screw.py` (screw `Ψ`, validated against fingerprints), plus
`rh_weil_prolate_basis.py`, `rh_weil_prolate_full.py`, `qcf_sin.py`.

## Experiments — how to run and what each shows

Line-A engine scripts import the engine, so run from `src/localized/`:
```bash
cd src/localized && PYTHONPATH=. python3 ../../experiments/<name>.py
```
Screw scripts run from `src/screw/`; the self-contained scans run anywhere.

| Script | Result | Sign |
|---|---|---|
| `phidirect.py` | direct `φ(u)` → `κ_s=π/4`, i.e. `d=degree=1` (floor-immune) | + |
| `sincmodel.py` | prime-free sinc/zeros model reproduces the rate (3.48) | + |
| `tighten.py` | γ_max=80 → 3.12, trending to engine `κ=2.95`: gap was truncation | + |
| `jitter.py` | rate unchanged under ±0.3 zero jitter → density/geometry, not arithmetic | + |
| `gaprate.py` | eigenvalue gap `r≈0.13` vs fast zeros — the decoupling | + |
| `eigscale.py` | `r(χ₋₃)/r(χ₄)=1.000` — eigenvalue rate conductor-*independent* | + |
| `zrate.py`, `zband.py` | ζ `γ₁` read-off is floored (`d≈5` is a floor artifact, true `d=1`) | − (correction) |
| `screwval.py` | Line-B screw fingerprints + non-circular explicit-formula check | + (validation) |
| `posscan.py`, `posrefine.py` | Direction 1: `Ψ>0` on `[0.1,16]`, min `0.02752 @ 8.04`, stable margin | + |
| `limit_probe.py` | Target-I probe: pointwise convergence of `c_a v̂_a` FAILS (window oscillation) | − (route closed) |
| `string_jacobi.py` | Krein-string coefficients drift with truncation `K` (ill-posed) | − (route closed) |

## Headline results

1. **Rate is concentration-geometric, prime-free, archimedean-density-driven** (sinc model + jitter).
   The one genuine structural result.
2. **`A ≈ 3.76`** located as a de Branges–Widom concentration constant; not computed; not on the RH
   critical path.
3. **Decoupling**: eigenvalue rate (conductor-independent) and node rate (`∝1/q`) are different
   mechanisms; `A ∉` spectrum.
4. **Direction 1** (screw positivity) independently reproduced; margin stable.
5. **Corrections/closed routes**: `d≈5`=floor; `cos γa`=unconfirmed; eigenvalue gap=basis artifact;
   pointwise limit + naive string = closed; de Branges positivity lever = dead (Conrey–Li).

## The open problem, precisely

`Ψ≥0 ∀t ⟺ c_a v̂_a → ξ in H(E_ξ) ⟺ RH`, reducing to: **(I)** existence/regularity of the limit in
`H(E_ξ)` → Suzuki Lemma 2.1 → `ξ`; **(II)** the de Branges–Widom constant `A` (not on the critical
path). The attack is analytic — a uniform de Branges-norm estimate — not pointwise and not a truncated
string hunt (both closed). Full strategy and verified references in `ATTACK_MAP.md`.

## Environment

Python 3.12, `mpmath` 1.3, `numpy`, `scipy`. `eigsy` on 30–60-dim matrices at dps 40–55 takes minutes.
Convergence is fast enough that low zeros hit the precision floor quickly — track near-edge/high zeros
or use band-saturated absolute references.
