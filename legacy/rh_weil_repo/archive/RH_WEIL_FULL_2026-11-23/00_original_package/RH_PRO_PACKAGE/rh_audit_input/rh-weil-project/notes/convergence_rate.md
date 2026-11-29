# Convergence rate of zero-localization for the localized Weil form

**A computational study (research note).**

---

## 0. Scope and honest disclaimer

This note studies **how fast a known instrument converges**, not the Riemann Hypothesis.

The instrument is the **localized Weil quadratic form** `A_a` of Connes–Consani–Moscovici and
Suzuki (the restriction of the Weil explicit-formula quadratic form to functions supported on an
interval `[-a, a]`, `a = log λ`). For this object it is already known *from the literature* that:

- `A_a` is the localized CCM form (Suzuki, *Weil's quadratic form via the screw function*,
  arXiv:2606.09096), and its construction **does not depend on RH**;
- the lowest eigenvalue is simple with an **even** ground state, and the zeros of its transform
  `v̂_a` are **real** at finite `a` (criticality; Suzuki §5.2–5.3 + Connes–van Suijlekom,
  CMP 406:312 (2025), arXiv:2511.23257, Thm 6.1);
- whether `c_a·v̂_a → ξ` as `a → ∞` (Suzuki eq. 1.2) is a **conjecture**, *not a theorem*.

Everything below sits **behind that open conjecture**. We do **not** prove the conjecture, we do
**not** prove RH, and the "criticality" (real zeros at finite `a`) is a *cited* result, not ours.
What is genuinely ours is a quantitative, computational characterization of the **rate** at which
the zeros of `v̂_a` track the true zeros, plus a partial analytic explanation of that rate.

Status labels used throughout: **[proved]** rigorous; **[heuristic]** saddle/asymptotic argument,
not made rigorous; **[numerical]** measured, with stated caveats; **[open]**.

---

## 1. Object and notation

For a completed L-function `Λ_L(s) = (q/π)^{(s+a₀)/2} Γ((s+a₀)/2) … L(s)` of degree `d` and
conductor `q`, write its critical-line restriction `Φ(z) = Λ_L(½ + iz)` (even, entire, order 1).
The engine assembles the localized Weil form in a trigonometric (or DPSS) basis on the interval,
extracts the ground eigenvector, and reads its transform's zeros `z_k(c)`, where `c = λ²` is the
**prime budget** (primes up to `c` enter). The quantity of interest is the **localization error**

```
err_loc(c; γ_k) = | z_k(c) − γ_k |,
```

with `γ_k` the true zero (computed independently to high precision).

Engines used: `ζ` (Riemann, `d=1, q=1`, has a pole), `χ₄` (`d=1, q=4`), `χ₋₃` (`d=1, q=3`),
and the elliptic curve **11a1** (`d=2, q=11`, weight 2). The `χ` and degree-2 engines were built
this study and validated against high-precision reference zeros (e.g. `χ₋₃` reads its lowest zero
`8.03973715568…` to `1.2×10⁻³²`).

---

## 2. Methodology and the traps that were removed

The single most important methodological point: **naive measurements of the rate are contaminated**,
and most of the work was removing the contamination. Three traps, all identified and corrected:

1. **Galerkin/basis contamination [numerical].** At *fixed* prime budget `c`, the read-off zero
   still moves as the basis size (band) grows (e.g. `χ₄`, `c=30`: error `5.6×10⁻¹⁷ → 0` as
   `band 22 → 48`). So any "rate in `c`" measured at fixed band mixes localization with the
   basis convergence (the basis grows like `∝ log c`). An early apparent "**universal power law
   `c^{-p}`** with `p ≈ 15–41`" was shown to be **this artifact**, not a property of `A_a`.

2. **Self-reference hides the localization error.** Measuring `|z(c) − z(c_max)|` (self-convergence)
   cancels the localization error by construction. The true error needs an **absolute** reference
   `γ_k` (high-precision `findroot` on the L-function).

3. **Incomplete band-saturation biases the rate low.** The true `err_loc(c)` is the
   band → ∞ plateau. Under-saturation overestimates `err_loc` more at large `c`, flattening the
   curve and biasing the decay rate **downward**.

All quantitative statements below use the absolute reference, `findroot`-based extraction (no
bisection floor), and band chosen/extrapolated toward saturation.

---

## 3. Main empirical law

**[numerical]** Across the four L-functions, the basis-saturated localization error is well
described by

```
        err_loc(c; γ) ≈ C(γ) · exp( − A · d π · (c/q)^{1/d} ),       c = λ².
```

Equivalently `err_loc ~ exp(−κ c^{1/d})` with `κ = A·κ_s` and `κ_s = d π q^{−1/d}`.

Two pieces of this are on much firmer footing than the third (the constant `A`), so they are
separated below.

---

## 4. The form of the exponent (degree and conductor)

### 4.1 Saddle-point derivation **[heuristic]**

`φ(u) = (1/2π)∫ Φ(z) e^{izu} dz`. Since `Φ` is entire of order 1, shift the contour to `Im z = R`
and use the Stirling growth of the Γ-factor. The saddle sits at `R* = (2π/q) e^{2u}` (degree 1),
giving

```
φ(u) ~ exp( − (π/q) e^{2u} )      (degree 1),
```

and for degree `d` the gamma argument scales like `d/2`, producing a **degree-dependent form**

```
φ(u) ~ exp( − κ_s · c^{1/d} ),     κ_s = d π q^{−1/d},   c = e^{2u_max}.
```

So the exponent is `c` for `d=1` and `√c` for `d=2`. This is **why no single power `p` could ever
have been universal across degrees**: degree 2 is not even the same functional form.

### 4.2 Numerical confirmation of the form **[numerical]**

- **Direct computation of `φ(u)`** (no saddle) for `χ₄`: the decay rate `−d ln|φ|/d(e^{2u})`
  climbs `0.66 → 0.70 → 0.73 →` toward **`π/4 = 0.785`** as `u` grows. This **confirms `κ_s = π/4`**
  for `χ₄` directly, independent of the saddle.
- **Degree-2 `√c` signature** (11a1, lowest zero): `−d ln(err)/d(√c)` is **constant** (≈ 6.8) while
  `−d ln(err)/dc` falls as `≈ κ/(2√c)` (e.g. predicted `0.72, 0.40` vs measured `0.68, 0.39`).
  This is the decisive qualitative confirmation that degree 2 obeys `exp(−κ√c)`, **not** `exp(−κc)`.
- **Conductor dependence `1/q`.** Saturated rates give `κ(χ₋₃)/κ(χ₄) ≈ 1.35` versus the predicted
  `(π/3)/(π/4) = 4/3 ≈ 1.333` (within ~2%). The `ζ` case (`q=1`) predicts the largest rate
  (`κ_s = π`); consistently, its error fell below the `dps`-floor and could not be measured — i.e.
  `ζ` reads its zeros "essentially exactly", explained by `q=1`, **not** by its pole.

The **leading message** of §4: the convergence rate's *form* is governed entirely by the
**archimedean Γ-factor and the conductor** — the arithmetic of the primes does **not** appear in it.
(*Conceptual reading, [heuristic]: prime data move the zeros tangentially along the critical line;
the transverse rate that pins them to the line is archimedean and universal. This is an intuition
consistent with the Connes program, not a theorem.*)

---

## 5. The height prefactor `C(γ)`

**[heuristic + numerical]** Linearizing `z_k − γ_k = −E_a(γ_k)/ξ'(γ_k)` with
`E_a(γ) = −∫_{|u|>a} φ(u) e^{−iγu} du` and evaluating the tail at its endpoint gives

```
        err_loc ≈ |cos(γa)| / ( κ_s c · |ξ'(γ)| ) · exp(−κ_s c),
```

so `C(γ) ∝ 1/|ξ'(γ)|`. On the critical line `|ξ'(γ)| ~ e^{−(π/4)γ}`, hence `C(γ) ~ e^{+(π/4)γ}`:
**higher zeros are read less accurately.**

- Direction and order: confirmed. For `χ₄` at `c=20`, the `1/|ξ'(γ)|` factor accounts for the
  *direction* and a factor `~1600` of the height ratio.
- **Honest gap:** the *measured* ratio between the `γ≈16.3` and `γ≈6.0` zeros was `≈1.3×10⁵`, i.e.
  there remains an **unexplained `≈95×`** beyond `1/|ξ'(γ)|·cos(γa)`. The endpoint estimate is not
  the full prefactor; the residual is part of the variational structure (see §7).

---

## 6. Decoupling: superconvergence of the nodes

**[numerical]** A clean and (to us) surprising result. The lowest eigenvalue converges *slowly*:

```
        ε₀(c) − ε₀(∞)  ~  e^{−r c},   r ≈ 0.13       (χ₄),
```

while the zeros converge *fast* (`κ ≈ 3` for the same `χ₄`). At `c=16` the eigenvalue gap is `~0.05`
but the zero error is `~10⁻²⁰`. **The eigenvalue and the eigenfunction's nodes are decoupled; the
nodes converge ~20× faster than the eigenvalue.**

Consequence: the constant `A` (§7) does **not** live in the eigenvalue spectrum. Any approach that
extracts `A` from `ε₀(c)` (e.g. a de Branges Hamiltonian read through its lowest eigenvalue) would
measure the slow constant `~0.13`, missing `A` entirely. This was verified *before* building such a
Hamiltonian, and is the reason that route was abandoned.

Interpretation (standard for local vs. global characteristics): the eigenvalue is a global integral
and needs the whole eigenfunction to settle; a node is a *local* feature and locks in early. `A` is a
constant of **local node-locking**, not of global energy.

**The decoupling is also in the conductor-scaling [numerical].** A natural guess (that the eigenvalue
carries the same archimedean `1/q` scaling as the zeros, so that `r = A_eig·κ_s` and the `20×` is just
`A/A_eig`) was **tested and refuted**. Measuring `ε₀(c)` for `χ₄` and `χ₋₃` on the same grid:

```
        ε₀(χ₄,c) − ε₀(χ₋₃,c) = −0.57536 = −2·log(4/3),  at ALL c (10..22)
        local r identical for both:  0.142, 0.116, 0.099   →   r(χ₋₃)/r(χ₄) = 1.000
```

The conductor enters `ε₀` **only as a constant shift** (the `BND` term); the entire `c`-dependence is
identical across conductors. So the eigenvalue rate `r ≈ 0.12` is **conductor-independent** — set by
the archimedean kernel and interval geometry, *not* scaled by `1/q`. Meanwhile the zero rate `κ ∝ 1/q`
*is* conductor-dependent. Hence the eigenvalue and the nodes differ not only by `~20×` in magnitude but
**by their very scaling law** (geometry vs. archimedean `1/q`): two genuinely different mechanisms, not
two constants of one. The picture `κ/r = A/A_eig` does **not** hold.

---

## 7. The constant `A`: what it is, and what we could and could not do

### 7.1 Characterization **[heuristic, believed correct]**

In the spectral form `⟨A_a v, v⟩ = Σ_ρ |v̂(γ_ρ)|²`, the ground state is the unit, type-`a` function
that is **maximally orthogonal to the reproducing (sinc) kernels at every zero `γ_ρ`**. Naive
truncation `φ·1_{[−a,a]}` is `L²`-optimal but does **not** exploit this orthogonality, so it leaks
at the slow rate `κ_s`. The true ground state does exploit it; the resulting **variational gain in
node-locking** is the constant `A`:

```
        κ_measured = A · κ_s,     A > 1.
```

That `A` is a *real* gain (not a saddle error) is established because `κ_s = π/4` was confirmed by
direct computation of `φ` (§4.2), while the measured rate is `≈ 3.7×` larger.

### 7.2 Why `A` is hard **[open]**

Pairwise / nearest-neighbour estimates of the residual leak do **not** decay (the sinc overlaps
`sin(aΔγ)/(πΔγ)` oscillate without decreasing). The exponential gain arises only from the
**collective** destructive interference of *all* kernels at once — exactly the full de Branges
extremal problem in `H(E_Φ)`, which is the **quantitative content of Suzuki's conjecture (1.2)**.
Every simple reduction we tried (boundary layer, nearest neighbour, eigenvalue spectrum) was checked
and **fails to capture `A`**. This is a correct localization of the difficulty, not a derivation.

### 7.3 Numerical value **[numerical]**

Removing the saturation bias (rate rises with band) gives, for the cleanest case:

| L | `d` | `q` | `κ_s = dπq^{−1/d}` | saturated `κ` | `A = κ/κ_s` | status |
|---|----|----|------|------|------|--------|
| `χ₄`   | 1 | 4  | `π/4 = 0.785` | **2.952** (plateaued) | **3.756** | clean |
| `χ₋₃`  | 1 | 3  | `π/3 = 1.047` | ≈ 4.0 (still rising)  | ≈ 3.82    | not fully saturated |
| 11a1   | 2 | 11 | `2π/√11 = 1.89` | ≈ 6.8 (under-sat.)  | ≈ 3.6     | under-saturated |
| `ζ`    | 1 | 1  | `π = 3.14`    | below `dps` floor     | —         | not measurable |

**Honest conclusions about `A`:**

- `A` is **larger** than first thought (~3.76 for the well-saturated `χ₄`, up from ~3.7).
- The clean guesses are **refuted**: `A = 4` (would need `κ(χ₄)=π=3.14`) and `A = 12/π` (would need
  `κ(χ₄)=3.0`) are both excluded — `χ₄` plateaus at `2.95`.
- **No recognizable closed form** emerges (`e^{4/3}=3.79`, `12/π=3.82` are each ~1% off and not
  justified at this precision).
- **Universality holds only to ~2%** (`χ₄ → 3.76`, `χ₋₃ → 3.82+`); whether `A` is exactly universal
  or has weak conductor/degree structure is **not resolved** at the attainable precision.

`A` therefore looks like an irreducible frontier constant, consistent with being the open
quantitative conjecture rather than a tidy normalization.

### 7.4 `A` is concentration-geometric, not arithmetic **[numerical — the strongest structural result]**

The characterization in §7.1–7.2 was tested directly with a **prime-free model**. We minimise the
*same* quadratic form `Σ_ρ |v̂(γ_ρ)|²` over the Paley–Wiener space `PW_a`, but built **only from the
zeros and the sinc reproducing kernels — containing no prime numbers at all**. Representing `v̂` by its
Nyquist samples and the leak as the residual `v̂₀(γ_1)` of the ground state, the leak's decay rate in
`c` is:

```
        sinc-only model, χ₄ zeros up to γ_max=50:   rate = 3.482
        sinc-only model, χ₄ zeros up to γ_max=80:   rate = 3.116
        full engine (with primes), saturated:        κ   = 2.952
```

Two facts:

1. **The prime-free model reproduces the engine's rate.** As the zero set grows (`γ_max` 50→80, zeros
   20→37) the model rate moves monotonically `3.48 → 3.12 → … toward 2.95`. The residual gap is finite
   truncation of the zero set and Nyquist discretization — the model is faithful.
2. **The rate is robust to the exact zero positions.** Holding `γ_1` fixed and **jittering all other
   zeros by ±0.3** (≈10% of the spacing, destroying their arithmetic fluctuations while preserving the
   density) leaves the rate *identical to 3 digits* (`3.482 → 3.482`).

**Conclusion.** The localization rate — and hence `A` — is a **collective sinc-concentration constant**,
of the Slepian/Fuchs/Widom prolate type but in the de Branges space `H(E_Φ)`. It is determined by the
**zero density** `~ log(γq/2π)`, which is **archimedean** (the `Γ`-factor and conductor), and *not* by
the arithmetic of the primes or the exact zero positions. The primes enter only by *placing* individual
zeros; they have no effect on the *rate* at which the ground state orthogonalizes against them. This
explains, mechanistically, the earlier observation that "the rate contains no prime arithmetic" (§4.2,
§3): the rate was never arithmetic to begin with — it is concentration geometry driven by archimedean
density.

This does **not** yield a closed form for `A` (the model confirms the *mechanism* and reproduces the
rate to ~20% at the zero-set sizes reached, not the exact value), and does **not** touch RH. The
literature match is structural only: classical prolate eigenvalue-decay constants are `O(1)`–`O(10)`
of this kind (Slepian; Fuchs 1964; Widom 1964), but the classical time–bandwidth operator is not our
archimedean/de Branges operator, so no specific numerical identification is claimed.

---

## 8. Status summary

| Statement | Status |
|---|---|
| `A_a` is the localized CCM/Suzuki form; criticality (real zeros at finite `a`) | cited (Suzuki, CvS) |
| `c_a v̂_a → ξ` as `a→∞` (qualitative convergence) | **open** (Suzuki conj. 1.2) |
| Form of the rate `exp(−κ_s c^{1/d})`, `κ_s = dπ q^{−1/d}` | **[heuristic]**, saddle |
| `κ_s = π/4` for `χ₄` | **[numerical]**, direct `φ` |
| degree-2 `√c` form; conductor `1/q`; arithmetic absent from the rate | **[numerical]** (4 functions) |
| `C(γ) ∝ 1/|ξ'(γ)| ~ e^{(π/4)γ}` | **[heuristic]** + partial **[numerical]** (≈95× residual) |
| Eigenvalue/node decoupling (superconvergence of nodes) | **[numerical]** |
| Eigenvalue rate `r` is conductor-*independent* (decoupling is in the scaling law too) | **[numerical]** |
| `A` = collective node-locking variational gain | **[heuristic]** characterization |
| `A` is concentration-geometric (prime-free sinc model reproduces rate; robust to zero jitter) | **[numerical]** |
| `A ≈ 3.76`, no closed form, universal to ~2% | **[numerical]** |
| closed value / exact universality of `A` | **[open]** = quantitative content of (1.2) |
| Riemann Hypothesis | **untouched** |

---

## 9. Things explicitly *not* claimed

- Not a proof, partial proof, or new attack on RH.
- Not a proof of Suzuki's convergence conjecture; all results sit behind it.
- The "rate has no arithmetic / transverse-force" reading is **intuition**, not a theorem, and is
  in any case a restatement of why the picture is consistent with RH, not a lever proving it.
- The `ζ` instrument reads zeros "exactly" partly because its critical line can be baked into the
  normalization (Part-I caveat); for `ζ` specifically (`q=1`) this is also consistent with the
  largest archimedean rate. We did not disentangle these for `ζ`.

---

## 10. Honest record of self-corrections (method discipline)

Kept because the corrections *are* much of the result:

1. "Universal power-law exponent `p`" → **basis/Galerkin artifact** + narrow window. Withdrawn.
2. Saddle `exp(−κc)` form first doubted on noisy data → **re-confirmed** by direct `φ` computation.
3. A claimed degree-2 "bad-prime bug" → **mis-diagnosis**; the original Satake code was already
   correct for every prime power that appears (`11² = 121 > c`); the attempted "fix" introduced an
   error and was reverted.
4. Guesses `A = 4` and `A = 12/π` → **refuted** by saturated `χ₄`.
5. "`A` lives in the eigenvalue spectrum / de Branges via `ε₀`" → **refuted** by the decoupling test
   (eigenvalue rate `~0.13`, not `~3`).
6. The general-conductor character path in the `χ` engine is **untested/buggy**; only the explicit
   `χ₄`, `χ₋₃` paths are validated.
7. "Eigenvalue rate is archimedean-scaled, `r ∝ 1/q`, so `20× = A/A_eig`" → **refuted**: `r` is
   conductor-*independent* (`r(χ₋₃)/r(χ₄) = 1.000`, not `4/3`). The decoupling is deeper than a ratio
   of two constants of one theory.
8. "`A` is a concentration constant" went from heuristic to **numerically supported**: a prime-free
   sinc/de-Branges model reproduces the rate (→`κ` as the zero set grows) and is invariant under
   zero-position jitter. This is a positive confirmation, not a withdrawal.

---

## 11. Possible next steps (all modest, none closing RH)

- **The lever for `A` is now identified**: it is a de Branges-space analogue of a prolate
  (Slepian/Fuchs/Widom) eigenvalue-asymptotic constant (§7.4). A closed form, if one exists, should
  come from the asymptotics of the finite-Fourier / sinc operator on `H(E_Φ)` with archimedean
  density — *not* from combinations of `π` and `e`. Any candidate must, per the built-in
  anti-numerology filter, simultaneously predict the prefactor `C(γ)`.
- Pin `A` to ±1% with full band-saturation across ≥3 conductors and both degrees to **decide
  universality vs. weak structure** (a clean, finite numerical fact); cross-check against the
  prime-free sinc model at larger `γ_max` (which already trends `3.48→3.12→…` toward `κ`).
- **Untested (Point 4):** the `cos(γa)` factor predicts **log-periodic oscillation** of `err_loc(c)`
  at fixed `γ` (period set by `γ`, since `a = ½log c`). Confirming it would validate the endpoint
  mechanism and clean the residual `≈95×` in `C(γ)`; its absence would falsify that mechanism.
- The qualitative-convergence direction (§4.1) is the *easier* open part: a naive-truncation trial
  shows **∃** a type-`a` function with a zero within `e^{−κ_s c}` of `γ_k`. The genuinely open part
  is the **identification/uniqueness** of the extremal element — that the limit is *exactly* `ξ` —
  which is a statement of a different type than any rate bound, and is where Suzuki (1.2) really sits.
- A literature pass to confirm which of the above is genuinely new versus implied by existing
  CCM / Suzuki / de Branges results.
