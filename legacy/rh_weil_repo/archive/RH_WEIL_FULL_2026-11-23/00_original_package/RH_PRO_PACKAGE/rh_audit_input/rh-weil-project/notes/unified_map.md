# The localized Weil form and the Suzuki screw function: a unified project map

**What this is.** A consolidation of two independently developed computational lines on the same
object — (A) the **localized Weil quadratic form** `A_a` and its convergence `c_a v̂_a → ξ`, and
(B) the **Suzuki screw function** `Ψ(t)` and its positivity `Ψ ≥ 0 ⟺ RH`. The point of merging them
is not new firepower; it is **triangulation**: two different instruments, with different failure modes,
land on the *same* structure and reduce the open problem to the *same* two analytic facts.

**What this is not.** No proof, partial proof, or new attack on the Riemann Hypothesis. Everything
constructive here is **unconditional at finite `a`**; the RH content sits entirely in one limit that
neither line closes. Claims are tagged **[Thm]** (proved in cited literature), **[Num✓]** (a [Thm]
reproduced numerically here), **[Evi]** (numerical evidence, not a theorem), **[Heur]** (heuristic),
**[Neg]** (negative/corrective), **[Open]**.

---

## 0. The common object

`ξ(s) = ½ s(s−1) π^{−s/2} Γ(s/2) ζ(s)`, nontrivial zeros `ρ = ½ + iγ`. The Weil functional `W`
(archimedean + von Mangoldt prime sum + pole) gives `Q_W(v) = W(v * ṽ)`; **Weil's criterion**
`RH ⟺ Q_W(v) ≥ 0` for all `v ∈ C_c^∞`.

Two reformulations of the *same* `W`, both due to Suzuki, both equal by the explicit formula:

- **(A) Localized form.** Restrict `Q_W` to `supp v ⊆ [−a,a]`: a lower-bounded closed form with
  self-adjoint `A_a` on `L²(−a,a)`, discrete spectrum, ground state `v_a`. (`a = log λ`, prime cutoff
  `x = λ² = c`.) Refs: Connes–Consani–Moscovici arXiv:2511.22755; Suzuki arXiv:2606.09096.
- **(B) Screw function.** The even `Ψ(t)` (Suzuki arXiv:2206.03682, eq. 1.1) with **arithmetic**
  (prime) and **zero-side** representations
  `Ψ(t) = Σ_γ (1 − cos γt)/γ²`, equal by the explicit formula.

The two lines compute `A_a` (A) and `Ψ` (B); these are the positivity-form and kernel sides of one
construction.

---

## 1. The two RH-equivalent directions

| | **Direction 1 — positivity** | **Direction 2 — convergence** |
|---|---|---|
| Statement | `Ψ(t) ≥ 0 ∀t ⟺ RH` **[Thm]** (Suzuki 1.7) | `lim_{a→∞} c_a v̂_a = ξ` (★) `⟺ RH` **[Thm-equiv]** |
| Object | continuous kernel `Ψ` | ground state `v_a` of `A_a` |
| Unconditional part | `Ψ > 0` on `[0, t₀)`, `t₀ > log 2` **[Thm]** (Suzuki 4.1) | all finite-`a` structure (criticality, real zeros) **[Thm]** |
| Numerical status | `Ψ > 0` on `[0.1,16]`, min `≈0.0275` at `t≈8.04`, stable margin **[Evi]** | zeros of `v̂_a` → `γ_k`, basis-independent **[Num✓]** |
| The open gap | from `[0,0.69)` to *all* `t` | the limit `a→∞` (existence + identity) |

Both gaps **are** RH. The merge's main content is that they are the *same* gap seen two ways
(§4).

---

## 2. What is proved (cited) — the unconditional skeleton

- **[Thm]** Criticality at finite `a`: the relevant zeros are **real** at finite `a` (no `a→∞`
  needed). Suzuki arXiv:2606.09096; Connes–van Suijlekom, CMP **406**:312 (2025), Thm 6.1.
- **[Thm]** `Ψ` has both representations and `RH ⟺ Ψ ≥ 0` (Suzuki 1.1, 1.7); unconditional positivity
  on `[0,t₀)` (Suzuki 4.1).
- **[Thm]** Trace class: `G_g[a]` is trace class **unconditionally**, `Tr = 2∫_{−a}^a Ψ`
  (Suzuki 1.5). Its eigenvalues are concentration eigenvalues.
- **[Thm] Lemma 2.1 (the uniqueness engine).** An entire function of exponential type equal to a
  constant `A` at *every* zero `γ` of `ξ(½−iz)` is `≡ A`. Proof: such a function has `O(r)` zeros in
  `|z|≤r`, but the zeros of `ξ` up to height `T` number `≫ T` (`∼ T log T`; Littlewood; the simple
  zeros alone `≥ T log T`, Levinson/Conrey) — contradiction unless constant. **This is the rigorous
  form of "uniqueness of the extremal element."**
- **[Thm]** Hankel/Li-type criterion (Suzuki 1.8): `RH ⟺ det Δ_n ≥ 0 ∧ det Δ_n^{(1)} ≥ 0 ∀n`, with
  `μ_n` computable from `Ψ`. (Yields further evidence only.)

---

## 3. What is verified numerically here — and one strong structural result

- **[Num✓] The two sides agree, non-circularly.** Arithmetic `Ψ` (primes) and zero-side
  `2Σ_k (1−cos γ_k t)/γ_k²` converge to each other from below, residual = positive zero-tail
  `2Σ_{k>K} γ_k^{−2}`. Confirmed from two independent sides. Fingerprint `Ψ(0.464002)=0.0396618` (Suzuki).
- **[Num✓] Basis-independence.** Cosine basis = prolate/Slepian basis = Riemann zeros to `∼10^{-22}`;
  the read-off zeros are not a basis artifact. `γ_1` at `λ²=13` reproduced to `∼3×10^{-36}` via a
  `γ`-independent extractor (non-circular).
- **[Num✓] Cluster / common-roots.** The bottom of `A_a` is a near-degenerate cluster (dim grows
  linearly with prime count); the **common roots across the cluster** give exactly `γ_1,…,γ_m` with
  **zero spurious** — clean carrier of the zeros. Scales to **33** clean zeros at `λ²=120`.
- **[Num✓] The rate is concentration-geometric, not arithmetic (the strongest structural result).**
  The same form `Σ_ρ |v̂(γ_ρ)|²` minimized over `PW_a` from **zeros + sinc kernels alone, with no
  primes**, reproduces the engine's localization rate:
  ```
        prime-free sinc model, χ₄ zeros ≤50:  rate 3.48
        prime-free sinc model, χ₄ zeros ≤80:  rate 3.12   →  engine κ = 2.95 as zeros grow
        jitter zeros ±0.3 (fix γ₁):           rate 3.482 → 3.482   (unchanged)
  ```
  The rate is set by the **zero density** `∼ log(γq/2π)` — which is **archimedean** (Γ-factor +
  conductor) — and is **robust to the exact zero positions**. Primes only *place* individual zeros;
  the orthogonalization rate is Slepian/Widom concentration in `H(E_ξ)`.

---

## 4. The convergence of the two lines (the reason to merge)

Both directions reduce, after stripping the finite-`a` machinery, to the **same two analytic facts**:

> **(I) Existence / regularity of the limit.** Show the `a→∞` limit of `c_a v̂_a` exists and is an
> entire function of exponential type (de Branges class `H(E_ξ)`). — **Then Lemma 2.1 forces it to be
> `ξ`**, since both share the zero set `{γ}`. *(Direction 2's open core; also what Direction 1 needs to
> turn the partial positivity into global positivity.)*
>
> **(II) The de Branges–Widom concentration constant `A`.** The concentration-eigenvalue asymptotic
> governing the **collective** orthogonalization rate, in `H(E_ξ)` rather than on the sinc lattice.

Independent cross-confirmations between the lines:
- **Eigenvalue gap is not an observable.** Line A: node/eigenvalue *decoupling*, eigenvalue rate
  `r≈0.13`, conductor-*independent* (`r(χ₋₃)/r(χ₄)=1.000`). Line B: gap `∼e^{−1.3N}`, basis-`N`
  unconverged, no leveling. Same conclusion from two methods: `A` does **not** live in the spectrum.
- **`A` is a Widom/Slepian-type concentration constant** (both lines, §3 here and §5.2 of the screw
  report), `O(1)–O(10)`, archimedean-density-driven.

---

## 5. Corrective / negative results (the shared discipline)

Kept because the corrections *are* much of the result. Each was caught by validating a tempting
positive claim against ground truth.

1. **[Neg]** "Universal power-law exponent `p`" → Galerkin/basis artifact. Withdrawn (Line A).
2. **[Neg]** Second-variation / Hellmann–Feynman route needs a *simple* ground state; the ground state
   is a degenerate cluster on growing domains → route structurally stuck (Line B §4.1).
3. **[Neg]** "Companion-pencil zeros operator" is the companion linearization of the same secular
   equation — no independent content (Line B §4.2).
4. **[Neg]** Spectral gap `ε₁−ε₀` is **not** a usable observable: dps-converged but basis-`N`
   divergent, `∼e^{−1.3N}` with no plateau. Re-confirms `A ∉` spectrum (Line B §4.3 = Line A §6).
5. **[Neg]** `d ≈ 5` in the rate `exp(−κ c^{1/d})` is a **floor artifact, not the true exponent.**
   For `ζ` (`γ₁=14.13` is high) the `γ₁` read-off is floored: `c=6…10 → 1e-15` independent of band
   (`30/40/50/60` identical), then `c=18 → 7e-48`. A high-`c` floor fakes a gentle slope → large
   apparent `d`. **True `d = degree`** (`d=1` for `ζ/χ`), established by the **floor-immune direct
   `φ(u)` computation** (`κ_s = π/4` for `χ₄`) and the `√c` signature for degree 2.
6. **[Neg]** The log-periodic `|cos γa|` endpoint mechanism is **not confirmed** — tested in *both*
   lines (sign never flips, predicted period fails). The prefactor `C(γ)` endpoint story and its
   residual `≈95×` are therefore unexplained; that mechanism should be treated as unverified.
7. **[Neg]** Earlier over-claims retracted: a spurious-constant error from a hard-coded 9-digit `γ₁`;
   a "transverse dominance" result that measured the wrong object; guesses `A=4`, `A=12/π` (refuted by
   saturated `χ₄ → 2.95`). General-conductor character path in the `χ` engine remains untested/buggy
   (only explicit `χ₄`, `χ₋₃` validated).

---

## 6. The constant `A` — located, not computed

`A ≈ 3.76` (well-saturated `χ₄`; `χ₋₃ → 3.82+`, degree-2 under-saturated). **[Num✓]**
- It is the **collective sinc-concentration constant** in `H(E_ξ)` — the de Branges analog of the
  Widom (1964) / Slepian / Fuchs (1964) prolate eigenvalue-decay constants. **[Heur→Num✓]**
- It is **not** in the eigenvalue spectrum, **not** pairwise/nearest-neighbour, **not** an endpoint
  boundary layer — every reduction was tested and fails; only the collective interference captures it.
- **No closed form** emerges, and combinations of `π,e` were the wrong place to look (per the
  structural reading): a correct closed form must come from the de Branges–Widom asymptotics and must
  **simultaneously** predict the prefactor `C(γ)` (the built-in anti-numerology filter). **[Open]**

---

## 7. Status summary

| Statement | Status |
|---|---|
| `A_a`, `Ψ` are the two sides of Suzuki's `W`; equal by the explicit formula | [Thm] |
| Criticality (real zeros) at finite `a` | [Thm] (Suzuki, CvS) |
| `RH ⟺ Ψ ≥ 0`; unconditional `Ψ>0` on `[0,t₀)` | [Thm] |
| Lemma 2.1 (zero density pins any exponential-type matcher) | [Thm] |
| Two engines compute the same object; basis-independent zeros | [Num✓] |
| Cluster + common-roots extractor (33 clean zeros) | [Num✓] |
| **Rate is concentration-geometric, prime-free, density-driven** | [Num✓] |
| Positivity margin `≈0.028`, stable, no trend to 0 on `[0.1,16]` | [Evi] |
| Rate form `exp(−κ_s c^{1/d})`, `d = degree`, `κ_s = dπ q^{−1/d}` | [Heur] + [Num✓] (`φ`, `√c`) |
| `A ≈ 3.76`, de Branges–Widom-type, no closed form, universal to ~2% | [Num✓] / [Open] |
| Eigenvalue gap as observable; `d≈5`; `cos γa` mechanism | [Neg] (all three) |
| `(★)` limit / global positivity / closed `A` | [Open] = the RH content |
| Riemann Hypothesis | **untouched** |

---

## 8. The open problem, precisely, and the named tools

The single open core, three equivalent faces:
```
        Ψ(t) ≥ 0 ∀t   ⟺   c_a v̂_a --a→∞--> ξ   ⟺   RH.
```
It reduces to the two analytic facts of §4, each with its tool:

1. **Existence/regularity of the limit** in `H(E_ξ)` — an analytic (not computational) fact; once it
   holds, **Lemma 2.1** closes it to `ξ`.
2. **The de Branges–Widom constant `A`** — a research-level concentration-asymptotics computation in
   `H(E_ξ)` (not a literature lookup; classical prolate gives the *character* `O(1)–O(10)`, not the
   value).

Numerics have delivered what they can: the rate (doubly-exponential, geometric, §3), basis-invariant
zeros, the cluster/common-root structure, the refutable positivity with a stable margin, and the
location of `A` in concentration theory. **The remaining work is analytic, and is now precisely
named.**

---

## 9. Open computational forks (all modest, none closing RH)

- **Direction 1 stress test:** push `Ψ`'s positivity margin to larger `t` and finer resolution; check
  whether the margin has any structure or is featurelessly bounded away from 0. (Refutable; currently
  passing.)
- **The `A` value:** tighten the prime-free sinc model (more zeros → does the rate land on `κ`?);
  pin `A` to ±1% across ≥3 conductors and both degrees to decide universality vs. weak structure.
- **The `H(E_ξ)`–Widom asymptotic:** attempt the de Branges concentration computation directly — the
  one path to a closed `A`; any candidate must also predict `C(γ)`.
- **Drop, don't chase:** the `cos γa` log-periodic mechanism (refuted twice) and the eigenvalue gap
  (basis artifact) — both dead ends, retained only as cautions.

---

## References (as cited in the two source reports)

- Connes, Consani, Moscovici, *Zeta Spectral Triples*, arXiv:2511.22755.
- Connes, van Suijlekom, CMP **406**:312 (2025), arXiv:2511.23257.
- Suzuki, *Aspects of the screw function…*, J. London Math. Soc. **108** (2023) 1448–1487;
  arXiv:2206.03682. (`Ψ`, Lemma 2.1, Thms 1.1–1.8, 4.1.)
- Suzuki, *Weil's quadratic form via the screw function*, arXiv:2606.09096 (2026). (Constructive
  `A_a`, conjecture (★).)
- H. Widom, *Asymptotic behavior of the eigenvalues of certain integral equations II*, Arch. Rational
  Mech. Anal. **17** (1964); D. Slepian; W. H. J. Fuchs, J. Math. Anal. Appl. **9** (1964) 317.
