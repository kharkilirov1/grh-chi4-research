# Attack map: what the open core is, what to hit it with, and where the walls are

**Purpose.** This is the strategic companion to `notes/unified_map.md`. It records — honestly and
with verified references — *what* the remaining open problem is, *which* machinery attacks it, *which*
routes are known dead ends, and *which* naive computational entry-points we tried and found closed.
The aim is that the next person does not spend the same ammunition.

**Standing disclaimer.** Nothing here proves, or moves materially toward proving, RH. The machinery
below *reformulates* RH exactly; it does not break it. Claims are tagged **[Thm]** (cited),
**[verified]** (checked against sources this session), **[Neg]** (a route/probe found closed).

---

## 1. The open core (three equivalent faces)

```
        Ψ(t) ≥ 0  ∀t   ⟺   c_a v̂_a --a→∞--> ξ  in H(E_ξ)   ⟺   RH
```

Everything constructive in the project is unconditional at finite `a`. The RH content is entirely in
one limit, which reduces to two analytic objects:

- **Target I — existence/regularity of the limit.** Show `c_a v̂_a` converges, as `a→∞`, to an entire
  function of exponential type in the de Branges space `H(E_ξ)`. **Then Suzuki's Lemma 2.1 forces the
  limit to be `ξ`** (an exponential-type function equal to `ξ` at every zero `γ` is `≡ ξ`, because the
  zeros number `≫ T log T` while an exponential-type function has `O(T)` zeros). Lemma 2.1 is a
  **loaded, verified tool waiting on this single input.**
- **Target II — the de Branges–Widom constant `A`.** The concentration-eigenvalue asymptotic setting
  the collective orthogonalization rate in `H(E_ξ)`. We located it (`A ≈ 3.76`, §6 of the rate note)
  but did not compute it. **`A` is NOT on the critical path to RH** — Target I + Lemma 2.1 closes RH
  without knowing `A`. `A` is "how fast", RH is "into which class".

The same core in the Krein–Langer language **[verified, Suzuki 2308.11860 + Krein–Langer]**: the screw
function `Ψ` has a spectral measure `τ` that is **non-unique at finite `a`** (all continuations are
described). The `a→∞` question — which continuation is "the ζ one" and whether the class survives the
limit — **is Target I restated.** Two languages, one open problem.

---

## 2. The machinery chain (what this object is attacked with)

Each link is an exact reformulation of RH **[Thm; Krein–Langer, de Branges, Suzuki 2308.11860 verified]**:

```
 screw Ψ positive-definite (kernel G_g ⪰ 0)
   ⟺ Q_ξ ≈ ξ′/ξ(½−iz) in the Nevanlinna class
   ⟺ inner function Θ=(i−Q)/(i+Q) well-defined
   ⟺ E_ξ in the Hermite–Biehler class (all zeros in the lower half-plane)
   ⟺ canonical system dY/dx = z·J·H(x)·Y, H(x)⪰0  (equivalently a Krein string)
   ⟺ RH.
```

The deepest layer: RH ⟺ a structural property of the **ζ structure-Hamiltonian** `H(x)` / the ζ Krein
string. The arsenal (H(G_g), Nevanlinna, Hermite–Biehler, model subspaces, de Branges spaces,
multiplication by the variable, Krein–Langer continuation, Kac–Krein moment↔canonical-system) is real
and catalogued in Suzuki 2308.11860.

---

## 3. Verified walls — do NOT point here as "open"

- **De Branges' own positivity lever is dead. [verified]** De Branges derived RH from
  `Re⟨F, F(·+i)⟩_{H(E)} ≥ 0`. **Conrey–Li** (arXiv:math/9812166, 1998; publ. *Asian J. Math.* 2000;
  communicated by Sarnak) gave numerical and analytic **counterexamples**: this positivity is **not
  satisfied** by the reproducing-kernel Hilbert space of ζ (they exhibit it via
  `Ē′(w)E(w+i)/i = −ξ′(ρ)ξ(1+ρ)` at, e.g., the 34th zero). The de Branges **framework**
  (`E_ξ ∈ HB ⟺ RH`) survives — only the specific *sufficient condition* is broken.
- **The Conrey–Li lesson generalizes. [verified, cautionary]** The natural positivity that would
  *prove* RH tends to fail. Any RH-equivalent positivity (including screw positivity, §4) is *true*
  under RH but **exactly as hard as RH** — there is no evidence a natural sufficient strengthening
  survives. Treat "criterion X is positive" as RH-hard by default.
- **Lax–Phillips scattering** — the authors themselves documented the difficulty. Dyson quasicrystals
  — a program, not a result.

---

## 4. Live fronts (real, not de Branges dead ends)

- **Screw positivity `Ψ(t) ≥ 0` past `log 2`.** Unconditionally `Ψ>0` on `[0, t₀)`, `t₀ > log 2`
  **[Thm, Suzuki 4.1]** (no primes below `log 2`). This is a **different** criterion from de Branges'
  inner product, so the *specific* Conrey–Li counterexample does not hit it. It is the most "by hand"
  face — but by §3's lesson it is still the full RH difficulty. The wall is concrete and analytic:
  at `t ≥ log 2` primes enter and the elementary monotonicity breaks; the attack is to control the
  prime sum past `log 2`. Independently reproduced here: positivity holds on `[0.1,16]`, global min
  `0.02752 @ t=8.04`, margin stable, no trend to 0 (`experiments/posscan.py`, `posrefine.py`).
- **Canonical system / Krein string inverse problem.** Recover the ζ structure-Hamiltonian `H(x)` /
  string mass from the spectrum. **Active** (Romanov–Woracek, Remling, Eichinger–Luger) and **not** a
  de Branges dead end. But honestly hard: de Branges' 1968 question "which Hamiltonians are structure
  Hamiltonians?" saw **no significant progress** for decades **[verified]**; the ζ Hamiltonian is
  solved only under special assumptions (Eichinger–Luger, "The screw line of the Riemann zeta
  function"). Not a soft target.

---

## 5. Negative probes recorded (do NOT re-spend these)

Both are naive computational entry-points to Target I / the string that we tried and found **closed**.
They matter because their failure points, consistently, at the same place: the real object lives in
the de Branges norm, and the inverse problem is ill-posed under truncation.

- **[Neg] Pointwise convergence of `c_a v̂_a` fails** (`experiments/limit_probe.py`). The true entire
  transform is `v̂_a(z) = (e^{izL}−1)·Σ xi/(z+poles)`, `L=log c`; it carries a finite-window `2π/L`
  diffraction oscillation. So `E_a` (distance to `Λ` on a fixed compact) *grows*, the normalization
  `c_a` wanders, and successive differences do **not** contract. `ξ` does not oscillate ⟹ `(★)` cannot
  be a uniform-on-compacts limit. **Attack Target I in the `H(E_ξ)` norm, not pointwise.**
- **[Neg] The Krein-string Jacobi coefficients drift with truncation** (`experiments/string_jacobi.py`).
  The discrete canonical system (Jacobi matrix of the spectral measure) has coefficients `a_n` that
  shift uniformly by `~+32` from `K=120` to `K=160`, because `2Σδ_γ` has infinite mass / no moments
  (`a_0 = Σ(1/γ)/Σ(1/γ²)` diverges). No stable string shape emerges by naive discretization —
  **consistent with the documented ill-posedness of the inverse problem.** An apparent "arithmetic
  oscillation" seen before the stability check was truncation drift, and was retracted.

---

## 6. Bottom line — what and how

- **What is open:** Target I (limit exists & is exponential-type in `H(E_ξ)`); then Lemma 2.1 finishes.
  Everything else in the chain is an exact reformulation, not a lever.
- **How to hit it:** by a **uniform-in-`a` estimate in the de Branges norm** — *not* pointwise, *not*
  by hunting structure in a truncated string (both closed, §5). The one genuinely new numerical result
  we have — the rate is concentration-geometric and archimedean-density-driven — says the metric that
  controls this is the same concentration/de Branges structure. The ammunition worth carrying: the
  double-exponential speed (a large reserve for any inequality) and Lemma 2.1 (a finished endgame
  waiting on one input).
- **What NOT to try:** de Branges' positivity lever (dead); pointwise convergence (closed); naive
  string discretization (closed). Screw positivity past `log 2` and the regularized canonical-system
  inverse are live but RH-hard.

The honest distance to RH is large. This map's value is negative and directional: it says precisely
where the difficulty sits, which tools are loaded, and which four routes are already spent.

---

## References (verified this session)

- J. B. Conrey, X.-J. Li, *A note on some positivity conditions related to zeta- and L-functions*,
  arXiv:math/9812166 (1998); *Asian J. Math.* (2000), comm. P. Sarnak.
- M. Suzuki, *Analytic theories around the simplest screw*, arXiv:2308.11860 (2023) — Hermite–Biehler,
  de Branges spaces, canonical systems, structure Hamiltonians, the H(G_g)→H(E) chain.
- M. Suzuki, *Weil's quadratic form via the screw function*, arXiv:2606.09096; and the screw-function
  paper arXiv:2206.03682 (Lemma 2.1, Thm 1.7, Thm 4.1).
- Eichinger, Luger et al., *The screw line of the Riemann zeta-function* (canonical-system inverse
  problem for ζ under special assumptions).
- Kac–Krein (Hamburger moment ↔ 2×2 canonical system); Krein–Langer (continuation of positive-definite
  functions; non-unique τ at finite range). de Branges (1968 structure-Hamiltonian question).
