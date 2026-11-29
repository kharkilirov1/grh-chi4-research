#!/usr/bin/env python3
"""Finite diagnostic Blaschke filter; trusted Python callables, never a GRH proof.

See README_RU.md for the callable contract and uncertainty policy.  The input
table is diagnostic float64 output.  Exact rational arithmetic on its decimal
tokens does not turn those tokens into certified values of the L2 projections.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import hashlib
import importlib
import importlib.util
import inspect
import itertools
import json
import math
from pathlib import Path
import re
import sys
from types import MappingProxyType
from typing import Any, Callable, Iterable, Mapping

# A trusted plugin may import Scalar from the public module while this file is
# running as __main__.  Both names must denote the same class objects.
if __name__ == "__main__":
    sys.modules["blaschke_twin_filter"] = sys.modules[__name__]

HERE = Path(__file__).resolve().parent
DEFAULT_INPUT = HERE.parent / "inputs/antigravity/research/2026-11-29/spectral_and_blaschke_sync/high_k13_results.json"
LAMBDAS = (Fraction(3, 10), Fraction(1, 2), Fraction(7, 10), Fraction(9, 10))


class UnknownEvaluation(Exception):
    """Insufficient precision, missing data, or a resource limit prevents a vote."""


def rational(value: Any) -> Fraction:
    if isinstance(value, Fraction):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise UnknownEvaluation("Nonfinite numeric value")
        return Fraction(str(value))
    try:
        return Fraction(value)
    except (ValueError, TypeError, ZeroDivisionError) as error:
        raise UnknownEvaluation("Expected a finite real scalar") from error


@dataclass(frozen=True, eq=False)
class Scalar:
    """Exact rational interval arithmetic around a *diagnostic* uncertainty budget.

    Input radii are explicit heuristic guards, not certified error estimates for
    the source Cholesky solve.  Comparisons return bool only for separated ranges;
    overlap raises UnknownEvaluation.  No implicit float conversion is allowed.
    """
    lo: Fraction
    hi: Fraction

    def __post_init__(self):
        object.__setattr__(self, "lo", rational(self.lo))
        object.__setattr__(self, "hi", rational(self.hi))
        if self.lo > self.hi:
            raise UnknownEvaluation("Reversed scalar bounds")

    @classmethod
    def exact(cls, value: Any) -> "Scalar":
        x = rational(value)
        return cls(x, x)

    @classmethod
    def guarded(cls, value: Any, radius: Any) -> "Scalar":
        x, r = rational(value), rational(radius)
        if r < 0:
            raise UnknownEvaluation("Negative uncertainty guard")
        return cls(x - r, x + r)

    @property
    def midpoint(self) -> Fraction:
        return (self.lo + self.hi) / 2

    @property
    def radius(self) -> Fraction:
        return (self.hi - self.lo) / 2

    def diagnostic(self) -> dict:
        return {"midpoint": float(self.midpoint), "guard_radius": float(self.radius),
                "certified": False}

    @staticmethod
    def coerce(value: Any) -> "Scalar":
        return value if isinstance(value, Scalar) else Scalar.exact(value)

    def __add__(self, other):
        b = self.coerce(other)
        return Scalar(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Scalar(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        b = self.coerce(other)
        products = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Scalar(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = self.coerce(other)
        if b.lo <= 0 <= b.hi:
            raise UnknownEvaluation("Denominator is zero or unresolved at the stated precision")
        return self * Scalar(1/b.hi, 1/b.lo)

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def __pow__(self, power):
        if power == 0:
            return Scalar.exact(1)
        if power == 1:
            return self
        if power == 2:
            lower = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
            return Scalar(lower, max(self.lo**2, self.hi**2))
        if isinstance(power, int) and 0 < power <= 16:
            return (self**(power//2))**2 * (self if power % 2 else 1)
        raise UnknownEvaluation("Only small nonnegative integer powers are supported")

    def __abs__(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return Scalar(0, max(-self.lo, self.hi))

    def __le__(self, other):
        b = self.coerce(other)
        if self.hi <= b.lo:
            return True
        if self.lo > b.hi:
            return False
        raise UnknownEvaluation("Comparison overlaps its diagnostic uncertainty guard")

    def __lt__(self, other):
        b = self.coerce(other)
        if self.hi < b.lo:
            return True
        if self.lo >= b.hi:
            return False
        raise UnknownEvaluation("Strict comparison overlaps its diagnostic uncertainty guard")

    def __ge__(self, other):
        return self.coerce(other).__le__(self)

    def __gt__(self, other):
        return self.coerce(other).__lt__(self)

    def __eq__(self, other):
        b = self.coerce(other)
        if self.lo == self.hi == b.lo == b.hi:
            return True
        if self.hi < b.lo or b.hi < self.lo:
            return False
        raise UnknownEvaluation("Numerical equality is unresolved")

    def __bool__(self):
        raise UnknownEvaluation("Compare a Scalar explicitly; it has no implicit truth value")

    def __float__(self):
        raise UnknownEvaluation("Implicit float conversion would discard the uncertainty guard")


def positive_quotient(numerator: Scalar, denominator: Scalar) -> Scalar:
    if denominator.lo == denominator.hi == numerator.lo == numerator.hi == 0:
        return Scalar.exact(0)
    if denominator.lo <= 0:
        raise UnknownEvaluation("A positive denominator has not been resolved")
    return numerator / denominator


def chi4(j: int) -> int:
    return 0 if j % 2 == 0 else (1 if j % 4 == 1 else -1)


def chi12(j: int) -> int:
    return 1 if j % 12 in (1, 11) else (-1 if j % 12 in (5, 7) else 0)


def twice_s4(num: int, den: int) -> int:
    remainder = num % (4*den)
    if remainder in (den, 3*den):
        return 1
    return 2 if den < remainder < 3*den else 0


def twice_s12(num: int, den: int) -> int:
    q, r = divmod(num, den)
    return 2*(0,1,1,1,1,0,0,-1,-1,-1,-1,0)[q % 12] - (chi12(q) if r == 0 else 0)


class FormulaBackend:
    """On-demand complete cotangent/digamma formulas, with bounded work and cache."""
    def __init__(self, max_block_entries: int = 256, max_formula_terms: int = 200000):
        self.max_block_entries = max_block_entries
        self.max_formula_terms = max_formula_terms
        self.used_formula_terms = 0
        self.formula_evaluations = 0
        self.max_materialized_block_entries = 0
        self.dense_high_N_matrix_created = False

    def stable(self, formula: Callable, terms: int) -> Scalar:
        if self.used_formula_terms + terms > self.max_formula_terms:
            raise UnknownEvaluation("Lazy formula work budget exceeded; increase it explicitly")
        self.used_formula_terms += terms
        try:
            import mpmath
        except ImportError as error:
            raise UnknownEvaluation("mpmath is required for requested Gram/pairing entries") from error
        values = []
        for dps in (50, 80):
            ctx = mpmath.mp.clone()
            ctx.dps = dps
            result = formula(ctx)
            if not ctx.isfinite(result):
                raise UnknownEvaluation("Nonfinite full-formula value")
            values.append(Fraction(ctx.nstr(result, dps)))
        gap = abs(values[1] - values[0])
        scale = max(Fraction(1), abs(values[1]))
        if gap > Fraction("1e-35")*scale:
            raise UnknownEvaluation("50/80-digit formula evaluations did not stabilize")
        self.formula_evaluations += 1
        return Scalar.guarded(values[1], max(8*gap, Fraction("1e-40")*scale))

    @lru_cache(maxsize=16)
    def constant(self, name: str) -> Scalar:
        functions = {
            "pi_over_4": lambda mp: mp.pi/4,
            "h_norm_sq": lambda mp: mp.pi/(2*mp.sqrt(3)),
            "one_h": lambda mp: mp.log(2+mp.sqrt(3))/mp.sqrt(3),
        }
        if name not in functions:
            raise UnknownEvaluation("Unknown pairing constant")
        return self.stable(functions[name], 1)

    @lru_cache(maxsize=4096)
    def gram_entry(self, n: int, i: int, j: int) -> Scalar:
        if i == j:
            return self.constant("pi_over_4") * Fraction(i, n)
        divisor = math.gcd(i, j)
        p, q = i//divisor, j//divisor
        def formula(mp):
            def half(a, b):
                return mp.fsum(chi4(m)*twice_s4(m*a, b)*mp.cot(mp.pi*m/(4*b))/2
                               for m in range(1, 2*b, 2))
            return mp.mpf(divisor)*mp.pi*(half(p, q)+half(q, p))/(4*n)
        return self.stable(formula, p+q)

    @lru_cache(maxsize=4096)
    def h_pairing(self, a: Fraction) -> Scalar:
        # The smallest equivalent denominator divisible by 3 keeps T=4n a
        # common period for S4(a*t) and S12(t); no tail near x=0 is dropped.
        n = math.lcm(a.denominator, 3)
        i = a.numerator*(n//a.denominator)
        period = 4*n
        terms = 2*i + period//3
        if self.used_formula_terms + terms > self.max_formula_terms:
            raise UnknownEvaluation("Lazy H pairing work budget exceeded")
        first = [(chi4(m)*twice_s12(n*m, i), m, 4*i) for m in range(1, 4*i, 2)]
        second = [(chi12(t)*twice_s4(i*t, n), t, period)
                  for t in range(1, period) if chi12(t)]
        weighted = [entry for entry in first+second if entry[0]]
        if sum(w for w, _, _ in weighted) != 0:
            raise UnknownEvaluation("Periodic jump cancellation failed")
        def formula(mp):
            return -mp.fsum(w*mp.digamma(mp.mpf(num)/den) for w,num,den in weighted)/(2*period)
        return self.stable(formula, terms)

    def report(self) -> dict:
        return {"full_integral_formulas": True, "dense_high_N_matrix_created": self.dense_high_N_matrix_created,
                "formula_evaluations": self.formula_evaluations,
                "used_formula_terms": self.used_formula_terms,
                "max_formula_terms": self.max_formula_terms,
                "max_block_entries": self.max_block_entries,
                "max_materialized_block_entries": self.max_materialized_block_entries,
                "formula_decimal_precisions": [50, 80], "numeric_status": "diagnostic"}


class LazyGram:
    def __init__(self, n: int, backend: FormulaBackend):
        self.n, self._backend = n, backend

    @property
    def shape(self):
        return (self.n, self.n)

    def index(self, i: int) -> int:
        if not isinstance(i, int) or isinstance(i, bool) or not 1 <= i <= self.n:
            raise UnknownEvaluation("Gram indices are integers from 1 through N")
        return i

    def entry(self, i: int, j: int) -> Scalar:
        i, j = self.index(i), self.index(j)
        return self._backend.gram_entry(self.n, min(i, j), max(i, j))

    def block(self, rows: Iterable[int], columns: Iterable[int]):
        limit = self._backend.max_block_entries
        r = tuple(itertools.islice(iter(rows), limit+1))
        c = tuple(itertools.islice(iter(columns), limit+1))
        if len(r)*len(c) > limit or len(r) > limit or len(c) > limit:
            raise UnknownEvaluation("Requested Gram block exceeds the explicit size budget")
        self._backend.max_materialized_block_entries = max(
            self._backend.max_materialized_block_entries, len(r)*len(c))
        if self.n > 256 and len(set(r)) == len(set(c)) == self.n:
            self._backend.dense_high_N_matrix_created = True
        return tuple(tuple(self.entry(i, j) for j in c) for i in r)

    def __array__(self, *args, **kwargs):
        raise UnknownEvaluation("Use entry()/block(); implicit dense Gram materialization is disabled")


class LazyPairings:
    def __init__(self, n: int, scale: Fraction, backend: FormulaBackend):
        self.n, self._scale, self._backend = n, scale, backend

    def _index(self, i):
        return LazyGram(self.n, self._backend).index(i)

    def b(self, i: int) -> Scalar:
        """<1,G_i>, multiplied by lambda in a twin."""
        return self._scale*self._backend.constant("pi_over_4")*Fraction(self._index(i), self.n)

    def h(self, i: int) -> Scalar:
        """<H,G_i>, unchanged in a twin."""
        return self._backend.h_pairing(Fraction(self._index(i), self.n))

    @property
    def target_norm_sq(self) -> Scalar:
        return Scalar.exact(1)

    @property
    def h_norm_sq(self) -> Scalar:
        return self._backend.constant("h_norm_sq")

    @property
    def one_h(self) -> Scalar:
        return self._scale*self._backend.constant("one_h")


@dataclass(frozen=True)
class Level:
    k: int
    N: int
    delta: Scalar
    epsilon: Scalar
    eta: Scalar


class ModelData:
    """Read-only numerical view; no public real/twin label is given to a callable."""
    def __init__(self, levels: tuple[Level, ...], backend: FormulaBackend, scale=Fraction(1)):
        self.levels = levels
        self._backend, self._scale = backend, scale
        self.delta = tuple(row.delta for row in levels)
        self.epsilon = tuple(row.epsilon for row in levels)
        self.eps = self.epsilon
        self.eta = tuple(row.eta for row in levels)
        self.N = tuple(row.N for row in levels)
        self.ks = tuple(row.k for row in levels)
        self.gamma = tuple(positive_quotient((a.eta-b.eta)**2, a.delta*(a.epsilon-b.epsilon))
                           for a,b in zip(levels, levels[1:]))
        self._sealed = True

    def __setattr__(self, name, value):
        if hasattr(self, "_sealed"):
            raise UnknownEvaluation("The model view is immutable")
        object.__setattr__(self, name, value)

    def level(self, k: int) -> Level:
        if not isinstance(k, int) or not 0 <= k < len(self.levels):
            raise UnknownEvaluation("Requested level is outside the supplied finite data")
        return self.levels[k]

    def gram(self, k: int) -> LazyGram:
        return LazyGram(self.level(k).N, self._backend)

    def pairings(self, k: int) -> LazyPairings:
        return LazyPairings(self.level(k).N, self._scale, self._backend)

    def c(self, k: int) -> Scalar:
        """Residual correlation squared eta_k^2/(delta_k*epsilon_k)."""
        row = self.level(k)
        return positive_quotient(row.eta**2, row.delta*row.epsilon)

    def block_c(self, K: int, M: int) -> Scalar:
        """Finite block quotient; no zero limit or infinite tail is substituted."""
        a, b = self.level(K), self.level(M)
        if M < K:
            raise UnknownEvaluation("A finite block requires K <= M")
        if M == K:
            return Scalar.exact(0)
        if M == K+1:
            return self.gamma[K]  # Structural identity, including the zero convention.
        return positive_quotient((a.eta-b.eta)**2, a.delta*(a.epsilon-b.epsilon))

    def gamma_sum(self, K: int, M: int) -> Scalar:
        self.level(K)
        self.level(M)
        if M < K:
            raise UnknownEvaluation("A finite sum requires K <= M")
        return sum(self.gamma[K:M], Scalar.exact(0))

    def require_certified(self):
        raise UnknownEvaluation("The supplied high-k table has no certified solve-error enclosures")


def load_real(path: Path, input_guard: Fraction, backend: FormulaBackend) -> tuple[ModelData, dict]:
    raw = path.read_bytes()
    payload = json.loads(raw, parse_float=Fraction)
    rows = payload["levels"]
    if not rows or payload.get("grh_proved") is not False:
        raise UnknownEvaluation("Unexpected source scope or empty level table")
    levels = []
    for k, row in enumerate(rows):
        if row["k"] != k or row["N"] != 3*2**k:
            raise UnknownEvaluation("Expected consecutive levels N_k=3*2^k")
        level = Level(k, row["N"], *(Scalar.guarded(row[name], input_guard)
                                    for name in ("delta", "eps", "eta")))
        if not (level.delta > 0 and level.delta < 1 and level.epsilon > 0):
            raise UnknownEvaluation("Invalid or unresolved residual norm")
        if not level.eta**2 <= level.delta*level.epsilon:
            raise UnknownEvaluation("Residual Cauchy-Schwarz check failed")
        levels.append(level)
    if payload.get("max_k") != len(levels)-1 or payload.get("max_N") != levels[-1].N:
        raise UnknownEvaluation("Source size metadata does not match levels")
    for a,b in zip(levels, levels[1:]):
        if not (a.delta > b.delta and a.epsilon > b.epsilon):
            raise UnknownEvaluation("Residual monotonicity is invalid or unresolved")
    model = ModelData(tuple(levels), backend)
    steps = payload.get("steps", [])
    if len(steps) != len(model.gamma):
        raise UnknownEvaluation("Source steps are missing")
    for k, step in enumerate(steps):
        if step["k"] != k or not model.gamma[k].lo <= rational(step["gamma_k"]) <= model.gamma[k].hi:
            raise UnknownEvaluation("Reported gamma disagrees with the residual data and guard")
    metadata = {"path": str(path.resolve()), "sha256": hashlib.sha256(raw).hexdigest(),
                "level_count": len(levels), "step_count": len(model.gamma),
                "max_k": len(levels)-1, "max_N": levels[-1].N,
                "source_numeric_status": payload.get("numerical_status", "unspecified"),
                "input_absolute_error_guard": str(input_guard),
                "guard_is_certified_error_bound": False}
    return model, metadata


def twin(real: ModelData, scale: Fraction) -> ModelData:
    scale = rational(scale)
    if not 0 < scale < 1:
        raise UnknownEvaluation("Twin lambda must be strictly between zero and one")
    return ModelData(tuple(Level(r.k, r.N, 1-scale**2+scale**2*r.delta,
                                 r.epsilon, scale*r.eta) for r in real.levels),
                     real._backend, scale)


def freeze(value):
    if isinstance(value, dict):
        return MappingProxyType({k: freeze(v) for k,v in value.items()})
    if isinstance(value, list):
        return tuple(freeze(v) for v in value)
    return value


def load_callable(spec: str) -> tuple[Callable, dict]:
    location, separator, function_name = spec.rpartition(":")
    if not separator or not function_name.isidentifier():
        raise UnknownEvaluation("Callable must be module:function or existing_file.py:function")
    path = Path(location).expanduser()
    if path.is_file():
        if path.suffix != ".py":
            raise UnknownEvaluation("A callable file must be a Python source file")
        module_name = "_trusted_candidate_" + hashlib.sha256(str(path.resolve()).encode()).hexdigest()[:16]
        module_spec = importlib.util.spec_from_file_location(module_name, path)
        module = importlib.util.module_from_spec(module_spec)
        sys.modules[module_name] = module
        module_spec.loader.exec_module(module)
    else:
        if not re.fullmatch(r"[A-Za-z_]\w*(?:\.[A-Za-z_]\w*)*", location):
            raise UnknownEvaluation("Not an importable module name or an existing Python file")
        module = importlib.import_module(location)
    function = getattr(module, function_name)
    if not callable(function):
        raise UnknownEvaluation("Requested object is not callable")
    source = inspect.getsourcefile(function)
    return function, {"spec": spec, "source_file": source,
                      "source_sha256": hashlib.sha256(Path(source).read_bytes()).hexdigest() if source else None,
                      "execution_contract": "trusted Python code; not a sandbox"}


def vote(function: Callable, model: ModelData, parameters: Mapping) -> dict:
    try:
        result = function(model, parameters)
        if type(result) is bool:
            return {"truth": "TRUE" if result else "FALSE", "reason": "callable returned bool"}
        if result is None:
            return {"truth": "UNKNOWN", "reason": "callable returned None"}
        if isinstance(result, Mapping) and result.get("truth") in ("TRUE", "FALSE", "UNKNOWN"):
            result = dict(result)
            json.dumps(result, allow_nan=False)
            return result
        raise UnknownEvaluation("Callable must return bool, None, or a JSON verdict with truth")
    except Exception as error:
        return {"truth": "UNKNOWN", "reason": str(error), "error_type": type(error).__name__}


def classify(real_vote: str, twin_votes: Iterable[str]) -> tuple[str, str]:
    twins = tuple(twin_votes)
    if real_vote == "FALSE":
        return "REJECT", "The condition is false on the supplied real finite data"
    if real_vote == "TRUE" and "TRUE" in twins:
        return "REJECT", "The condition is also true on at least one Blaschke twin"
    if real_vote == "TRUE" and len(twins) == 4 and all(v == "FALSE" for v in twins):
        return "SURVIVES_FINITE_FILTER", "Only the four specified finite twin checks were passed; this is not a proof"
    return "UNKNOWN", "A required real/twin decision is unresolved"


def run_filter(real: ModelData, function: Callable, parameters: Mapping) -> dict:
    # Canonicalize once and recursively freeze.  The same parameters are used for
    # every model; there is no twin-specific fitting hook.
    canonical = json.dumps(parameters, sort_keys=True, separators=(",", ":"), allow_nan=False)
    fixed = freeze(json.loads(canonical))
    real_result = vote(function, real, fixed)
    twins = []
    for scale in LAMBDAS:
        try:
            result = vote(function, twin(real, scale), fixed)
        except Exception as error:
            result = {"truth": "UNKNOWN", "reason": str(error), "error_type": type(error).__name__}
        twins.append({"lambda": str(float(scale)), **result})
    decision, reason = classify(real_result["truth"], (r["truth"] for r in twins))
    return {"decision": decision, "reason": reason, "real": real_result, "twins": twins,
            "fixed_parameters": json.loads(canonical),
            "parameters_sha256": hashlib.sha256(canonical.encode()).hexdigest(),
            "parameters_frozen_before_twins": True}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--candidate", help="Trusted module:function or file.py:function")
    choice.add_argument("--control-tail", action="store_true", help="Run the geometric tail-lemma control, not a Qwen candidate")
    choice.add_argument("--control-normalization", action="store_true", help="Run the target-row API control, not an analytic candidate")
    parser.add_argument("--parameters", type=Path, help="JSON parameters fixed before all evaluations")
    parser.add_argument("--fit-real", help="Optional trusted callable(real, initial_parameters), called once on real data")
    parser.add_argument("--input-error-guard", default="1e-10", help="Absolute diagnostic guard on each delta/epsilon/eta token; not a certified solve error")
    parser.add_argument("--max-block-entries", type=int, default=256)
    parser.add_argument("--max-formula-terms", type=int, default=200000)
    parser.add_argument("--output", type=Path, default=HERE / "filter_result.json")
    args = parser.parse_args(argv)
    report = {"work_status": "вычислено", "numeric_status": "diagnostic", "grh_proved": False,
              "scope": "finite numerical filter only; no asymptotic or Lean proof",
              "candidate_kind": ("geometric_control" if args.control_tail else
                                 "technical_control" if args.control_normalization else "user_supplied_callable"),
              "qwen_candidate_tested": False if args.control_tail or args.control_normalization else "not_inferred_from_callable_name",
              "tested_lambdas": ["0.3", "0.5", "0.7", "0.9"],
              "implementation_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    try:
        guard = rational(args.input_error_guard)
        if guard <= 0 or args.max_block_entries <= 0 or args.max_formula_terms <= 0:
            raise UnknownEvaluation("Precision guard and resource budgets must be positive")
        backend = FormulaBackend(args.max_block_entries, args.max_formula_terms)
        real, metadata = load_real(args.input, guard, backend)
        report["input"] = metadata
        specification = ("controls:tail_lemma" if args.control_tail else
                         "controls:target_row_normalization" if args.control_normalization else args.candidate)
        function, info = load_callable(specification)
        report["callable"] = info
        parameters = json.loads(args.parameters.read_text(encoding="utf8")) if args.parameters else {}
        if not isinstance(parameters, dict):
            raise UnknownEvaluation("Parameters must be a JSON object")
        if args.fit_real:
            fitter, fit_info = load_callable(args.fit_real)
            initial = json.loads(json.dumps(parameters, allow_nan=False))
            parameters = fitter(real, freeze(initial))
            if not isinstance(parameters, dict):
                raise UnknownEvaluation("The real-only fitter must return a JSON object")
            report["real_only_parameter_preparation"] = {
                **fit_info, "call_count": 1, "status": "numerical_parameter_preparation_only",
                "proves_existence_of_uniform_constant": False}
        report.update(run_filter(real, function, parameters))
        report["lazy_data"] = backend.report()
        if hashlib.sha256(args.input.read_bytes()).hexdigest() != metadata["sha256"]:
            raise UnknownEvaluation("The input file changed during evaluation")
    except Exception as error:
        report.update(decision="UNKNOWN", reason=str(error), error_type=type(error).__name__)
    report.setdefault("real", {"truth": "UNKNOWN", "reason": report["reason"]})
    report.setdefault("twins", [{"lambda": str(float(scale)), "truth": "UNKNOWN",
                                 "reason": report["reason"]} for scale in LAMBDAS])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False)+"\n", encoding="utf8")
    print(json.dumps({"real": report["real"]["truth"],
                      "twins": [{"lambda": case["lambda"], "truth": case["truth"]} for case in report["twins"]],
                      "decision": report["decision"], "grh_proved": False,
                      "output": str(args.output)}, ensure_ascii=False))
    return 3 if report["decision"] == "UNKNOWN" else 0


if __name__ == "__main__":
    raise SystemExit(main())
