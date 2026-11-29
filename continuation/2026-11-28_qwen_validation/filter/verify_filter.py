#!/usr/bin/env python3
"""Meaningful finite checks of the twin filter and its complete lazy formulas."""
from fractions import Fraction as F
import hashlib
import io
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import unittest

import mpmath as mp

import blaschke_twin_filter as bt
from controls import tail_lemma, target_row_normalization

HERE = Path(__file__).resolve().parent


def center(value):
    return mp.mpf(value.midpoint.numerator)/value.midpoint.denominator


def periodic_integral(n, i, j=None):
    """Independent interval-of-constancy integration, not the cotangent formula.

    With t=1/x, integrate each full periodic step interval over all its repeats
    using the digamma difference.  No small-x truncation is used.
    """
    period = 4*n
    points = {F(0), F(period)}
    points.update(F(m*n, i) for m in range(1, 4*i, 2))
    if j is None:
        points.update(F(t) for t in range(1, period) if bt.chi12(t))
    else:
        points.update(F(m*n, j) for m in range(1, 4*j, 2))
    points = sorted(points)
    total = mp.mpf(0)
    s12 = (0,1,1,1,1,0,0,-1,-1,-1,-1,0)
    for a,b in zip(points, points[1:]):
        midpoint = (a+b)/2
        first = 1 if int(i*midpoint/n) % 4 in (1,2) else 0
        second = (s12[int(midpoint) % 12] if j is None else
                  1 if int(j*midpoint/n) % 4 in (1,2) else 0)
        if first*second:
            assert a > 0
            aa = mp.mpf(a.numerator)/a.denominator/period
            bb = mp.mpf(b.numerator)/b.denominator/period
            total += first*second*(mp.digamma(bb)-mp.digamma(aa))/period
    return total


class FilterChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.backend = bt.FormulaBackend()
        cls.real, cls.metadata = bt.load_real(bt.DEFAULT_INPUT, F("1e-10"), cls.backend)
        cls.raw = json.loads(bt.DEFAULT_INPUT.read_text(), parse_float=F)
        mp.mp.dps = 70

    def same_bounds(self, a, b):
        self.assertEqual((a.lo,a.hi), (b.lo,b.hi))

    def test_exact_transformation_laws_on_decimal_input(self):
        rows = self.raw["levels"]
        for scale in bt.LAMBDAS:
            transformed = bt.twin(self.real, scale)
            for k, row in enumerate(rows):
                actual = transformed.level(k)
                d = 1-scale**2+scale**2*row["delta"]
                self.assertEqual(actual.delta.midpoint, d)
                self.same_bounds(actual.epsilon, self.real.epsilon[k])
                self.assertEqual(actual.eta.midpoint, scale*row["eta"])
                factor = scale**2*row["delta"]/d
                c = row["eta"]**2/(row["delta"]*row["eps"])
                tc = (scale*row["eta"])**2/(d*row["eps"])
                self.assertEqual(tc, factor*c)
                for M in range(k+1, len(rows)):
                    next_row = rows[M]
                    c = (row["eta"]-next_row["eta"])**2/(row["delta"]*(row["eps"]-next_row["eps"]))
                    tc = (scale*(row["eta"]-next_row["eta"]))**2/(d*(row["eps"]-next_row["eps"]))
                    self.assertEqual(tc, factor*c)
                    estimate = transformed.block_c(k, M)
                    self.assertLessEqual(estimate.lo, tc)
                    self.assertLessEqual(tc, estimate.hi)

    def test_full_gram_against_independent_period_integrals(self):
        worst = mp.mpf(0)
        for n in (3,6,12):
            gram = bt.LazyGram(n, self.backend)
            for i,j in ((1,1),(1,n),(2,n-1),(n//2,n),(n,n)):
                expected = periodic_integral(n,i,j)
                error = abs(center(gram.entry(i,j))-expected)
                worst = max(worst,error)
                self.assertLess(error, mp.mpf("1e-55"))
        self.__class__.gram_crosscheck_max_error = mp.nstr(worst, 12)

    def test_h_pairings_against_independent_period_integrals(self):
        worst = mp.mpf(0)
        for n in (3,6,12):
            for i in sorted({1,2,n//2,n-1,n}):
                expected = periodic_integral(n,i)
                error = abs(center(self.backend.h_pairing(F(i,n)))-expected)
                worst = max(worst,error)
                self.assertLess(error, mp.mpf("1e-55"))
        self.__class__.h_crosscheck_max_error = mp.nstr(worst, 12)

    def test_pairing_covariance_and_unchanged_gram(self):
        points = ((0,1,3),(2,5,7),(13,12288,24576))
        for scale in bt.LAMBDAS:
            transformed = bt.twin(self.real, scale)
            for k,i,j in points:
                self.same_bounds(transformed.gram(k).entry(i,j), self.real.gram(k).entry(i,j))
                a,b = self.real.pairings(k), transformed.pairings(k)
                self.same_bounds(b.b(i), scale*a.b(i))
                self.same_bounds(b.h(i), a.h(i))
                self.same_bounds(b.one_h, scale*a.one_h)
                self.same_bounds(b.h_norm_sq, a.h_norm_sq)
                self.same_bounds(b.target_norm_sq, bt.Scalar.exact(1))

    def test_small_projection_solves_reproduce_residuals_and_twins(self):
        worst = mp.mpf(0)
        for k in (0,1):
            n = self.real.level(k).N
            gram = self.real.gram(k)
            pairs = self.real.pairings(k)
            A = mp.matrix([[center(gram.entry(i,j)) for j in range(1,n+1)] for i in range(1,n+1)])
            b = mp.matrix([center(pairs.b(i)) for i in range(1,n+1)])
            h = mp.matrix([center(pairs.h(i)) for i in range(1,n+1)])
            for scale in (F(1),)+bt.LAMBDAS:
                lam = mp.mpf(scale.numerator)/scale.denominator
                target = lam*b
                target_solution, seed_solution = mp.lu_solve(A,target), mp.lu_solve(A,h)
                actual = (1-(target.T*target_solution)[0],
                          center(pairs.h_norm_sq)-(h.T*seed_solution)[0],
                          lam*center(pairs.one_h)-(target.T*seed_solution)[0])
                row = self.real.level(k) if scale == 1 else bt.twin(self.real,scale).level(k)
                for value, exported in zip(actual,(row.delta,row.epsilon,row.eta)):
                    difference = abs(value-center(exported))
                    worst = max(worst,difference)
                    self.assertLess(difference, mp.mpf("1e-12"))
        self.__class__.projection_vs_input_max_error = mp.nstr(worst,12)

    def test_controls_exercise_rejection_and_survival(self):
        tail = bt.run_filter(self.real, tail_lemma, {})
        self.assertEqual(tail["decision"], "REJECT")
        for case in [tail["real"]]+tail["twins"]:
            self.assertEqual(case["truth"], "TRUE")
            self.assertEqual(case["details"]["one_step_structural_identity_count"],13)
            self.assertEqual(case["details"]["multi_step_numeric_check_count"],78)
        normalization = bt.run_filter(self.real,target_row_normalization,{})
        self.assertEqual(normalization["decision"], "SURVIVES_FINITE_FILTER")
        self.assertEqual(normalization["real"]["truth"],"TRUE")
        self.assertTrue(all(row["truth"] == "FALSE" for row in normalization["twins"]))

    def test_unknown_precision_failures_and_missing_certification(self):
        x = bt.Scalar.guarded("1", "1e-10")
        self.assertEqual(bt.vote(lambda d,p: x > 1, self.real,{})["truth"],"UNKNOWN")
        self.assertEqual(bt.vote(lambda d,p: d.require_certified(),self.real,{})["truth"],"UNKNOWN")
        self.assertEqual(bt.vote(lambda d,p: 1/bt.Scalar(-1,1),self.real,{})["truth"],"UNKNOWN")
        self.assertEqual(bt.vote(lambda d,p: float(d.delta[0]) > 0,self.real,{})["truth"],"UNKNOWN")
        self.assertEqual(bt.vote(lambda d,p: (_ for _ in ()).throw(RuntimeError("test error")),self.real,{})["truth"],"UNKNOWN")
        self.same_bounds(bt.positive_quotient(bt.Scalar.exact(0),bt.Scalar.exact(0)),bt.Scalar.exact(0))

    def test_lazy_budgets_and_immutable_parameters(self):
        backend = bt.FormulaBackend(max_block_entries=16,max_formula_terms=2)
        with self.assertRaises(bt.UnknownEvaluation):
            bt.LazyGram(24576,backend).block(range(1,24577),range(1,24577))
        self.assertEqual(backend.max_materialized_block_entries,0)
        with self.assertRaises(bt.UnknownEvaluation):
            bt.LazyGram(100,backend).entry(1,99)
        def mutation(data,parameters):
            parameters["threshold"] = 0
            return True
        self.assertEqual(bt.run_filter(self.real,mutation,{"threshold":1})["decision"],"UNKNOWN")
        with self.assertRaises(bt.UnknownEvaluation):
            self.real.delta = ()

    def test_complete_three_valued_decision_table(self):
        for real, *twins in itertools.product(("TRUE","FALSE","UNKNOWN"),repeat=5):
            if real == "FALSE" or (real == "TRUE" and "TRUE" in twins):
                expected = "REJECT"
            elif real == "TRUE" and all(value == "FALSE" for value in twins):
                expected = "SURVIVES_FINITE_FILTER"
            else:
                expected = "UNKNOWN"
            self.assertEqual(bt.classify(real,twins)[0],expected)

    def test_callable_loader_and_cli_error_reporting(self):
        function, info = bt.load_callable(str(HERE/"controls.py")+":tail_lemma")
        self.assertTrue(callable(function))
        self.assertEqual(info["source_sha256"],hashlib.sha256((HERE/"controls.py").read_bytes()).hexdigest())
        module_function, _ = bt.load_callable("controls:tail_lemma")
        self.assertTrue(callable(module_function))
        with tempfile.TemporaryDirectory(dir=HERE,prefix="test_cli_") as directory:
            output = Path(directory)/"unknown.json"
            process = subprocess.run([sys.executable,str(HERE/"blaschke_twin_filter.py"),
                                      "--control-tail","--input-error-guard","0.1","--output",str(output)],
                                     capture_output=True,text=True,timeout=30)
            self.assertEqual(process.returncode,3)
            result = json.loads(output.read_text())
            self.assertEqual(result["decision"],"UNKNOWN")
            self.assertFalse(result["grh_proved"])
            summary = json.loads(process.stdout)
            self.assertEqual(summary["real"],"UNKNOWN")
            self.assertEqual(len(summary["twins"]),4)
            self.assertTrue(all(row["truth"] == "UNKNOWN" for row in summary["twins"]))
        self.assertEqual(hashlib.sha256(bt.DEFAULT_INPUT.read_bytes()).hexdigest(),self.metadata["sha256"])

    def test_cli_plugin_imports_the_same_scalar_class(self):
        with tempfile.TemporaryDirectory(dir=HERE,prefix="test_plugin_") as directory:
            plugin = Path(directory)/"plugin.py"
            plugin.write_text("from blaschke_twin_filter import Scalar, UnknownEvaluation\n"
                              "def predicate(data, parameters):\n"
                              "    return data.delta[0] > Scalar.exact(0)\n",encoding="utf8")
            output = Path(directory)/"result.json"
            process = subprocess.run([sys.executable,str(HERE/"blaschke_twin_filter.py"),
                                      "--candidate",str(plugin)+":predicate","--output",str(output)],
                                     capture_output=True,text=True,timeout=30)
            self.assertEqual(process.returncode,0,process.stderr)
            result = json.loads(output.read_text())
            self.assertEqual(result["decision"],"REJECT")
            self.assertEqual(result["real"]["truth"],"TRUE")
            self.assertTrue(all(row["truth"] == "TRUE" for row in result["twins"]))
            summary = json.loads(process.stdout)
            self.assertEqual(summary["real"],"TRUE")
            self.assertEqual([row["lambda"] for row in summary["twins"]],["0.3","0.5","0.7","0.9"])
            self.assertTrue(all(row["truth"] == "TRUE" for row in summary["twins"]))


def main():
    started = time.monotonic()
    stream = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(FilterChecks)
    result = unittest.TextTestRunner(stream=stream,verbosity=2).run(suite)
    log = stream.getvalue()
    (HERE/"checks.log").write_text(log,encoding="utf8")
    receipt = {"status":"PASSED" if result.wasSuccessful() else "FAILED",
               "work_status":"вычислено","numeric_status":"diagnostic","grh_proved":False,
               "tests_run":result.testsRun,"failures":len(result.failures),"errors":len(result.errors),
               "elapsed_seconds":time.monotonic()-started,
               "input_sha256":hashlib.sha256(bt.DEFAULT_INPUT.read_bytes()).hexdigest(),
               "source_sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                  for p in (HERE/"blaschke_twin_filter.py",HERE/"controls.py",Path(__file__))},
               "independent_formula_checks":{name:getattr(FilterChecks,name,None) for name in
                  ("gram_crosscheck_max_error","h_crosscheck_max_error","projection_vs_input_max_error")},
               "limitations":["No certified high-k solve error bound", "No analytic Qwen candidate received",
                              "Finite controls do not prove C, an asymptotic assertion, or GRH"]}
    (HERE/"verification_receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
    print(log,end="")
    print(json.dumps(receipt,indent=2,ensure_ascii=False))
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
