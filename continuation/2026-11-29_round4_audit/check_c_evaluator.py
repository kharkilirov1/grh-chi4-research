"""Stratified spot audit of committed floating C evaluator against Arb.

This is a finite numerical check, not a global error certificate for the C code.
"""
from pathlib import Path
import ctypes
import hashlib
import json
import math
import time
from flint import arb
from certify_round4_k3 import PI, cot_part, interval

HERE = Path(__file__).resolve().parent


def exact_cross(n, j, d):
    g = math.gcd(j*d, n)
    p, q, L = j*d//g, n//g, n*d//g
    return PI*(cot_part(p, q)+cot_part(q, p))/(4*L)


def main():
    start = time.monotonic()
    dll = ctypes.CDLL(str(HERE/'cross_gram_adapter.so'))
    fn = dll.audit_cross
    fn.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int]
    fn.restype = ctypes.c_double
    cases = [(48, j, d) for j in range(1, 9) for d in (25, 128, 129)]
    cases += [(1536, j, d) for j, d in [
        (1,12287),(5,12287),(1535,12288),(1536,12288),(1535,768),
        (769,96),(97,769),(23,384),(3,25),(512,25),(1024,19),
        (1,129),(13,129),(1535,127),(1535,128),(1535,129),(3,257),(17,257)]]
    checks = []
    max_error = 0.0
    for n, j, d in cases:
        actual = fn(n, j, d)
        oracle = exact_cross(n, j, d)
        error = abs(arb(actual)-oracle)
        max_error = max(max_error, float(error.upper()))
        checks.append({'N':n,'j':j,'d':d,'c_float':actual,'oracle':interval(oracle),
                       'absolute_error':interval(error)})
    result = {'kind':'finite spot comparison; not a full error certificate',
              'count':len(checks),'max_absolute_error_upper_approx':max_error,
              'c_source_sha256':hashlib.sha256((HERE/'input/cross_gram_round4.c').read_bytes()).hexdigest(),
              'checks':checks, 'elapsed_seconds':time.monotonic()-start}
    (HERE/'c_evaluator_spot_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='checks'},indent=2),flush=True)


if __name__ == '__main__':
    main()
