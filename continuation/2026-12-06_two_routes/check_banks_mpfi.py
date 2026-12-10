"""Independent interval certificate with MPFI/MPFR. Python 3 on Linux with libmpfi.
All elementary operations round outwards. No complex gamma evaluation is used.
"""
import ctypes as ct
import ctypes.util
from decimal import Decimal
from itertools import product
from math import comb

mpfi = ct.CDLL(ctypes.util.find_library("mpfi") or "libmpfi.so.0")
precision = 160


class MPFR(ct.Structure):
    _fields_ = [("prec", ct.c_long), ("sign", ct.c_int),
                ("exp", ct.c_long), ("limbs", ct.POINTER(ct.c_ulong))]


class MPFI(ct.Structure):
    _fields_ = [("left", MPFR), ("right", MPFR)]


ptr = ct.POINTER(MPFI)


def bind(name, types, result=ct.c_int):
    op = getattr(mpfi, "mpfi_" + name)
    op.argtypes, op.restype = types, result
    return op


init = bind("init2", [ptr, ct.c_long], None)
clear = bind("clear", [ptr], None)
set_string = bind("set_str", [ptr, ct.c_char_p, ct.c_int])
binary = {n: bind(n, [ptr, ptr, ptr]) for n in ("add", "sub", "mul", "div")}
unary = {n: bind(n, [ptr, ptr]) for n in ("log", "cos", "sin", "sqrt", "sqr", "exp", "abs")}
const_pi = bind("const_pi", [ptr])
positive = ct.CFUNCTYPE(ct.c_int, ptr).in_dll(mpfi, "mpfi_is_strictly_pos")


class Ball:
    def __init__(self, value=None):
        self.data = MPFI()
        self.p = ct.pointer(self.data)
        init(self.p, precision)
        if value is not None:
            if set_string(self.p, str(value).encode(), 10) == -1:
                raise ValueError(value)

    def __del__(self):
        clear(self.p)


def binary_val(name, x, y):
    z = Ball()
    binary[name](z.p, x.p, y.p)
    return z


def unary_val(name, x):
    z = Ball()
    unary[name](z.p, x.p)
    return z


def larger(x, y):
    return bool(positive(binary_val("sub", x, y).p))


def add(x,y): return binary_val("add", x, y)
def sub(x,y): return binary_val("sub", x, y)
def mul(x,y): return binary_val("mul", x, y)
def div(x,y): return binary_val("div", x, y)


def main():
    lows = [Decimal(s) for s in ("6.02094890469759665","10.24377030416655455",
                                 "12.98809801231242250","16.34260710458722219")]
    width = Decimal("1e-17")
    roots = [Ball(f"[{v},{v+width}]") for v in lows]
    pi = Ball()
    const_pi(pi.p)
    k_terms = 420
    denom = Ball(2**k_terms)
    max_t = mul(Ball(3), sum_balls(roots))
    tail_bound = div(unary_val("exp", div(mul(pi, max_t), Ball(2))), denom)
    assert larger(Ball("1e-30"), tail_bound)
    uncertainty = Ball("[-1e-30,1e-30]")
    logs, coeffs = [], []
    tail = 2**k_terms
    for j in range(k_terms):
        tail -= comb(k_terms, j)
        n = Ball(2*j+1)
        logs.append(unary_val("log", n))
        coeffs.append(div(Ball((-1)**j * tail), mul(denom, unary_val("sqrt", n))))

    def beta(t):
        # The sine component here is the imaginary part of the conjugate beta.
        real, imag = Ball(0), Ball(0)
        angle, c, s = Ball(), Ball(), Ball()
        for logn, coeff in zip(logs, coeffs):
            binary["mul"](angle.p, t.p, logn.p)
            unary["cos"](c.p, angle.p)
            unary["sin"](s.p, angle.p)
            binary["mul"](c.p, c.p, coeff.p)
            binary["mul"](s.p, s.p, coeff.p)
            binary["add"](real.p, real.p, c.p)
            binary["add"](imag.p, imag.p, s.p)
        return add(real, uncertainty), add(imag, uncertainty)

    for low in lows:
        x, y = beta(Ball(low))
        u, v = beta(Ball(low+width))
        # The change of the completion phase on this interval is <100 * 1e-17.
        # From psi(z)=-gamma+sum_{k>=0}(z-1)/((k+1)(k+z)) and
        # Re z=3/4, |Im z|<9, the absolute derivative of that phase is <100.
        # A negative real scalar product forces opposite signs of the Hardy values.
        assert larger(Ball(0), add(mul(x, u), mul(y, v)))

    checked = 0
    threshold = Ball("0.00257803071514")
    for ks in product(range(-3,4), repeat=4):
        if not any(ks) or next(k for k in ks if k)<0 or sum(map(abs,ks))==1:
            continue
        t = unary_val("abs", sum_balls([mul(Ball(k),v) for k,v in zip(ks,roots)]))
        assert positive(t.p)
        x,y = beta(t)
        assert larger(unary_val("abs", x), threshold) or larger(unary_val("abs", y), threshold)
        checked += 1
    assert checked == 1196
    reciprocals = [div(Ball(1), unary_val("sqrt", add(Ball("0.25"), unary_val("sqr",t)))) for t in roots]
    amplitude = mul(mul(Ball(2),unary_val("cos",div(pi,Ball(5)))),
                    mul(unary_val("sqrt",div(Ball(2),pi)),sum_balls(reciprocals)))
    assert larger(amplitude, Ball("0.51784633471977975"))
    print("MPFI PASS: 4 opposite-sign pairs, 1196 nonresonances, amplitude > 0.51784633471977975")


def sum_balls(items):
    answer = Ball(0)
    for item in items:
        binary["add"](answer.p, answer.p, item.p)
    return answer


if __name__ == "__main__":
    main()
