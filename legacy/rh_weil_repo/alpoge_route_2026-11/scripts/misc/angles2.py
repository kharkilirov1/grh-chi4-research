"""Large-N version: Hankel coefficients once, then top singular values by ARPACK with FFT matvec.
Truncated Hankel singular values are monotone lower bounds for those of the full operator."""
import sys, json, time
import numpy as np
from scipy.sparse.linalg import LinearOperator, svds
from scipy.linalg import svdvals
from scipy.fft import fft, ifft, next_fast_len
sys.path.insert(0, '/home/claude/scripts')
from angles import hankel_coeffs, odd_primes, chi4


def hankel_op(a, N):
    b = a[:2 * N - 1]                      # b[m] = a_{m+1}, m = j+k
    L = next_fast_len(3 * N)
    Fb = fft(b, L)
    def mv(x):
        x = np.asarray(x).reshape(-1)
        y = ifft(Fb * fft(x[::-1], L))
        return y[N - 1:2 * N - 1]
    def rmv(x):
        return np.conj(mv(np.conj(np.asarray(x).reshape(-1))))
    return LinearOperator((N, N), matvec=mv, rmatvec=rmv, dtype=np.complex128)


def top_svals(a, N, k):
    if N <= 3200:
        j = np.arange(N)
        return np.sort(svdvals(a[j[:, None] + j[None, :]]))[::-1]
    s = svds(hankel_op(a, N), k=k, return_singular_vectors=False, tol=1e-10)
    return np.sort(s)[::-1]


if __name__ == "__main__":
    c = float(sys.argv[1]); t = float(sys.argv[2])
    Ns = [int(x) for x in sys.argv[3].split(',')]
    k = int(sys.argv[4]) if len(sys.argv) > 4 else 400
    variant = sys.argv[5] if len(sys.argv) > 5 else 'chi4'
    xi1 = float(sys.argv[6]) if len(sys.argv) > 6 else 100.0
    P = odd_primes(c) if c >= 3 else []
    if variant == 'chi4':
        sg = [chi4(p) for p in P]
    elif variant == 'plus':
        sg = [1] * len(P)
    elif variant.startswith('rand'):
        rng = np.random.default_rng(int(variant[4:] or 0)); sg = list(rng.choice([-1, 1], size=len(P)))
    t0 = time.time()
    a, info = hankel_coeffs(t, P, sg, 2 * max(Ns), xi1=xi1)
    taus = [0.5, 0.3, 1e-1, 1e-2, 1e-3, 1e-4]
    res = []
    for N in Ns:
        s = top_svals(a, N, min(k, N - 2))
        cnt = {f"{tau:g}": (int(np.sum(s > tau)) if (np.sum(s > tau) < len(s) or N <= 3200) else f">={len(s)}") for tau in taus}
        res.append(dict(N=N, counts=cnt, top=[round(float(x), 6) for x in s[:6]], smin_found=float(s[-1])))
    print(json.dumps(dict(c=c, t=t, variant=variant, nprimes=len(P), info=info, res=res, secs=round(time.time() - t0, 1))))
