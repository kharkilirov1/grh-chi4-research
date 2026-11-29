"""cert6 (= cert5 + parallel components, flint threads, blocked inertia via Schur complements, --lower-only).
cert5: Schur-complement certificate for Q_c with singular 'echo' tail vectors in the prefix.

Space (one parity sector, Neumann cos / sin basis e_n in x-coordinates, as stage4):
  V = span{e_n : n in head} (+) span{T_1..T_r},   T_s supported on M < n <= K  (echo tails),
  R = V^perp = (span{e_n : n > M}) (-) span{T}.
Lower bound:  Q >= D - B (even)  /  Q >= D - g - B (odd),  D = diag(h_n), so C_R >= P_R Delta P_R and
  (C_R - s)^{-1} <= P_R (Delta - s)^{-1} P_R  (Schur-complement inequality), Delta_n = h_n - B (- g).
  For x in V, w = P_R Q x = y - T Pi x,  y = (Qx)_{n>M},  Pi = G_T^{-1} A_{T.}.
  Ktilde(x) = <w, Delta^{-1} w>, rows M<n<=Z explicit, rows n>Z by the analytic bound of stage4 (prefix K).
  If A_V - s G_V - kappa(s) Ktilde >= 0 (interval LDL) then lambda_0 >= s; <=1 negative pivot at t => <=1 level below t.
Upper bound: Rayleigh quotient of a trial vector in V (exact Galerkin subspace).
Components (digamma by Euler-Maclaurin with remainder, exponential tails with remainder, prime sums) in mpmath.iv;
linear algebra in python-flint arb (ball arithmetic).  Both outward-rounded.
usage: python3 cert5.py --kind chi4 --sector even --c 14 --M 300 --K 3000 --Z 6000 --tails echo1 --s0 1.69e-15 --t1 4e-9
"""
import sys, os, json, time, math, argparse
from fractions import Fraction as F
import numpy as np
import mpmath as mp
from flint import arb, arb_mat, acb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'stage4'))
import certify_continuum as cc
iv = mp.iv

def iv2arb(x):
    def ex(v):
        s, man, e, bc = v
        r = arb(man)*arb(2)**e if man else arb(0)
        return -r if s else r
    pair = x if isinstance(x, tuple) else x._mpi_
    lo, hi = ex(pair[0]), ex(pair[1])
    return lo.union(hi)

def coefficients(kind, cF):
    """list of (n, W_n) with W_n = Lambda chi(n)/sqrt(n) (chi4) or c_DH(n)/sqrt(n), n < c, as iv."""
    out = []
    N = int(cF) + 1
    if kind == 'chi4':
        for p in range(3, N + 1):
            if all(p % d for d in range(2, int(p**.5) + 1)):
                n, k = p, 1
                while F(n) < cF:
                    out.append((n, (1 if p % 4 == 1 else -1)**k*iv.ln(p)/iv.sqrt(n))); n *= p; k += 1
        return out, 4
    kap = (iv.sqrt(10 - 2*iv.sqrt(5)) - 2)/(iv.sqrt(5) - 1)
    A5 = [iv.mpf(0), iv.mpf(1), kap, -kap, iv.mpf(-1)]
    a = [iv.mpf(0)] + [A5[n % 5] for n in range(1, N + 1)]
    cn = [iv.mpf(0)]*(N + 1)
    for n in range(2, N + 1):
        s = a[n]*iv.ln(n)
        for d in range(2, n):
            if n % d == 0: s -= a[d]*cn[n//d]
        cn[n] = s
    for n in range(2, N + 1):
        if F(n) < cF and not (cn[n].a == 0 and cn[n].b == 0):
            out.append((n, cn[n]/iv.sqrt(n)))
    return out, 5

def components(kind, cF, Z, theta_L='2.9', step=0, terms=48, shift=160, tail_terms=70, procs=1):
    """Copy of stage4 certify_continuum.components with rational c and DH coefficients."""
    alpha = iv.mpf(3)/4
    c_iv = iv.mpf(cF.numerator)/cF.denominator
    L = iv.ln(c_iv); omega = 2*iv.pi/L
    pw, q = coefficients(kind, cF)
    pr = [(n, iv.ln(n), W) for n, W in pw]
    if step:
        import prime_step_bound as psb
        cand, _ = psb.step_weight_ratios(cF, [(n, abs(W)) for n, _, W in pr], step)
    else:
        theta = cc.rat(F(theta_L))/L; cand = []
        for k in sorted({F(1), cF} | {F(n) for n, _, _ in pr}):
            t = iv.ln(iv.mpf(k.numerator)/k.denominator) - L/2; tot = iv.mpf(0)
            for n, y, W in pr:
                if k*n <= cF: tot += abs(W)*(iv.exp(theta*(t + y)) + iv.exp(-theta*(t + y)))/2
                if k >= n: tot += abs(W)*(iv.exp(theta*(t - y)) + iv.exp(-theta*(t - y)))/2
            cand.append(tot/((iv.exp(theta*t) + iv.exp(-theta*t))/2))
    Bex = max(cc.upper_rational(x, 30) for x in cand); B = cc.rat(Bex)
    assert all(x <= B for x in cand)
    # per-n components: same code as cert5, split over processes (identical intervals; returned as exact _mpi_ endpoints)
    nt = max(1, procs)*4; cuts = [round(i*(Z + 1)/nt) for i in range(nt + 1)]
    tasks = [(kind, str(cF), iv.dps, cuts[i], cuts[i + 1], terms, shift, tail_terms) for i in range(nt) if cuts[i] < cuts[i + 1]]
    if procs > 1:
        import multiprocessing as mpc
        with mpc.get_context('spawn').Pool(procs) as pool: parts = pool.map(_rows, tasks)
    else:
        parts = [_rows(t) for t in tasks]
    h = [p[0] for part in parts for p in part]; aa = [p[1] for part in parts for p in part]; dg = [p[2] for part in parts for p in part]
    assert len(h) == Z + 1
    return dict(L=L, pr=pr, h=h, aa=aa, dg=dg, B=B, Bex=Bex, q=q)

def _rows(task):
    kind, cs, dps, n0, n1, terms, shift, tail_terms = task
    iv.dps = dps
    cF = F(cs); alpha = iv.mpf(3)/4
    L = iv.ln(iv.mpf(cF.numerator)/cF.denominator); omega = 2*iv.pi/L
    pw, q = coefficients(kind, cF); pr = [(n, iv.ln(n), W) for n, W in pw]
    Bs = cc.bernoulli_numbers(2*terms)
    es = [iv.exp(-2*(alpha + k)*L) for k in range(tail_terms)]
    dl = 2*(alpha + tail_terms); el = iv.exp(-dl*L)
    rem1 = el/dl/(1 - iv.exp(-2*L)); rem2 = el*(L/dl + 1/dl**2)/(1 - iv.exp(-2*L))
    out = []
    for n in range(n0, n1):
        b = omega*n
        d0, tg = cc.digest(iv.mpc(alpha, b/2), terms, shift, Bs)
        t1 = t2 = iv.mpc(0)
        for k, e in enumerate(es):
            d = iv.mpc(2*(alpha + k), -b); t1 += e/d; t2 += e*(L/d + 1/d**2)
        t1 += iv.mpc(iv.mpf([-1, 1])*rem1, iv.mpf([-1, 1])*rem1)
        t2 += iv.mpc(iv.mpf([-1, 1])*rem2, iv.mpf([-1, 1])*rem2)
        hn = iv.ln(iv.mpf(q)/iv.pi) + d0.real
        an = d0.imag/2 - t1.imag + sum(W*iv.sin(b*y) for _, y, W in pr)
        dn = hn + 2*t1.real + (tg.real/2 - 2*t2.real)/L + sum(-2*W*(1 - y/L)*iv.cos(b*y) for _, y, W in pr)
        if n: dn += an/(iv.pi*n)
        out.append((hn._mpi_, an._mpi_, dn._mpi_))
    return out

def echo_freqs(pr, L, order):
    a = float(mp.mpf(L.mid))/2; ys = [float(mp.mpf(y.mid)) for _, y, _ in pr]
    ws = [0.0] + [(math.pi*y/a) % (2*math.pi) for y in ys]
    if order >= 2:
        for i in range(len(ys)):
            for j in range(i, len(ys)):
                for s_ in (ys[i] + ys[j], abs(ys[i] - ys[j])):
                    if 1e-9 < s_ < 2*a: ws.append((math.pi*s_/a) % (2*math.pi))
    out = []
    for w in ws:                                   # de-duplicate frequencies
        w = min(w, 2*math.pi - w) if w > 1e-12 else 0.0
        if all(abs(w - u) > 1e-6 for u in out): out.append(w)
    return out

def run(a):
    t0 = time.time(); ctx.prec = int(a.dps*3.33) + 20; iv.dps = a.dps; ctx.threads = a.threads
    cF = F(a.c); kind, odd = a.kind, a.sector == 'odd'
    M, K, Z, J = a.M, a.K, a.Z, a.J
    comp = components(kind, cF, Z + 1, a.theta, a.step, procs=a.procs)
    L = comp['L']; pi = arb.pi()
    h = [iv2arb(x) for x in comp['h']]; A = [iv2arb(x) for x in comp['aa']]; d = [iv2arb(x) for x in comp['dg']]
    B = iv2arb(comp['B']); Lb = iv2arb(L)
    g = pi/(1 - (-(3*Lb/2)).exp()) if odd else arb(0)
    Delta = [None]*(Z + 2)
    for n in range(M + 1, Z + 2): Delta[n] = h[n] - B - g
    beta, betaZ = Delta[M + 1], Delta[Z + 1]
    assert a.upper_only or (beta > 0 and betaZ > 0), ('beta', beta)
    print(f'[{time.time()-t0:.0f}s] components ready; B={comp["Bex"]} beta={beta.mid().str(6, radius=False)}', flush=True)
    C0 = pi/4 + sum((iv2arb(abs(W)) for _, _, W in comp['pr']), arb(0))
    head = list(range(1, M + 1)) if odd else list(range(0, M + 1)); nh = len(head)
    def Q(m, n):        # exact matrix entry (arb)
        if odd:
            if m == n: return d[n] - 2*A[n]/(pi*n)
            return 2/pi*(m*A[n] - n*A[m])/(n*n - m*m)
        if m == n: return d[n]
        if m > n: m, n = n, m
        s = arb(2).sqrt() if m == 0 else arb(2)
        return s/pi*(n*A[n] - m*A[m])/(n*n - m*m)
    # tails (float -> exact binary), pre-orthonormalised in float
    if a.tails == 'none':
        Tp = np.zeros((0, 0)); r = 0
    else:
        ws = echo_freqs(comp['pr'], L, 2 if a.tails == 'echo2' else 1)
        nn = np.arange(M + 1, K + 1, dtype=float); cols = []
        for w in ws:
            for p in (1.5, 2.5):
                cols.append(nn**(-p)*np.cos(nn*w))
                if w != 0.0: cols.append(nn**(-p)*np.sin(nn*w))
        T = np.array(cols).T
        Tn = T/np.linalg.norm(T, axis=0)
        ev, U = np.linalg.eigh(Tn.T @ Tn); keep = ev > ev.max()*1e-12
        Tp = Tn @ (U[:, keep]/np.sqrt(ev[keep])); r = Tp.shape[1]
    dimV = nh + r
    Ta = arb_mat(K - M, r) if r else None
    if r:
        for i in range(K - M):
            for s in range(r): Ta[i, s] = arb(float(Tp[i, s]))
        nA = arb_mat(K - M, r)    # even: n' A_n' T ; odd: A_n' T  and n' T
        nT = arb_mat(K - M, r)
        for i in range(K - M):
            n_ = M + 1 + i
            for s in range(r):
                if odd:
                    nA[i, s] = A[n_]*Ta[i, s]; nT[i, s] = n_*Ta[i, s]
                else:
                    nA[i, s] = n_*A[n_]*Ta[i, s]
        GT = Ta.transpose()*Ta
    print(f'[{time.time()-t0:.0f}s] head {nh}, tails r={r}', flush=True)
    Ahh = arb_mat(nh, nh)
    for i, m in enumerate(head):
        for j in range(i, nh):
            Ahh[i, j] = Ahh[j, i] = Q(m, head[j])
    AhT = arb_mat(nh, r) if r else None; ATT = arb_mat(r, r) if r else None
    K0 = arb_mat(dimV, dimV); Fm = arb_mat(r, dimV) if r else None; TDT = arb_mat(r, r) if r else None
    CH = a.chunk
    Zrows = K if a.upper_only else Z
    for s0r in range(M + 1, Zrows + 1, CH):
        rows = list(range(s0r, min(Zrows + 1, s0r + CH))); nr = len(rows)
        Y = arb_mat(nr, dimV)
        for i, n in enumerate(rows):
            for j, m in enumerate(head): Y[i, j] = Q(n, m)
        if r:
            Cm = arb_mat(nr, K - M)
            for i, n in enumerate(rows):
                n2 = n*n
                for k_ in range(K - M):
                    n_ = M + 1 + k_
                    if n_ != n: Cm[i, k_] = arb(1)/(n2 - n_*n_)
            if odd:
                X1 = Cm*nT; X2 = Cm*nA          # sum n' T/(n^2-n'^2), sum A_n' T/(n^2-n'^2)
                for i, n in enumerate(rows):
                    for s in range(r):
                        v = 2/pi*(A[n]*X1[i, s] - n*X2[i, s])
                        if n <= K: v += (d[n] - 2*A[n]/(pi*n))*Ta[n - M - 1, s]
                        Y[i, nh + s] = v
            else:
                X1 = Cm*Ta; X2 = Cm*nA
                for i, n in enumerate(rows):
                    for s in range(r):
                        v = 2/pi*(n*A[n]*X1[i, s] - X2[i, s])
                        if n <= K: v += d[n]*Ta[n - M - 1, s]
                        Y[i, nh + s] = v
        Yd = arb_mat(nr, dimV)
        for i, n in enumerate(rows):
            inv = 1/Delta[n]
            for j in range(dimV): Yd[i, j] = Y[i, j]*inv
        K0 += Y.transpose()*Yd
        if r:
            ins = [i for i, n in enumerate(rows) if n <= K]
            if ins:
                Tr = arb_mat(len(ins), r); Trd = arb_mat(len(ins), r); Yh = arb_mat(len(ins), nh); Yt = arb_mat(len(ins), r); Ydi = arb_mat(len(ins), dimV)
                for ii, i in enumerate(ins):
                    n = rows[i]; inv = 1/Delta[n]
                    for s in range(r):
                        Tr[ii, s] = Ta[n - M - 1, s]; Trd[ii, s] = Ta[n - M - 1, s]*inv; Yt[ii, s] = Y[i, nh + s]
                    for j in range(nh): Yh[ii, j] = Y[i, j]
                    for j in range(dimV): Ydi[ii, j] = Yd[i, j]
                AhT += Yh.transpose()*Tr
                ATT += Tr.transpose()*Yt
                Fm += Tr.transpose()*Ydi
                TDT += Trd.transpose()*Tr
        print(f'[{time.time()-t0:.0f}s] rows {rows[0]}..{rows[-1]}', flush=True)
    if a.upper_only:
        a.Z2 = 0
    # far rows: (a) n in (Z, Z2]: exact quadratic form via scalar sums (Gamma matrix), (b) n > Zf: analytic bound
    Kgam = None; Zf = Z; betaF = betaZ
    if a.Z2 > Z:
        Zf = a.Z2
        r1f = K/Z; Jg = max(a.Jg, int(math.ceil(35/(-2*math.log10(r1f)))))   # r^{2Jg} <= 1e-35
        Jg = min(Jg, J)
        alpha_b = arb(3)/4; qb = comp['q']; omega_b = 2*pi/Lb
        prb = [(iv2arb(y), iv2arb(W)) for _, y, W in comp['pr']]
        nk = 30; ek = [(-(2*(alpha_b + k))*Lb).exp() for k in range(nk)]; dk = [2*(alpha_b + k) for k in range(nk)]
        dl = 2*(alpha_b + nk); rem = (-(dl*Lb)).exp()/dl/(1 - (-(2*Lb)).exp())
        nm = 4*Jg + 4
        S0 = [arb(0)]*nm; S1 = [arb(0)]*nm; S2 = [arb(0)]*nm
        from flint import acb
        for n in range(Z + 1, Zf + 2):
            b = omega_b*n; dg = acb(alpha_b, b/2).digamma()
            hn = (arb(qb)/pi).log() + dg.real
            An = dg.imag/2 - sum((e*b/(d*d + b*b) for e, d in zip(ek, dk)), arb(0)) + arb(0, 1)*rem
            An += sum((W*(b*y).sin() for y, W in prb), arb(0))
            Dn = hn - B - g
            if n == Zf + 1: betaF = Dn; continue
            if n == Z + 1: assert Dn > 0
            w0 = 1/(n*n*Dn); tau = arb(K)/n; tp = w0; A2 = An*An
            mmax = min(nm, int(math.ceil((a.dps + 10)/(-math.log10(K/n)))) + 1)
            for m in range(mmax):
                S0[m] += tp; S1[m] += tp*An; S2[m] += tp*A2
                tp *= tau
            if mmax < nm:   # remaining powers: tau^m w0 <= tiny; enclose rigorously
                tiny = tp/(1 - tau)
                for m in range(mmax, nm):
                    S0[m] += arb(0, 1)*tiny; S1[m] += arb(0, 1)*tiny*C0; S2[m] += arb(0, 1)*tiny*C0*C0
        cpi = (4 if odd else 2)/pi**2
        Guu = arb_mat(Jg, Jg); Gua = arb_mat(Jg, Jg); Gvv = arb_mat(Jg, Jg)
        for j in range(Jg):
            for k in range(Jg):
                if odd:   # P_j <-> Vm (x^{2j+1}), Q_j <-> Um (A x^{2j})
                    Gvv[j, k] = cpi*S2[2*(j + k) + 2]; Gua[j, k] = cpi*S1[2*(j + k) + 1]; Guu[j, k] = cpi*S0[2*(j + k)]
                else:
                    Guu[j, k] = cpi*S2[2*(j + k)]; Gua[j, k] = cpi*S1[2*(j + k) + 1]; Gvv[j, k] = cpi*S0[2*(j + k) + 2]
        Kgam_spec = (Guu, Gua, Gvv, Jg)
        print(f'[{time.time()-t0:.0f}s] Gamma sums over ({Z},{Zf}] ready', flush=True)
    rr = arb(K)/Zf; pref = (8 if odd else 4)/(pi**2*(1 - rr*rr)*betaF)
    Um = arb_mat(dimV, J); Vm = arb_mat(dimV, J); cu = []; cv = []
    for j in range(J):
        full_u = {}; full_v = {}
        for n_ in (head + list(range(M + 1, K + 1))):
            x = arb(n_)/K
            if odd:
                full_u[n_] = A[n_]*x**(2*j)           # q_j
                full_v[n_] = x**(2*j + 1)             # p_j
            else:
                tt = arb(1) if n_ == 0 else arb(2).sqrt()
                full_u[n_] = tt*x**(2*j); full_v[n_] = full_u[n_]*x*A[n_]
        for i, m in enumerate(head): Um[i, j] = full_u[m]; Vm[i, j] = full_v[m]
        if r:
            if j == 0:
                UT = arb_mat(K - M, J); VT = arb_mat(K - M, J)
            for k_ in range(K - M):
                UT[k_, j] = full_u[M + 1 + k_]; VT[k_, j] = full_v[M + 1 + k_]
        if odd:
            cu.append(pref*rr**(2*j)/(Zf*(2*j + 1))); cv.append(pref*C0*C0*rr**(2*j + 2)/(Zf*(2*j + 3)))
        else:
            cu.append(pref*C0*C0*rr**(2*j)/(Zf*(2*j + 1))); cv.append(pref*rr**(2*j + 2)/(Zf*(2*j + 3)))
    if r:
        UTt = Ta.transpose()*UT; VTt = Ta.transpose()*VT
        for s in range(r):
            for j in range(J): Um[nh + s, j] = UTt[s, j]; Vm[nh + s, j] = VTt[s, j]
    Umc = arb_mat(dimV, J); Vmc = arb_mat(dimV, J)
    for i in range(dimV):
        for j in range(J): Umc[i, j] = Um[i, j]*cu[j]; Vmc[i, j] = Vm[i, j]*cv[j]
    Kfar = Umc*Um.transpose() + Vmc*Vm.transpose()
    nrm = (K if odd else 2*K + 1)
    eta = pref*nrm*C0*C0/Zf*rr**(2*J)/(1 - rr*rr)*(arb(1)/(2*J + 1) + rr*rr/(2*J + 3))
    if a.Z2 > Z:
        Guu, Gua, Gvv, Jg = Kgam_spec
        Ug = arb_mat(dimV, Jg); Vg = arb_mat(dimV, Jg)
        for i in range(dimV):
            for j in range(Jg): Ug[i, j] = Um[i, j]; Vg[i, j] = Vm[i, j]
        if odd:
            Kg = Vg*Gvv*Vg.transpose() - Vg*Gua*Ug.transpose() - Ug*Gua.transpose()*Vg.transpose() + Ug*Guu*Ug.transpose()
        else:
            Kg = Ug*Guu*Ug.transpose() - Ug*Gua*Vg.transpose() - Vg*Gua.transpose()*Ug.transpose() + Vg*Gvv*Vg.transpose()
        # truncation j >= Jg:  |sum_{j>=Jg} tau^{2j}(...)| <= rho*||xi||,  (x+y)^2 <= (1+e)x^2 + (1+1/e)y^2
        r1 = arb(K)/Z; epsg = arb(F(1, 10**6).numerator)/10**6
        rho = r1**(2*Jg)/(1 - r1*r1)*C0*(1 + r1)*arb(nrm).sqrt()
        tailsum = arb(1)/Z    # sum_{n>Z} 1/n^2 <= 1/Z
        Kfar = Kfar + (1 + epsg)*Kg
        eta = eta + (1 + 1/epsg)*cpi*rho*rho*tailsum/betaZ
    GV = arb_mat(dimV, dimV)
    for i in range(nh): GV[i, i] = arb(1)
    for i in range(r):
        for j in range(r): GV[nh + i, nh + j] = GT[i, j]
    Kt = K0 + Kfar + eta*GV
    AV = arb_mat(dimV, dimV)
    for i in range(nh):
        for j in range(nh): AV[i, j] = Ahh[i, j]
    if r:
        for i in range(nh):
            for s in range(r): AV[i, nh + s] = AV[nh + s, i] = AhT[i, s]
        for s in range(r):
            for s2 in range(r): AV[nh + s, nh + s2] = ATT[s, s2]
        AT = arb_mat(r, dimV)
        for s in range(r):
            for i in range(nh): AT[s, i] = AhT[i, s]
            for s2 in range(r): AT[s, nh + s2] = ATT[s, s2]
        Pi = GT.solve(AT)
        Kt = Kt - Pi.transpose()*Fm - Fm.transpose()*Pi + Pi.transpose()*(TDT*Pi)
    print(f'[{time.time()-t0:.0f}s] Schur blocks ready (dimV={dimV})', flush=True)
    res = dict(kind=kind, sector=a.sector, c=a.c, M=M, K=K, Z=Z, J=J, tails=a.tails, r=r, dps=a.dps, step=a.step, theta_L=a.theta,
               B_upper=str(comp['Bex']), beta=beta.str(8), betaZ=betaZ.str(8), eta=eta.str(5), engine='cert6', leaf=a.leaf, threads=a.threads)
    E = None
    if not a.lower_only:
        E = trial_and_model(AV, GV, Kt, nh, r, dimV, res)
        print(f'[{time.time()-t0:.0f}s] trial vector / lower model done', flush=True)
    def ldl(Mat):
        n = Mat.nrows(); Dd = []; Lm = [[None]*n for _ in range(n)]; neg = 0
        for k in range(n):
            dk = Mat[k, k] - sum((Lm[k][j]*Lm[k][j]*Dd[j] for j in range(k)), arb(0))
            if dk > 0: pass
            elif dk < 0: neg += 1
            else: raise ArithmeticError(f'undecided pivot {k}: {dk.str(5)}')
            Dd.append(dk)
            for i in range(k + 1, n):
                Lm[i][k] = (Mat[i, k] - sum((Lm[i][j]*Lm[k][j]*Dd[j] for j in range(k)), arb(0)))/dk
        return neg
    def inertia(Mat):
        # block elimination: In(M) = In(A11) + In(A22 - A12^T A11^{-1} A12)  (Haynsworth), A11 certified nonsingular by its LDL
        neg = 0; b = a.leaf
        while Mat.nrows() > b:
            E_ = Mat.tolist()
            A11 = arb_mat([row[:b] for row in E_[:b]]); A12 = arb_mat([row[b:] for row in E_[:b]]); A22 = arb_mat([row[b:] for row in E_[b:]])
            del E_
            neg += ldl(A11)
            try: X = A11.solve(A12)
            except ZeroDivisionError: raise ArithmeticError(f'undecided block solve at size {Mat.nrows()}')
            Mat = A22 - A12.transpose()*X
        return neg + ldl(Mat)
    def count(sv):
        s = arb(F(sv).numerator)/F(sv).denominator
        assert s < beta
        kap = beta/(beta - s) if s > 0 else arb(1)
        return inertia(AV - s*GV - kap*Kt)
    if a.upper_only: a.s0 = a.t1 = None
    for label, sv in (('s0', a.s0), ('t1', a.t1)):
        if sv is None: continue
        try:
            res['negative_pivots_at_' + label] = count(sv); res[label] = sv
        except ArithmeticError as e:
            res['negative_pivots_at_' + label] = 'undecided: ' + str(e); res[label] = sv
        print(f'[{time.time()-t0:.0f}s] inertia at {label}={sv}: {res["negative_pivots_at_" + label]}', flush=True)
    if a.lower_only and a.s0 is not None and isinstance(res.get('negative_pivots_at_s0'), int) and res['negative_pivots_at_s0'] > 0:
        for fac in ('19/20', '9/10', '4/5', '13/20', '1/2', '3/10', '1/10'):     # largest certified lower bound below s0 (for retries)
            sv = str(F(a.s0)*F(fac))
            try:
                if count(sv) == 0: res['lower_model_lowest'] = [mp.nstr(mp.mpf(F(sv).numerator)/F(sv).denominator, 6)]; res['certified_lower_fallback'] = sv; break
            except ArithmeticError: pass
    if a.t1 is not None and isinstance(res.get('negative_pivots_at_t1'), int):
        t = arb(F(a.t1).numerator)/F(a.t1).denominator
        res['exactly_one_below_t1'] = bool(res['negative_pivots_at_t1'] <= 1 and E is not None and E < t)
    res['status'] = 'PASS' if (res.get('negative_pivots_at_s0') == 0 if a.s0 is not None else True) and (res.get('exactly_one_below_t1', True)) else 'FAIL'
    res['seconds'] = round(time.time() - t0, 1)
    out = a.out or os.path.join(HERE, f"cert6_{kind}_{a.sector}_c{a.c.replace('/', '_')}_M{M}_K{K}_Z{Z}_{a.tails}.json")
    json.dump(res, open(out, 'w'), indent=2); print(json.dumps(res, indent=2), flush=True)

def trial_and_model(AV, GV, Kt, nh, r, dimV, res):
    # trial vector: lowest generalised eigenvector (midpoints), then rigorous Rayleigh quotient
    Am = AV.mid(); Gm = GV.mid()
    S = np.eye(dimV)
    if r:
        Gf = np.array([[float(Gm[nh + i, nh + j]) for j in range(r)] for i in range(r)])
        e_, U_ = np.linalg.eigh(Gf); S[nh:, nh:] = U_ @ np.diag(e_**-0.5) @ U_.T
    Sa = arb_mat([[arb(float(S[i, j])) for j in range(dimV)] for i in range(dimV)])
    Ap = (Sa.transpose()*Am*Sa).mid()
    evs = sorted([z.real.mid() for z in acb_mat(Ap).eig(algorithm='approx')], key=lambda z: float(z))
    sh = evs[0] - arb(abs(float(evs[1] - evs[0]))*1e-3)
    Sh = (Ap - arb_mat([[sh if i == j else 0 for j in range(dimV)] for i in range(dimV)])).mid()
    Inv = Sh.inv().mid(); y = arb_mat([[1] for _ in range(dimV)])
    for it in range(8):
        y = (Inv*y).mid(); nr_ = (y.transpose()*y)[0, 0].sqrt(); y = (y*(1/nr_)).mid()
    x = (Sa*y).mid()
    xr = arb_mat([[arb(float(x[i, 0].mid()))] for i in range(dimV)])     # exact binary trial coefficients
    num = (xr.transpose()*(AV*xr))[0, 0]; den = (xr.transpose()*(GV*xr))[0, 0]
    E = num/den
    Sp = (Sa.transpose()*(AV - Kt).mid()*Sa).mid()
    sev = sorted([z.real.mid() for z in acb_mat(Sp).eig(algorithm='approx')], key=lambda z: float(z))
    res.update(lower_model_lowest=[sev[0].str(12, radius=False), sev[1].str(8, radius=False)],
               galerkin_lowest=[evs[0].str(12, radius=False), evs[1].str(8, radius=False)],
               trial_energy=E.str(15), trial_energy_upper=(E.mid() + E.rad()).str(15, radius=False))
    return E

if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--kind', default='chi4'); p.add_argument('--sector', default='even'); p.add_argument('--c', default='14')
    p.add_argument('--M', type=int, default=300); p.add_argument('--K', type=int, default=3000); p.add_argument('--Z', type=int, default=6000)
    p.add_argument('--J', type=int, default=80); p.add_argument('--tails', default='echo1'); p.add_argument('--s0', default=None); p.add_argument('--t1', default=None)
    p.add_argument('--dps', type=int, default=120); p.add_argument('--step', type=int, default=9); p.add_argument('--theta', default='2.9')
    p.add_argument('--chunk', type=int, default=200); p.add_argument('--Z2', type=int, default=0); p.add_argument('--upper-only', dest='upper_only', action='store_true'); p.add_argument('--Jg', type=int, default=14); p.add_argument('--out', default=None)
    p.add_argument('--threads', type=int, default=1); p.add_argument('--procs', type=int, default=1); p.add_argument('--leaf', type=int, default=256)
    p.add_argument('--lower-only', dest='lower_only', action='store_true')
    run(p.parse_args())
