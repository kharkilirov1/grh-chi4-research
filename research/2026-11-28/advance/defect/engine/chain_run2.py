"""chain_run2: same resumable driver as chain_run.py, but with explicit c2 targets and a selectable engine.
usage: .venv\\Scripts\\python.exe -I chain_run2.py --targets 30.95 [33.9 ...] [--engine cert6.py] [--threads 16 --procs 16]
Original docstring: monotone-bracket chain for chi4 Goal A from c1 = 16.68 up to c >= 27.5.
Bracket [c1,c2]:  UP_e(c1) < s0 <= lambda0_odd(c2)  (odd LDL cert)   and   lambda1_even(c2) >= t1 = 10*s0 (even LDL cert).
UP_e(c2) for the next bracket = Rayleigh upper from the even cert at c2.  Re-running skips finished PASS files.
usage (Windows): .venv\\Scripts\\python.exe -I chain_run.py   (progress in chain_run.log, result in chain_state.json)"""
import json, math, os, subprocess, sys, time, argparse
from fractions import Fraction as F
import mpmath as mp
D = os.path.dirname(os.path.abspath(__file__)); os.chdir(D)
STATE = 'chain_state.json'; CMAX = 27.5
# Neumann-grid lambda0_odd (chi4, Galerkin, only used to PREDICT c2), calibration and step-4 B values (from v5 round 2)
GRID = ('16.5:3.546322667e-15 16.75:1.562744255e-15 17.0:7.512497296e-16 17.25:3.411868542e-16 17.5:1.637424411e-16 17.75:8.282185190e-17 '
        '18.0:4.188404972e-17 18.25:1.973240710e-17 18.5:9.024130180e-18 18.75:4.615314099e-18 19.0:2.245054690e-18 19.25:1.118682036e-18 '
        '19.5:5.390588190e-19 19.75:2.500470537e-19 20.0:1.125730093e-19 20.25:5.083552109e-20 20.5:2.452748197e-20 20.75:1.191864383e-20 '
        '21.0:5.719750429e-21 21.25:2.649669974e-21 21.5:1.188559074e-21 21.75:5.538436014e-22 22.0:2.782122626e-22 22.25:1.441389852e-22 '
        '22.5:6.867743504e-23 22.75:3.301322037e-23 23.0:1.561638588e-23 23.25:7.483324620e-24 23.5:3.614860070e-24 23.75:1.777127172e-24 '
        '24.0:8.613425987e-25 24.25:3.955216188e-25 24.5:1.826790898e-25 24.75:8.652832064e-26 25.0:4.148957818e-26 25.25:2.007673182e-26 '
        '25.5:9.836993487e-27 25.75:4.532439924e-27 26.0:2.042130617e-27 26.25:9.535598036e-28 26.5:4.661897210e-28 26.75:2.329080919e-28 '
        '27.0:1.149608894e-28 27.25:5.468531812e-29 27.5:2.361430688e-29 27.75:1.054274451e-29 28.0:5.142173726e-30 28.25:2.525137784e-30 '
        '28.5:1.226554346e-30 28.75:5.819393143e-31 29.0:2.677202925e-31 29.25:1.160754441e-31 29.5:5.460936604e-32 29.75:2.718016685e-32 '
        '30.0:1.294686231e-32 30.25:6.123880342e-33 30.5:2.963842579e-33 30.75:1.388261715e-33 31.0:6.324997803e-34 31.25:3.086034148e-34 '
        '31.5:1.443639459e-34 31.75:6.493152382e-35 32.0:3.016643355e-35 32.25:1.407395315e-35 32.5:6.653338222e-36 32.75:3.220544196e-36 '
        '33.0:1.558783719e-36')
C = [float(t.split(':')[0]) for t in GRID.split()]; LO0 = [float(mp.log(mp.mpf(t.split(':')[1]))) for t in GRID.split()]
KO = 0.90502
Bv = [(14, 2.487), (16.6, 2.815), (20, 3.288), (25, 3.869), (30, 4.438), (36, 5.097)]
def interp(xs, ys, x):
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]: t = (x - xs[i])/(xs[i + 1] - xs[i]); return ys[i] + t*(ys[i + 1] - ys[i])
    raise ValueError(x)
def predict_c2(c1, up, theta=0.95):
    lo, hi = c1, c1 + 5
    while hi - lo > 1e-4:
        m = (lo + hi)/2
        if math.log(theta*KO) + interp(C, LO0, m) > math.log(up*1.002): lo = m
        else: hi = m
    return math.floor(lo*100)/100
def M_odd(c):
    L = math.log(c); g = math.pi/(1 - math.exp(-1.5*L)); B = 0.96*interp([x for x, _ in Bv], [y for _, y in Bv], c)
    n = 10
    while float(mp.log(mp.mpf(4)/mp.pi) + mp.re(mp.digamma(mp.mpf(3)/4 + 1j*mp.pi*(n + 1)/L))) - B - g < 0.9: n += 10
    return int(math.ceil(n*1.03/50)*50)
def dec_up(x, k=5):                       # decimal string >= x
    e = math.floor(math.log10(x)); m = math.ceil(x/10**e*10**(k - 1))/10**(k - 1); return f'{m:.{k-1}f}e{e}'
def ball_up(s):
    s = s.strip('[] '); m, r = (s.split('+/-') + ['0'])[:2]; return float(mp.mpf(m) + mp.mpf(r))*(1 + 1e-12)
def frac(c): return str(F(round(c*100), 100))
def run(args, out):
    if os.path.exists(out):
        d = json.load(open(out))
        if d.get('status') == 'PASS': print(f'skip {out} (PASS)', flush=True); return d
    cmd = [sys.executable, '-I', OPT.engine] + args + ['--threads', str(OPT.threads), '--procs', str(OPT.procs), '--out', out]
    print(time.strftime('%H:%M:%S'), ' '.join(cmd), flush=True)
    with open(out.replace('.json', '.log'), 'w') as lg: subprocess.run(cmd, stdout=lg, stderr=subprocess.STDOUT)
    return json.load(open(out)) if os.path.exists(out) else {'status': 'CRASH'}
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--targets', type=float, nargs='+', required=True)
    ap.add_argument('--engine', default='cert6.py'); ap.add_argument('--dps-extra', dest='dps_extra', type=int, default=0); ap.add_argument('--threads', type=int, default=16); ap.add_argument('--procs', type=int, default=16)
    OPT = ap.parse_args(); TARGETS = sorted(OPT.targets)
    print(time.strftime('%H:%M:%S'), 'chain_run2 start', vars(OPT), flush=True)
    st = json.load(open(STATE)) if os.path.exists(STATE) else {'brackets': []}
    def save(): json.dump(st, open(STATE, 'w'), indent=1)
    if 'c1' not in st:     # seed: UP_e(16.68)
        d = run(['--c', '417/25', '--M', '300', '--K', '2400', '--Z', '2401', '--tails', 'echo2', '--upper-only', '--dps', '80', '--step', '9', '--chunk', '300'],
                'chain_even_upper_c16.68.json')
        assert d['status'] == 'PASS'; st.update(c1=16.68, up=ball_up(d['trial_energy'])); save()
    while True:
        c1, up = st['c1'], st['up']; s0 = dec_up(up*1.0001); assert float(s0) > up
        nxt = [t for t in TARGETS if t > c1 + 1e-9]
        if not nxt: break
        c2 = nxt[0]; dps_extra = 0
        for attempt in range(4):
            M = M_odd(c2); K = 4*M; dps = int(math.ceil(-math.log10(float(s0)))) + 55 + dps_extra + OPT.dps_extra
            tag = frac(c2).replace('/', '_')
            od = run(['--sector', 'odd', '--c', frac(c2), '--M', str(M), '--K', str(K), '--Z', str(4*K), '--J', '40', '--Z2', '1000000',
                      '--tails', 'echo2', '--s0', s0, '--dps', str(dps), '--step', '9', '--chunk', '300', '--lower-only'], f'chain_odd_c{tag}.json')
            if od['status'] == 'PASS': break
            lm = od.get('lower_model_lowest', ['nan'])[0]; npv = od.get('negative_pivots_at_s0')
            print(f'odd FAIL at c2={c2}: lower_model={lm} pivots={npv}', flush=True)
            if lm != 'nan' and od.get('status') != 'CRASH' and float(lm) < float(s0):
                c2 = math.floor((c2 - (math.log(float(s0)/float(lm)) + 0.02)/2.9)*100)/100
            elif od.get('status') == 'CRASH':
                c2 = math.floor((c2 - 0.3)*100)/100
            else: dps_extra += 30
        else: sys.exit('odd: no success after 4 attempts')
        t1 = dec_up(10*float(s0))
        dps_e = int(math.ceil(-math.log10(float(s0)))) + 60
        ev = run(['--sector', 'even', '--c', frac(c2), '--M', '300', '--K', '2400', '--Z', '9600', '--J', '40', '--Z2', '1000000', '--tails', 'echo2',
                  '--s0', '1e-80', '--t1', t1, '--dps', str(dps_e), '--step', '9', '--chunk', '300'], f'chain_even_c{tag}.json')
        if ev['status'] != 'PASS' or not ev.get('exactly_one_below_t1'):
            sys.exit(f'even lambda1 cert failed at c2={c2}: {ev.get("status")}')
        br = dict(c1=c1, c2=c2, c2_frac=frac(c2), UP_even_c1=repr(up), s0_odd=s0, t1_even=t1,
                  odd_file=f'chain_odd_c{tag}.json', even_file=f'chain_even_c{tag}.json',
                  odd_lower_model=od.get('lower_model_lowest', ['not computed (lower-only)'])[0], check=bool(up < float(s0) <= float(t1)),
                  engine=OPT.engine, dps_extra=OPT.dps_extra)
        st['brackets'].append(br); st.update(c1=c2, up=ball_up(ev['trial_energy'])); save()
        print(time.strftime('%H:%M:%S'), 'BRACKET PASS', json.dumps(br), flush=True)
    print('DONE', json.dumps(st, indent=1), flush=True)
