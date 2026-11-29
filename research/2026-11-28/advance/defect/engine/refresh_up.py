"""Tighten UP_e(c1) for the next bracket.
cert7/cert6 <= 2026-11-25 rounded the trial vector to double precision, so the rigorous Rayleigh upper bound
had a floor ~1e-34 (at c=30.95: UP=8.53e-35 while the Galerkin value is 5.06e-38). This re-runs the even
certificate at the current chain point c1 with the fixed engine (full-precision trial coefficients) and, if it
PASSES and gives a smaller rigorous upper bound, replaces chain_state['up'] and records the provenance."""
import json, os, subprocess, sys, time
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); STATE = os.path.join(HERE, 'chain_state.json')
def ball_up(s):
    s = s.strip('[] '); m, r = (s.split('+/-') + ['0'])[:2]; return float(mp.mpf(m) + mp.mpf(r))*(1 + 1e-12)
st = json.load(open(STATE)); c1 = st['c1']; br = st['brackets'][-1]; assert abs(br['c2'] - c1) < 1e-9
src = json.load(open(os.path.join(HERE, br['even_file'])))
out = br['even_file'].replace('.json', '_uprefresh.json')
cmd = [sys.executable, '-I', 'cert7.py', '--sector', 'even', '--c', src['c'], '--M', str(src['M']), '--K', str(src['K']),
       '--Z', str(src['Z']), '--J', str(src['J']), '--Z2', '1000000', '--tails', src['tails'], '--s0', src['s0'], '--t1', src['t1'],
       '--dps', str(src['dps']), '--step', str(src['step']), '--chunk', '300', '--threads', '16', '--procs', '16', '--out', out]
print(time.strftime('%H:%M:%S'), ' '.join(cmd), flush=True)
with open(out.replace('.json', '.log'), 'w') as lg: subprocess.run(cmd, cwd=HERE, stdout=lg, stderr=subprocess.STDOUT)
d = json.load(open(os.path.join(HERE, out)))
new = ball_up(d['trial_energy']); old = st['up']
print(time.strftime('%H:%M:%S'), 'refresh', d['status'], 'old up', old, 'new up', new, 'galerkin', d.get('galerkin_lowest'), flush=True)
if d['status'] != 'PASS' or not d.get('exactly_one_below_t1'): sys.exit('refresh even cert did not PASS; state unchanged')
if new < old:
    st.setdefault('up_refreshes', []).append(dict(c1=c1, old_up=repr(old), new_up=repr(new), file=out, engine='cert7.py (full-precision trial)'))
    st['up'] = new; json.dump(st, open(STATE, 'w'), indent=1); print('chain_state.up updated', flush=True)
else: print('no improvement; state unchanged', flush=True)
