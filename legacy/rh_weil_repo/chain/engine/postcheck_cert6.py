"""Full-scale cross-check: re-run the first cert7 odd bracket certificate with the reference engine cert6 (same M,K,Z,s0;
dps by the standard rule) and compare status / negative pivots.  Result line 'POSTCHECK MATCH|MISMATCH' in postcheck.out."""
import json, os, subprocess, sys, time
D = os.path.dirname(os.path.abspath(__file__)); os.chdir(D); py = sys.executable
st = json.load(open('chain_state.json'))
brs = [b for b in st['brackets'] if b.get('engine') == 'cert7.py']
if not brs: sys.exit('no cert7 brackets in chain_state.json')
b = brs[0]; od = json.load(open(b['odd_file'])); dps = int(od['dps']) - int(b.get('dps_extra', 0))
out = 'postcheck_cert6_' + b['odd_file']
args = ['--sector', 'odd', '--c', od['c'], '--M', str(od['M']), '--K', str(od['K']), '--Z', str(od['Z']), '--J', str(od['J']), '--Z2', '1000000',
        '--tails', od['tails'], '--s0', od['s0'], '--dps', str(dps), '--step', str(od['step']), '--chunk', '300', '--lower-only',
        '--threads', '16', '--procs', '16', '--out', out]
print(time.strftime('%H:%M:%S'), 'cert6 reference for', b['odd_file'], ' '.join(args), flush=True)
with open(out.replace('.json', '.log'), 'w') as lg: subprocess.run([py, '-I', 'cert6.py'] + args, stdout=lg, stderr=subprocess.STDOUT)
ref = json.load(open(out))
same = ref.get('status') == od.get('status') and ref.get('negative_pivots_at_s0') == od.get('negative_pivots_at_s0')
print(time.strftime('%H:%M:%S'), 'POSTCHECK', 'MATCH' if same else 'MISMATCH',
      {k: (ref.get(k), od.get(k)) for k in ('status', 'negative_pivots_at_s0', 'seconds')}, flush=True)
