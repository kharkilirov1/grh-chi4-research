import json, sys

with open("/home/antigravity/tail_lemma/tail_mu.json") as f:
    data = json.load(f)

print("=== N_mid = 300 ===")
for r in data.get("results", []):
    print(f"c={r['c']:>5} {r['sector']:>4} N_top={r['N_top']:5d} Z2={r['Z2']:5d} B_w={r['B_w']:.5f} "
          f"mu2={r['mu2']:.4f} mu={r['mu']:.4f} s={r['rump_shift_s']:.2e} piv={r['min_chol_pivot']:.4f} t={r['runtime_sec']:.2f}s")

print("\n=== N_mid = 200 ===")
for r in data.get("nm200_checks", []):
    print(f"c={r['c']:>5} {r['sector']:>4} N_top={r['N_top']:5d} Z2={r['Z2']:5d} B_w={r['B_w']:.5f} "
          f"mu2={r['mu2']:.4f} mu={r['mu']:.4f} s={r['rump_shift_s']:.2e} piv={r['min_chol_pivot']:.4f} t={r['runtime_sec']:.2f}s")
