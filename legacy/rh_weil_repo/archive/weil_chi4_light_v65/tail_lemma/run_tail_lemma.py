import json
import math
import os
import subprocess
import sys
import time
import mpmath as mp

mp.mp.dps = 45
mp.iv.dps = 45

NODES = [
    "25.21", "27.7", "28.0", "30.3", "32.6", "35.0", "37.3", "39.6",
    "42.0", "44.7", "47.4", "50.1", "52.8", "55.5", "58.2", "61.0",
]

PRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]


def iv_to_double_outward(iv):
    lo = float(iv.a)
    if mp.mpf(lo) > iv.a:
        lo = math.nextafter(lo, -math.inf)
    hi = float(iv.b)
    if mp.mpf(hi) < iv.b:
        hi = math.nextafter(hi, math.inf)
    assert mp.mpf(lo) <= iv.a and iv.b <= mp.mpf(hi)
    return lo, hi


def build_input(c_str, N_mid, is_odd, target_mu2, z2_ratio):
    c_iv = mp.iv.mpf(c_str)
    c_val = float(c_str)
    a_iv = mp.iv.log(c_iv) / 2
    two_a = 2 * a_iv

    pp = []
    for p in PRIMES:
        if p > c_val:
            break
        lp = mp.iv.log(mp.iv.mpf(p))
        pk, r = p, 1
        chi = 1 if (p % 4 == 1) else -1
        while pk <= c_val:
            yk = r * lp
            wk = lp * (chi ** r) / mp.iv.sqrt(mp.iv.mpf(pk))
            absW = abs(wk)
            rk = yk / two_a
            rk_hi = round(float(rk.mid) * (2 ** 32)) / (2 ** 32)
            rk_lo = rk - mp.iv.mpf(rk_hi)
            pp.append((yk, wk, absW, rk_hi, rk_lo))
            pk *= p
            r += 1

    c_lo, c_hi = iv_to_double_outward(c_iv)
    a_lo, a_hi = iv_to_double_outward(a_iv)

    lines = [
        f"{c_str} {c_lo.hex()} {c_hi.hex()} {a_lo.hex()} {a_hi.hex()} "
        f"{N_mid} {1 if is_odd else 0} {target_mu2:.4f} {z2_ratio:.4f} {len(pp)}"
    ]
    for yk, wk, absW, rk_hi, rk_lo in pp:
        ylo, yhi = iv_to_double_outward(yk)
        wlo, whi = iv_to_double_outward(wk)
        _, awhi = iv_to_double_outward(absW)
        rlo, rhi = iv_to_double_outward(rk_lo)
        lines.append(
            f"{ylo.hex()} {yhi.hex()} {wlo.hex()} {whi.hex()} {awhi.hex()} "
            f"{rk_hi.hex()} {rlo.hex()} {rhi.hex()}"
        )
    return "\n".join(lines) + "\n"


def run_one(c_str, sector, N_mid, target_mu2=1.50, z2_ratio=2.0):
    is_odd = (sector == "odd")
    inp = build_input(c_str, N_mid, is_odd, target_mu2, z2_ratio)
    out = subprocess.check_output(
        ["/home/antigravity/tail_lemma/tail_cert"],
        input=inp,
        text=True,
    )
    for line in out.strip().splitlines():
        if line.startswith("RESULT "):
            kv = {}
            for tok in line.split()[1:]:
                k, v = tok.split("=")
                kv[k] = v
            return {
                "c": kv["c"],
                "sector": kv["sector"],
                "N_mid": int(kv["N_mid"]),
                "N_top": int(kv["N_top"]),
                "Z2": int(kv["Z2"]),
                "B_w": float(kv["B_w"]),
                "mu2": float(kv["mu2"]),
                "mu": float(kv["mu"]),
                "rump_shift_s": float(kv["shift_s"]),
                "min_chol_pivot": float(kv["min_piv"]),
                "runtime_sec": float(kv["runtime"]),
                "eps_arch": float(kv["eps_arch"]),
            }
    raise RuntimeError(f"No RESULT line in output: {out}")


def choose_params(c_str, sector):
    c_val = float(c_str)
    if sector == "even":
        return 1.50, 2.0
    if c_val <= 50.5:
        return 1.50, 2.0
    elif c_val <= 56.0:
        return 1.45, 1.35
    else:
        return 1.40, 1.35


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "pilot"
    out_path = "/home/antigravity/tail_lemma/tail_mu.json"

    data = {"results": [], "nm200_checks": []}
    if os.path.exists(out_path):
        with open(out_path, "r") as f:
            data = json.load(f)

    existing = {(r["c"], r["sector"], r["N_mid"]): r for r in data.get("results", [])}
    existing_200 = {(r["c"], r["sector"], r["N_mid"]): r for r in data.get("nm200_checks", [])}

    if mode == "pilot":
        pts = ["28.0", "61.0"]
    elif mode == "full":
        pts = NODES
    else:
        pts = [mode]

    for c_str in pts:
        for sector in ("odd", "even"):
            key = (c_str, sector, 300)
            if key in existing:
                print(f"[CACHED] c={c_str} {sector} N_mid=300: mu={existing[key]['mu']:.4f}", flush=True)
                continue
            t_mu2, z2_r = choose_params(c_str, sector)
            res = run_one(c_str, sector, 300, target_mu2=t_mu2, z2_ratio=z2_r)
            existing[key] = res
            data["results"] = [existing[k] for k in sorted(existing.keys(), key=lambda x: (float(x[0]), x[1], x[2]))]
            with open(out_path, "w") as f:
                json.dump(data, f, indent=2)
            print(
                f"[CERT] c={c_str:>5} {sector:>4} N_mid=300 N_top={res['N_top']:5d} Z2={res['Z2']:5d} "
                f"B_w={res['B_w']:.5f} mu2={res['mu2']:.4f} mu={res['mu']:.4f} "
                f"s={res['rump_shift_s']:.2e} piv={res['min_chol_pivot']:.4f} t={res['runtime_sec']:.2f}s",
                flush=True,
            )

    # Also test N_mid=200 on pilot (28.0, 61.0) or requested nodes
    if mode in ("pilot", "nm200"):
        pts_200 = ["28.0", "61.0"] if mode == "pilot" else NODES
        for c_str in pts_200:
            for sector in ("odd", "even"):
                key = (c_str, sector, 200)
                if key in existing_200:
                    continue
                t_mu2, z2_r = choose_params(c_str, sector)
                res = run_one(c_str, sector, 200, target_mu2=t_mu2, z2_ratio=z2_r)
                existing_200[key] = res
                data["nm200_checks"] = [existing_200[k] for k in sorted(existing_200.keys(), key=lambda x: (float(x[0]), x[1], x[2]))]
                with open(out_path, "w") as f:
                    json.dump(data, f, indent=2)
                print(
                    f"[N200] c={c_str:>5} {sector:>4} N_mid=200 N_top={res['N_top']:5d} Z2={res['Z2']:5d} "
                    f"B_w={res['B_w']:.5f} mu2={res['mu2']:.4f} mu={res['mu']:.4f} "
                    f"s={res['rump_shift_s']:.2e} piv={res['min_chol_pivot']:.4f} t={res['runtime_sec']:.2f}s",
                    flush=True,
                )


if __name__ == "__main__":
    main()
