"""Driver: optimizer design row -> AEDT script -> headless Maxwell 3D build + solve -> results.json
Usage: python build_maxwell.py [design_index=0] [--fast]
"""
import sys, os, json, math, subprocess, time, csv
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = os.path.join(HERE, "..", "05_optimizer")
sys.path.insert(0, OPT)
import physics as ph
from spec import SPEC, COPPER
ANSYS = r"C:\Program Files\AnsysEM\v241\Win64\ansysedt.exe"


def params(row, fast, geom=False, shunt=None, tsh=None, mu=None):
    seq = ph.topology_sequence(row["topo"], int(row["L"]))
    h = COPPER[row["cu"]]
    f = row["f_kHz"] * 1e3
    delta = float(ph.skin_depth(f, SPEC.T_cu)) * 1e3
    Is_rms = math.pi / (2 * math.sqrt(2)) * SPEC.P_out / SPEC.Vo_nom
    Ilp = Is_rms * math.sqrt(2)                                           # peak of the load component
    Lm = row["Lm"] * 1e-6
    Im_fund = (4 * SPEC.V_op / math.pi) / (2 * math.pi * f * Lm)         # peak of the fundamental magnetising current
    name = f"d{int(row.name) + 1}_{row['topo']}_L{int(row['L'])}_{row['cu']}_{int(row['f_kHz'])}k_N{int(row['N'])}"
    use_sh = bool(row["shunt"]) if shunt is None else bool(shunt)
    tsh_mm = SPEC.t_sh * 1e3 if tsh is None else tsh
    mu_v = SPEC.mu_sh if mu is None else mu
    name = name + (f"_shunt_t{tsh_mm:g}_mu{mu_v:g}" if (use_sh and (tsh is not None or mu is not None)) else "_shunt" if use_sh else "_nosh")
    outdir = os.path.join(HERE, "runs", name + ("_geom" if geom else "_fast" if fast else ""))
    os.makedirs(outdir, exist_ok=True)
    return dict(name=name, outdir=outdir, lg_mm=float(row["lg"]), w_mm=float(row["w_mm"]), g_mm=max(SPEC.min_turn_gap[h], 0.3e-3) * 1e3,
                pull_mm=float(row["pull_mm"]), end_clear_mm=SPEC.end_clear * 1e3, h_mm=h * 1e3, t=int(row["t"]), stag_mm=float(row["stag_mm"]),
                seq=seq, d_ps_mm=float(row["d_ps_mm"]), d_pp_mm=SPEC.d_pp * 1e3, bias=int(row["bias"]), I_load_pk=float(Ilp), I_mag_pk=float(Im_fund),
                delta_mm=float(delta), mesh_len_mm=6.0 if fast else 3.0, core_len_mm=9.0 if fast else 5.0, max_passes=3 if fast else 6,
                percent_error=8.0 if fast else 2.0, f_kHz=float(row["f_kHz"]), solve=not geom, fr4=True, shunt=use_sh, mu_sh=mu_v, t_sh_mm=tsh_mm)


def main():
    idx = int(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else 0
    fast = "--fast" in sys.argv
    geom = "--geom" in sys.argv
    tsh = next((float(a.split("=")[1]) for a in sys.argv if a.startswith("--tsh=")), None)
    mu = next((float(a.split("=")[1]) for a in sys.argv if a.startswith("--mu=")), None)
    shunt = False if "--noshunt" in sys.argv else (True if "--shunt" in sys.argv else None)
    top = pd.read_csv(os.path.join(OPT, "out", "top5.csv"))
    row = top.iloc[idx]; row.name = idx
    P = params(row, fast, geom, shunt, tsh, mu)
    tpl = open(os.path.join(HERE, "maxwell_template.py")).read()
    script = os.path.join(P["outdir"], "run.py")
    open(script, "w").write("PARAMS = " + repr(P) + "\n" + tpl)
    json.dump({k: v for k, v in P.items()}, open(os.path.join(P["outdir"], "params.json"), "w"), indent=1)
    print("design:", P["name"], "| fast" if fast else "", "| script:", script, flush=True)
    t0 = time.time()
    # laptop-friendly: below-normal priority and efficiency cores only (logical CPUs 8-15 on the i5-1240P) -> much lower temperature
    cmd = f'start "" /WAIT /BELOWNORMAL /AFFINITY FF00 "{ANSYS}" -ng -batchoptions "" -RunScriptAndExit "{script}"'
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=6 * 3600)
    print("ansysedt exit", r.returncode, "in %.0fs" % (time.time() - t0))
    print(open(os.path.join(P["outdir"], "build.log")).read() if os.path.exists(os.path.join(P["outdir"], "build.log")) else "no build.log")


if __name__ == "__main__":
    main()
