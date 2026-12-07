"""Print a compact table of run_housing.py summaries: python summarize_housing.py tag1 tag2 ..."""
import json, sys
keys = ["Tmax_C", "core_Tmax_C", "copper_Tmax_C", "fr4_Tmax_C", "lid_Tavg_C", "lid_Tmax_C", "base_Tmax_C",
        "R_core_KpW", "R_cu_KpW", "dp_total_Pa", "R_film_KpW", "h_eff_Wm2K", "T_wet_avg_C", "dT_coolant_K",
        "Q_in_W", "Q_enthalpy_W", "Q_flux_inlet_outlet_W", "Q_wet_W", "balance_err_W", "Re_plain_channel", "U_max_free_mps"]
S = [json.load(open(t + "_summary.json")) for t in sys.argv[1:]]
print("%-22s" % "", *["%14s" % s["tag"] for s in S])
for k in keys:
    print("%-22s" % k, *["%14.4g" % s[k] if isinstance(s.get(k), (int, float)) else "%14s" % s.get(k) for s in S])
for s in S:
    print(s["tag"], "paths:", {k: round(v, 3) for k, v in s["paths_W"].items() if abs(v) > 1e-3})
    print(s["tag"], "layers (Q W, k_implied):", {k: (round(v["Q_W"], 2), round(v["k_implied"] or 0, 3)) for k, v in s["layer_check"].items()})
