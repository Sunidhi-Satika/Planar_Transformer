"""Compact table of run_charger.py summaries: python summarize_charger.py tag1 tag2 ..."""
import json, sys
S = [json.load(open(t + "_summary.json")) for t in sys.argv[1:]]
rows = [("cells", lambda s: s["cells"]), ("option", lambda s: s["option"] + ("_rev" if s.get("rev") else "")),
        ("T_inlet_C", lambda s: s["args"]["T"]), ("heat_W", lambda s: s["Q_in_W"])]
for r in ("pfc", "llc", "rect"):
    rows += [(r + " plate max C", lambda s, r=r: s["rows"][r]["T_plate_under_max_C"]),
             (r + " case max C", lambda s, r=r: s["rows"][r]["T_case_max_C"]),
             (r + " Tj est C", lambda s, r=r: s["rows"][r]["Tj_est_max_C"])]
rows += [("L_pfc plate C", lambda s: s["inductors"]["l_pfc"]["T_plate_under_C"]),
         ("L_out plate C", lambda s: s["inductors"]["l_out"]["T_plate_under_C"]),
         ("xfmr hotspot C", lambda s: s["transformer_Tmax_C"]), ("core max C", lambda s: s["core_Tmax_C"]),
         ("copper max C", lambda s: s["copper_Tmax_C"]), ("lid avg C", lambda s: s["lid_Tavg_C"]),
         ("dp loop Pa", lambda s: s["dp_total_Pa"]), ("coolant dT K", lambda s: s["dT_coolant_K"]),
         ("Q enthalpy W", lambda s: s["Q_enthalpy_W"]), ("balance err W", lambda s: s["balance_err_W"]),
         ("Q flux in/out W", lambda s: s["Q_flux_inlet_outlet_W"]), ("Q wet W", lambda s: s["Q_wet_W"]),
         ("adiabatic W", lambda s: s["paths_W"].get("adiabatic_all", 0.0))]
print("%-18s" % "", *["%15s" % s["tag"][:15] for s in S])
for name, f in rows:
    vals = []
    for s in S:
        v = f(s)
        vals.append("%15.4g" % v if isinstance(v, (int, float)) else "%15s" % v)
    print("%-18s" % name, *vals)
