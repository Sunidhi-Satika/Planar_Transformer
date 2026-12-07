# 3.3 kW Planar LLC Transformer with Integrated Resonant Inductor (EV On-Board Charger)
### E64/10/50 · 3C97 · 12-layer 4 oz grouped winding · 12:12 turns · 120 kHz · 250–450 V battery

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22043332.svg)](https://doi.org/10.5281/zenodo.22043332)

> **Status:** design **v2** (this repository) replaces the earlier 10-layer E38 "conical helical" design, which is kept in the git history and in the Zenodo record above. The Zenodo report will be updated to match this design.

---

## Project goals

Charge-only, liquid-cooled (65 °C coolant cold plate), sealed on-board charger transformer for the Indian EV market (400 V-class battery, 250–450 V, variable DC link, full-bridge LLC). Two niche goals:

1. **Minimise winding-to-winding capacitance** (common-mode noise). All primary layers are grouped on one side of one thick dielectric, all secondary layers on the other.
2. **Use the transformer's leakage inductance as the LLC resonant inductor** – no external inductor.

## Design v2 at a glance

| item | value |
| :-- | :-- |
| core | Ferroxcube E64/10/50 + plate, 3C97, centre-leg gap 0.57 mm |
| winding | 12 layers × 4 oz (0.14 mm), P6 \| S6 grouped, 2 turns/layer, N = 12:12, 8 mm traces |
| frequency | 120 kHz, Cr 387 nF |
| Lm / leakage (Maxwell 3D) | 192.7 µH / 4.55 µH (used as Lr) |
| winding capacitance (Q3D) | C(P,S) 86 pF, common-mode total ≈ 120 pF |
| converter, 360 V / 3.3 kW (Twin Builder, Python cross-check) | ZVS on all points, ~31 W transformer loss (≈ 99.06 %) |
| other points | 250 V ≈ 27 W, 450 V ≈ 28 W |
| thermal (Fluent, interim, model-only) | winding hotspot 86.6 °C at 65 °C coolant, 106.5 °C at 85 °C, in an aluminium housing with a parallel-fin glycol channel; see [`THERMAL_REPORT.md`](THERMAL_REPORT.md) |

Versus a regular interleaved transformer + external inductor: loss parity, ≈ 15× lower winding capacitance, no external inductor. Full derivations, assumptions and results are in the detailed report (see the Zenodo DOI above).

## Repository layout

| folder | content |
| :-- | :-- |
| `optimizer/` | design-space optimizer (physics, calibration against FEM, Pareto) – start with its `README.md` |
| `maxwell_q3d/` | AEDT scripts (Maxwell 3D build, Q3D, thermal export), design v2 parameters, solved projects in `projects/` (`maxwell_v2.aedt`, `q3d_v2.aedt`), STEP + loss export in `thermal_export/` |
| `converter/` | LLC time-domain model (Python) and Twin Builder build scripts; solved schematic `projects/twinbuilder_llc_v2.aedt` |
| `thermal_handoff/` | thermal CFD hand-off package (inputs for the Fluent work) |
| `thermal_work/` | Fluent thermal / cooling-system work: mesh builders, solver scripts, case summaries |

Solver result folders (`*.aedtresults`) are not tracked (too large); re-solve from the `.aedt` projects (ANSYS Electronics Desktop 2024 R1).

## Thermal / liquid-cooling design (Fluent)

Done on top of the frozen electrical design, using the package in [`thermal_handoff/rel_20261128_v1/`](thermal_handoff/rel_20261128_v1/). Interim report: [`THERMAL_REPORT.md`](THERMAL_REPORT.md); scripts and per-case results: [`thermal_work/`](thermal_work/).

- Transformer on a bare cold plate: hotspot 118.7 °C, core 116 °C (over the 110 °C limit).
- With side filler, board-overhang pads, a top lid and a real aluminium housing with a parallel-fin glycol channel: hotspot 86.6 °C (core 79.1 °C) at 65 °C coolant; 106.5 °C (core 99.1 °C) at 85 °C.
- Whole charger (about 151 W) on one shared plate at 3 L/min: transformer hotspot 88.3 °C at 65 °C, 108.2 °C at 85 °C; coolant rises only 0.86 K.
- Status: coarse meshes, placeholder losses for the non-transformer parts, no measurement yet. Open items are listed in the report. The thermal repository link and a Zenodo report for this part are still to come.

The original hand-off protocol is kept in [`thermal_handoff/HANDOFF.md`](thermal_handoff/HANDOFF.md) until clean-up.

## Reproducing

```text
python optimizer/run_optimizer.py            # design search
python maxwell_q3d/build_maxwell.py       # needs ANSYS AEDT (headless)
python converter/llc_sim.py                  # LLC converter model
python thermal_handoff/make_release.py       # regenerate the thermal release
```

## Citation

```bibtex
@misc{satika2026planar,
  author    = {Sunidhi Satika},
  title     = {3.3 kW Planar Transformer Design & FEA Dataset},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.22043332},
  url       = {https://doi.org/10.5281/zenodo.22043332}
}
```

**Author:** Sunidhi Satika, Department of Electrical Engineering, IIT Bhubaneswar
