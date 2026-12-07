# Thermal design of the 3.3 kW planar LLC converter: interim report

Thermal / Fluent side of the project. The electrical design (3.3 kW LLC, E64/10/50 3C97 planar transformer,
leakage inductance used as Lr, 12 layers x 4 oz, 120 kHz) is the frozen input from the electrical repository
(`thermal_handoff/rel_20261128_v1`, Zenodo DOI 10.5281/zenodo.22043332). Nothing in it was changed.

Status: interim. All results below are steady conduction / laminar-flow Fluent 24.1 runs on meshes that are
coarse by design (transformer cells 1.0 mm). The fine-mesh confirmation, real-part data and a physical
validation are still open (see "Open items"). Every number is a model result under the stated assumptions,
not a measurement.

## 1. Result in one paragraph
With a transformer-only cold plate (no housing paths) the winding hotspot is 118.7 C and the core 116 C, i.e.
over the 110 C ferrite limit. Adding the three extra heat paths (side filler, board-overhang pads, top lid)
and a real aluminium housing with a glycol channel brings the hotspot to 86.6 C (core 79.1 C) at 65 C coolant
and 106.5 C (core 99.1 C) at 85 C coolant, with parallel fins. In the whole-charger model (about 151 W on one
shared plate, 3 L/min, one series channel) the transformer hotspot is 88.3 C at 65 C and 108.2 C at 85 C, and
the placeholder switch junctions stay near 83 C and 103 C. The coolant heats up by only 0.86 K end to end.

## 2. Method
- Geometry from `assembly.step`; hex mesh built by `thermal_work/build_mesh.py` (core and board analytic, 24
  copper rings classified from the STEP), written to Fluent by `mshwriter.py`.
- Heat: 31.21 W (copper 24.71, core 6.5) from `bodies.csv`; copper loss computed with Cu at 20 C by the
  electrical side (+-15 %).
- Fluent 24.1 through pyfluent 0.27 in an isolated venv. Thin pads/fillers are thin-wall resistances. Flow is
  solved first, then frozen while energy is solved. Heat balance is checked in every run.
- Limits used: core 110 C, copper 125 C, FR4 130 C.

## 3. Results
### 3.1 Transformer alone (stage 1, ideal fixed-temperature surfaces, 65 C)
| case | hotspot C | core max C |
|---|---|---|
| base only, 0.75 mm / 3 W/mK pad (708k cells) | 118.7 | 116.0 |
| + core sides, base level | 114.7 | |
| + core sides, full height | 92.6 | |
| + board-overhang pads | 104.5 | |
| + top lid | 89.6 | 81.7 |
| sides + overhang | 87.8 | |
| all three paths | 83.4 | 76.4 |
| all three at 85 C | 103.4 | |
| all three, heat x1.15 | 85.8 | |
| all three, pad k 1.5 / 8 W/mK | 84.3 / 82.7 | |

Heat leaves in parallel: core base pad 8.2 W, lid 8.9 W, board overhang 9.1 W, sides 5.0 W (stage 2, 31.2 W).

### 3.2 Transformer in a real housing with a glycol channel (stage 2, 3 L/min)
| channel | inlet C | hotspot C | core max C | pressure drop Pa |
|---|---|---|---|---|
| plain | 65 | 89.4 | 82.0 | 37.5 |
| parallel fins | 65 | 86.6 | 79.1 | 128.7 |
| pin fins | 65 | 86.8 | 79.3 | 910.7 |
| parallel fins | 85 | 106.5 | 99.1 | 101.0 |
| parallel fins, heat x1.15 | 65 | 89.8 | 81.3 | 128.7 |

Parallel fins give roughly ten times the temperature gain per pascal of pin fins and a steady flow, so they
are the chosen channel. Hotspot moves to ring P_L4_R0. About 84 % of the copper-to-coolant resistance
(0.69 K/W) is inside the transformer (pads, ferrite, FR4), not in the coolant film.

### 3.3 Whole charger on one shared plate (stage 3, 794k cells, 151.2 W, 3 L/min, 65 C unless stated)
| | plain | parallel fins | copper slug | parallel, order reversed | parallel, 85 C | parallel, k 96 Al |
|---|---|---|---|---|---|---|
| PFC switch case max C | 84.3 | 77.6 | 82.8 | 78.9 | 97.5 | 78.8 |
| PFC Tj estimate C | 89.3 | 82.6 | 87.8 | 83.9 | 102.5 | 83.8 |
| LLC bridge Tj estimate C | 82.1 | 75.4 | 81.5 | 76.2 | 95.3 | 75.8 |
| rectifier Tj estimate C | 81.0 | 76.2 | 81.2 | 76.7 | 96.0 | 76.8 |
| transformer hotspot C | 89.1 | 88.3 | 89.1 | 87.1 | 108.2 | 89.7 |
| transformer core max C | 81.8 | 80.9 | 81.9 | 79.7 | 100.8 | 82.6 |
| loop pressure drop Pa | 154.5 | 218.7 | 154.5 | 221.4 | 168.8 | 218.7 |
| coolant rise K | 0.857 | 0.857 | 0.857 | 0.857 | 0.856 | 0.857 |

Heat balance (heat in = mdot cp dT) closes to below 0.02 W in all six runs.

Findings:
- Fins under the switch zone cut the PFC case by 6.8 K for +64 Pa. A copper slug gives only 1.6 K, because the
  laminar film, not spreading in the plate, limits the switches.
- With the assumed losses even the plain channel keeps the switch junctions below 90 C at 65 C coolant, so fins
  are insurance rather than a necessity until real parts are chosen.
- Order matters more than the bulk 0.86 K rise suggests (laminar flow does not mix): switches first is better
  for the switches (reversed order: PFC case +1.4 K) and costs the transformer 1.2 K.
- Transformer hotspot in the full loop is 88.3 C against 86.6 C alone: 1.7 K from coolant pre-heated by the
  switches upstream.
- Die-cast aluminium (k 96 instead of 150): transformer hotspot +1.4 K, PFC case +1.2 K.

## 4. Assumptions that drive the answer
- Everything except the transformer is a placeholder, not a designed part: PFC switches 50 W, LLC bridge 20 W,
  rectifier 20 W, PFC inductor 20 W, output choke 10 W (typical mid-range values from the hand-off file); EMI
  filter, caps and control (~17 W) assumed off the plate. Twelve TO-247-class packages with a 0.3 mm, 3 W/mK
  insulating pad; Tj = case + P x 0.4 K/W (assumed R_th(j-c)).
- Pad 0.75 mm and filler 0.5 mm at 3 W/mK are assumed values (marked VERIFY in the hand-off); pad k 1.5 to 8
  moves the transformer hotspot by about 2 K.
- Aluminium k 150 W/mK; lid, wall and base modelled as one solid (no joint resistance); the channel is one
  straight 65 x 4 mm path with no ports, bends or manifold losses; coolant 50/50 glycol-water with constant
  properties; 3 L/min through the whole series path; steady laminar flow.

## 5. Open items
1. Fine-mesh confirmation of the stage-2 channel comparison (0.5 mm mesh, needs about 6-8 GB free RAM); on the
   coarse mesh a fin gap is only 2 cells wide, so the film resistance is uncertain.
2. Replace the placeholder losses, packages and R_th(j-c) with real parts; a power module would change the
   switch zone.
3. Lid joint resistance, tolerance stack of the pads, port / manifold / bend losses (usually 1-5 kPa), copper
   slug galvanic corrosion (not recommended anyway).
4. Heat x1.15 at 85 C coolant (estimated about 109.7 C hotspot, core about 101 C, not run).
5. Validation by measurement (thermocouples or IR on a prototype) of the pad and filler resistances.
6. Repository clean-up: remove the temporary hand-off files (`QUESTIONS.md`, `HANDOFF.md`,
   `results_template.csv`), add cross-links between the electrical and thermal repositories, publish the
   final report on Zenodo and link both ways.

## 6. Files
- `thermal_work/`: mesh builders (`build_mesh.py`, `build_housing.py`, `build_charger.py`, `mshwriter.py`),
  solver drivers (`run_case.py`, `run_variant.py`, `run_housing.py`, `run_charger.py`), batch scripts
  (`run_variants.ps1`, `run_stage3.ps1`), summaries (`summarize_*.py`, `stage3_table.txt`) and the per-case
  `*_summary.json` / `*_zones.csv`. Large case/data/mesh files are not in the repository.
- Re-run: `thermal_work/venv_pf241` (pyfluent 0.27 + gmsh + numpy) with Fluent 24.1, 4 cores, about 3.5 GB RAM
  per case.
