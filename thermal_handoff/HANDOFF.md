# Thermal hand-off protocol (electrical side <-> Fluent side)

Roles: **Electrical** (Maxwell/Q3D/optimizer, no Fluent) -> sends losses + geometry.  **Thermal** (Fluent, no AEDT) -> sends temperatures back.
Nobody needs the other's software: everything crosses as plain files (STEP, CSV, PNG, one JSON).

## Folder = one release. Name:  `rel_YYYYMMDD_vN/`  (tag the same name in git). Never edit a release; make a new one.
## Units everywhere: mm, W, degC, W/m3 for volumetric heat. Origin = centre of the E64 core, z up (plate side = +z). Y = core depth axis.

### Electrical -> Thermal (we send)
| file | content |
|---|---|
| `assembly.step` | E64 core + plate (with centre-leg gap), 12/N copper rings, FR4 board, shunt sheet. One solid per body, names listed in `bodies.csv` |
| `bodies.csv` | body, material, volume_mm3, heat_W, heat_W_per_m3, source (Maxwell / analytic), note |
| `materials.csv` | conductivity (W/mK, orthotropic where needed), density, cp, source |
| `bc.json` | cold-plate surface (which face, T or h+T_coolant), other faces, limits (core <=110 C, copper <=125 C, FR4 Tg), solver hints |
| `operating_point.json` | Vbus, P, f_sw, I_rms primary/secondary, Im_pk, T_cool = 65 C |
| `README_release.txt` | one paragraph: what changed vs previous release, known limitations |

### Thermal -> Electrical (we ask back)
| file | content |
|---|---|
| `results_template.csv` (fill) | per body: T_max, T_mean, T_min [degC] |
| `field_*.png` | temperature contours: mid-plane through windings, core, board surface (with colour bar) |
| `hotspot.txt` | location (x,y,z mm) and value of the global maximum + which body |
| `mesh_and_solver.txt` | element count, solver, convergence criterion, whether natural convection/radiation was on |
Optional: `T_on_rings.csv` (mean T per copper ring) so we re-evaluate copper resistivity at the real temperature and iterate once or twice.

### Loop
1. We freeze a design -> release N (loss map at T_cu guess 110 C).
2. Thermal solves steady state -> returns results.
3. We recompute copper loss at the returned ring temperatures (rho rises ~0.4 %/K) -> release N+1 if loss changed >3 %.
4. Stop when hot spot changes <2 K between releases.

### Ground rules
- Questions in writing in `QUESTIONS.md` inside the release (one line each, answered inline) -> no lost decisions.
- If the thermal side changes geometry/materials, say so in `mesh_and_solver.txt`.
- Losses are ELECTRICAL estimates (+/-15 %); report temperatures with that uncertainty in mind.
