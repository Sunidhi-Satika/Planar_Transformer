THERMAL HAND-OFF  rel_20261128_v1   (3.3 kW EV on-board charger planar transformer, E64/10/50, 3C97)
=====================================================================================================
Goal: design the liquid-cooling path for this transformer and report the resulting temperatures. The geometry, heat loads, coolant temperature (65 C, 85 C hot case) and temperature limits are fixed; HOW the heat reaches the coolant is yours to choose (see bc.json: free_to_design). The simple core-bottom cold plate in bc.json is only a reference.

FILES
  assembly.step              26 solids, units mm, origin = centre of core footprint, z up. Bodies are named:
                             Core (E-core + plate, one solid), PCB_FR4, and 24 copper rings P_Lk_R0/R1 (primary, layers 1-6),
                             S_Lk_R0/R1 (secondary, layers 7-12).  Copper layers are 0.14 mm thick, 0.12 mm / 1.8 mm apart.
  bodies.csv                 per body: material, volume [mm3], heat [W], heat density [W/m3]  (apply as volumetric source)
  materials.csv              conductivities etc. (values marked VERIFY are typical, not measured)
  bc.json                    fixed inputs, what you are free to design, open items we have not specified
  operating_point.json       main case 360 V battery, 3.3 kW, 120 kHz; total heat 31.2 W (Cu 24.7 + core 6.5)
  heat_map.png               picture of the heat distribution
  maxwell_object_loss_raw.csv  raw Maxwell numbers (400 V basis) before scaling to 360 V
  results_template.csv       fill and send back: T_max / T_mean / T_min per body + global hotspot location

SCOPE
  This is your project too. Please do NOT change the electrical design (core, winding, turns, layers, frequency, resonant tank, operating points,
  transformer heat values). Everything mechanical/thermal is yours: housing, cold plate, flow, layout, added components. For other charger
  components assume typical market values (bc.json gives indicative ones) or your own, give their heat/losses, and tell us what you assumed.
  If a mechanical need would require an electrical change, send it back as a request.

NOTES
  * Heats are electrical estimates, +-15 %. Copper loss comes from a 3D eddy-current solve; core loss is analytic.
  * The board in the STEP is not yet cut to a final outline; the copper rings are simplified (no vias/jogs).
  * Heat is concentrated in layers 1 and 6 (primary outer) - check these first for hotspots.
  * Limits: core 110 C, copper 125 C, FR4 130 C.
  * Our own rough estimate used core-to-plate 0.30 K/W and copper-to-plate 0.75 K/W (UNVERIFIED); please report the effective values you get.
  * Send back: results_template.csv, a screenshot of the temperature field on the mid-plane (y=0) and on the board, and
    the answers to QUESTIONS.md.
