# padhihenu – design decisions log (replaces padhamoodu / padhanalugu)

## Verified facts (Ferroxcube sheets, 2016; text in `datasheets_txt/`, page images in `datasheet_png/`)
| Core | Ae mm² | Ve mm³ | le mm | centre leg C×F mm | window W×H mm (W from B_min) | 3C97 AL ungapped nH | 3C97 Pv max W/set (100 kHz, 200 mT) |
|---|---|---|---|---|---|---|---|
| E38/8/25 | 194 | 10200 | 52.4 | 7.6 × 25.4 | ≥11.3 × 4.45 | 9600 | 4.9 |
| E43/10/28 | 229 | 13900 | 61.1 | 8.1 × 27.9 | ≥13.3 × 5.4 | 9700 | 6.7 |
| E58/11/38 | 308 | 24600 | 80.6 | 8.1 × 38.1 | ≥20.9 × 6.5 | 10330 | 12.0 |
| E64/10/50 | 519 | 40700 | 79.9 | 10.2 × 50.8 | ≥21.8 × 5.1 | 17000 | 20.0 |
Bsat (3C97, 100 °C, 250 A/m) = 340 mT.

## Errors found in the old padhamoodu / padhanalugu work
1. 5 turns at 100–200 kHz on E38 → B = 0.54–1.08 T (saturated). Needs ≈14 turns @200 kHz.
2. FEA core was ungapped μr=3000 (477 µH); the real A630 part gives 630 nH × N².
3. 2 mm × 70 µm trace at 8.25 A = 59 A/mm² (reports said 11.8).
4. Copper loss from real trace length (642 mm): 11–14 W, not 6.8 W.
5. Core loss 3.2 W was far too low; datasheet gives ≈4.9 W/set at only 100 kHz/200 mT for E38.
6. Window width 10.8 mm (build script) / 6.45 mm (docs) are both wrong; sheet gives ≥11.3 mm.
7. P–S dielectric ≈0.085 mm, not 0.20 mm; no reinforced isolation.
8. Secondary excitation was +8.25 A (should be −8.25 A for load case); mutual-resistance sign error.

## Sizing outcome (analytical, `01_sizing/size_optimize.py`)
- E38 cannot carry 8.25 A at ≤15 A/mm² within its 4.45 mm window (needs 22–55 copper layers).
- Realistic candidates: E64/10/50 or E58/11/38, ~18–20 W total loss → ~99.4–99.5 % (not 99.7 %).
- Core loss, not copper loss, dominates at 200 kHz on 3C97. Lower B + more turns wins.
- >200 kHz would need 3F36-class material (loss data not in these sheets).

## Open inputs needed from owner
- Bus voltage (420 V vs 800 V) and fixed switching frequency, if any.
- Isolation standard (working/reinforced voltage) for the PCB stack.

## Product definition (decided 2026-11-28): Indian EV on-board charger transformer
- Market evidence: Tata Nexon EV pack ~320-333 V nominal (3rd-party estimate), Tata acti.ev platform is 400 V, 3.3 kW / 7.2 kW AC charging options are standard in India, 800 V is premium/niche. => design for the **400 V class** (battery 250-450 V, PFC/DC-link ~400 V, max 420 V).
- India single-phase 230 V / 16 A => 3.3 kW is the natural OBC class.
- Transformer: 1:1, 420 V square-wave worst case for flux, 3.3 kW, 8.25 A rms nominal (final rms/peak from Twin Builder LLC sim).
- Frequency: free choice, swept 100-200 kHz on 3C97 (3F36 would be needed above that).
- Isolation: reinforced isolation target; check IEC 60664-1 / IS/AIS EV charger rules before freezing stack (OPEN).

## Sweep 100-200 kHz, 420 V, J<=15 A/mm2 (analytical, `size_optimize_100_200k.py`)
| Core | Best point | Core loss | Cu loss | Total | Eff |
|---|---|---|---|---|---|
| E38 | does not fit | - | - | - | - |
| E43 | 200 kHz, N=11 | 21 W | 8 W | 29 W | 99.13 % |
| E58 | 200 kHz, N=16 | 6.6 W | 15.8 W | 22.4 W | 99.33 % |
| **E64/10/50** | **200 kHz, N=12-13** | 5-6 W | 14-15 W | **~20 W** | **99.39 %** |
Optimum sits at the top of the band (200 kHz); next to verify in PExprt/Maxwell with real 3C97 loss curves.

## BASELINE DESIGN v0 (analytical, `01_sizing/design_baseline.py` -> baseline.json)
- Core E64/10/50, 3C97, gapped AL=1000 nH (A1000 -- VERIFY 3C97 stock/gap), 200 kHz, 12:12 turns, 1:1
- PCB: 8 layers x 3 oz (105 um), 3 turns/layer x 6.0 mm traces, 0.5 mm spacing, P-S-P-S-P-S-P-S, 0.40 mm P-S dielectric, stack 4.04 mm (window 5.1 mm), board ~95 x 65 mm
- B_pk 0.084 T (4x margin), Lm 144 uH, Im_pk 3.65 A, J 13.1 A/mm2, Rdc 88 mOhm/winding
- Pcu 12.2 W + Pcore 6.0 W = 18.2 W -> 99.45 % (estimate; Maxwell/Icepak to confirm)
- Leakage ~0.43 uH => external Lr needed. Cps est. up to ~2.5 nF (too high; Q3D + try P-S-S-P to cut interfaces 7 -> 3)
- Risks to check: gap fringing loss in windings, via/end-turn crowding, Cps / CM noise, 3 oz fab limits, reinforced-isolation standard.

## NICHE GOALS (owner): (1) minimise inter-winding capacitance Cps, (2) integrate resonant inductor Lr in the transformer leakage (no external inductor)
Tool: `01_sizing/field2d.py` (2D window cross-section solver: leakage, AC/DC resistance, capacitance). Screening only -- end-turn and gap-fringing effects need Maxwell 3D / Q3D.
Solver check on regular PSPS: FR 1.02, Cps 2.4 nF (matches hand calc).

### Findings
- Old "conical helical" (aligned P/S layer pairs stepped outward) did NOT reduce winding-to-winding capacitance: adjacent P and S layers still overlapped fully. Stepping only affected same-winding overlap.
- Fully interleaved PSPS: lowest AC loss (FR~1.0) but Cps ~2.4 nF and leakage ~0.1-0.4 uH => both niche goals fail.
- Side-by-side P|S bands: Cps 18-100 pF, Lk 15-26 uH (window only) but FR 11-25 (copper loss x11-25) => unusable. Conical stepping lowered FR 24.7 -> 11.4 (real benefit, not enough).
- GROUPED stack (all-P layers | one thick dielectric | all-S layers): Cps ~120-140 pF (17-20x lower), FR 1.2-1.3, one 1.2 mm reinforced-isolation plane. Leakage only ~1.5-3 uH.
- Grouped + lateral stagger of S group vs P group (the "conical" offset, 2-4 mm) raises leakage to 7-12 uH, Cps 60-120 pF, FR 2-3.4.
- Leakage scales N^2; required Lr scales 1/f => fewer-frequency/more-turn designs favour integration (N=18-24, 100-135 kHz: Lk 12-24 uH) but copper loss rises (FR~2.3, long turns).
- Ln = Lm/Lr = AL/kappa (kappa = Lk/N^2) is independent of turns: with AL=1000 nH and kappa~10-50 nH Ln would be 20-100. Need gapped AL ~300-400 nH (big gap -> fringing loss to check).

### Cost of full integration (analytical, end-turn factor 2.0 assumed; BIGGEST UNKNOWN)
| Design | Lk | Ln | f | Cps | loss | eff |
|---|---|---|---|---|---|---|
| Regular PSPS + external Lr (reference) | ~0.4 uH | - | 200k | 2.4 nF | ~18 W + inductor | ~99.4 |
| Grouped, no stagger (partial integration) | ~3 uH | - | 200k | ~137 pF | ~15 W | 99.5 |
| Grouped+stagger, t=2, 3oz, 12L (N=12) | 6.8 uH | 12 | 187k | 73 pF | ~28 W | 99.1 |
| Grouped+stagger, t=1, 1oz, 24L (N=12) | 10.4 uH | 8 | 187k | 125 pF | ~37 W | 98.9 |
| Grouped+stagger, N=18 t=3 3oz 12L | 15 uH | 8 | 134k | 74 pF | ~49 W | 98.5 |
| Grouped+stagger, N=24 t=4 4oz 12L | 22 uH | 8 | 100k | 119 pF | ~70 W | 97.9 |
Next: Maxwell 3D (true end-turn leakage + gap fringing), Q3D (Cps), Twin Builder (what Lr/Ln the LLC really needs for 250-450 V battery).

## OPTIMIZER RESULT (05_optimizer, E64/10/50 only; owner constraint "must fit E64")
~3.9 M candidates (5 stack topologies x P/S path order x 4-12 layers x 1-4 oz x trace width x pullback x d_ps 0.1-3 mm x stagger x shunt x PCB bias x Ln, f 100-200 kHz).
Lr target = Q*Rac/(2 pi f) with Q=0.30 (9-19 uH over the band), Lr within +-10 %, SRF>=5 f_sw, dT<=60 K (forced air 40 W/m2K), B<=0.3 T, dps>=0.4 mm.
- Winner family (robust in every what-if): grouped block P..P | S..S, N=10-12, 4 oz (or 3 oz), 10-12 layers, f 140-200 kHz, integrated Lr 8.5-12 uH.
- Typical sweet spot: ~30 W total (99.1 %), Ccm 60-100 pF (vs 2.4 nF interleaved), SRF 6-8 x f_sw, gap ~0.8 mm, Ln 5-8.
- Interleaved PSPS never reaches the Lr target (leakage ~3 % of need). Stagger raises leakage but multiplies AC loss 3-4x (2D FEM) -> rarely wins.
- Make-or-break unknowns: end-turn leakage (if x0.5 and no shunt -> NO feasible design), magnetic shunt mu_r, natural convection infeasible (needs fan/cold plate).
- FEM check of top-5: leakage -12 %, Cps -1.5 %, AC factor +15..24 % vs analytic (copper loss ~+4 W).

## OWNER ANSWERS (2026-11-28) -- supersede earlier assumptions
- Power class 3.3 kW (not 33 kW). Charge-only LLC (not CLLC). Sealed IP67 on-board unit, liquid cold plate, glycol-water coolant 65 C worst case.
- The forced-air (40 W/m2K) thermal model used in the first optimizer run was an UNASKED assumption and is REMOVED.
- New thermal model: conduction to cold plate, dT = Pcore*0.30 K/W + Pcu*0.75 K/W above coolant; limit 110 C hot spot => 45 K budget [R values VERIFY in Icepak]. T_cu = 110 C for resistivity.
- Re-run result (E64 only): 11,956 feasible, 47 Pareto. Thermal is no longer the binding limit (18-26 K rise vs 45 K). Knee weights loss:Ccm:PCB = 2:1:0.5.
- Sweet spot unchanged in family: grouped PPPPPSSSSS(rev?) + magnetic shunt, 4 oz, 10 layers, N=10, 180-200 kHz, Lr ~9.5 uH, ~31 W (99.1 %), Ccm ~60 pF, dT ~19 K.
- Robust to coolant 85 C and to a 2x worse thermal path. Still make-or-break: end-turn leakage + shunt (no shunt & end-turn x0.5 -> 44 feasible, 63 W).

## MAXWELL 3D RESULTS (02_maxwell_icepak) and recalibration of the optimizer
Model: E64/10/50 + plate with real centre-leg gap, closed ring conductors with internal cross-section terminals (no region-boundary extension), P at +I(+Im), S at -I; no magnetic shunt, no core loss. Design #1 converged in 4 adaptive passes (0.6 M tets); fast vs converged differ ~1.5 % (L) / 6 % (loss).
| quantity | design #1 (L10,N10,0.755 mm gap) | design #2 (L12,N12,1.23 mm gap) |
|---|---|---|
| leakage (no shunt) | 3.9 uH (analytic K_end=1: 5.2) | 6.2 uH (8.3) |
| implied end-turn factor K_end | 0.42 | 0.45 |
| Lm vs formula (fringing gain) | x1.26 | x1.43 |
| winding loss / analytic AC | x1.51 | x1.55 |
Calibration now in spec.py: K_end 0.43, K_loss 1.53, fringing gain F = 1 + 347*lg[m]. Gaps beyond ~1.3 mm are EXTRAPOLATED.
Re-ranked top: grouped P6|S6, 12 layers, 4 oz (or 3 oz @200 kHz), N=12, 160-200 kHz, gap 1.5-2.2 mm, shunt required for Lr 8.5-11 uH, total ~43-49 W (98.5-98.7 %), Ccm ~85-92 pF.
Laptop note: solver now runs BelowNormal on E-cores only (build_maxwell.py).

## SCOPE CHANGE (owner, 2026-11-28)
- Icepak is DROPPED from this project. Thermal/CFD of the cold-plate cooling will be done by a mechanical-engineer friend in ANSYS Fluent.
- Electrical scope that remains: Maxwell 3D (in progress), Q3D (winding capacitances), Twin Builder (LLC converter: required Lr/Ln, flux, rms/peak currents), KiCad board.
- Thermal HAND-OFF package to prepare for the friend: (1) heat loads per object (copper loss per layer/winding, core loss, shunt), (2) STEP geometry of core, PCB, shunt, (3) boundary conditions: cold-plate coolant 65 C, hot-spot limit 110 C, contact path through core base, (4) materials and conductivities, (5) the analytic dT estimate (0.30 K/W core, 0.75 K/W copper) as a sanity check to compare with Fluent.
- The optimizer's thermal model stays only as a screening filter, not a final result.

## SHUNT MEASURED IN MAXWELL (design L12, 4 oz, N=12, 160 kHz, gap 1.49 mm, d_ps 1.8 mm; coarse mesh, E-cores throttled)
| | no shunt | shunt (mu_r 8, 0.3 mm, mid P-S gap) |
|---|---|---|
| leakage (L11+L22-2M) | 6.2 uH | 9.6 uH (optimizer had predicted 10.9) |
| Lm | 91.6 uH | 91.8 uH (target 93.8 -> fringing rule c=347/m validated at 1.49 mm) |
| winding loss | 41.4 W | 47.8 W (+15 %, shunt penalty previously unmodelled) |
Calibration added: shunt_eff 0.72 (leakage gain), shunt_loss 1.155. Shunt's own loss/saturation NOT modelled (conductivity 0, no loss data).
Re-ranked (all calibrations): best integrated-Lr designs total 55-62 W (98.1-98.3 %), Ccm 85-250 pF. What-ifs: Q 0.15 (Lr 4.5 uH) 55.7 W; shunt mu_r 15 -> 50.6 W; mu_r 30 -> 46.3 W.
=> Full integration at E64 costs ~35-40 W more than a regular transformer + external Lr (~20 W). Owner decision pending: accept, or hybrid (partial integration).
Scope: Icepak dropped; thermal CFD (Fluent) by owner's mechanical friend -> prepare hand-off package (loss map, STEP, BCs).

## LITERATURE CHECK (2026-11-28) - what we may have missed
- Ansari/Davidson/Foster (IEEE TIE 2022 & 2023, Sheffield eprints 178974 / 186238): LLC Lr integrated in a planar transformer by a magnetic SHUNT. Key ideas we did not use: (a) shunt of HIGH-mu ferrite segments with many small air gaps (same bulk mu as a low-mu shunt, cheap/available); (b) THICK shunt (~1-1.3 mm) so leakage flux lives in the shunt, not in the copper; (c) leakage controlled by shunt thickness/air gaps, Lm by core gap; (d) inserted-shunt layout gives LOW SECONDARY leakage (all Lr on primary side). Their prototypes are 25 W (E32 core, Lm 29 uH, Lr ~8-9 uH, 200-350 kHz): no 3 kW evidence.
- They also state magnetic layers between windings raise eddy loss in the windings (consistent with our measured +15 %).
- Fringing losses of gapped planar LLC transformers: Shafaei/Perez/Ordonez TPEL (FEM-derived model) -> replace our ad-hoc K_loss; keep copper away from the gap; distributed/split gaps cut fringing.

## THICK SHUNT TEST (same design: block L12, 4 oz, N12, 160 kHz, gap 1.49 mm; coarse mesh)
| shunt | leakage (L11+L22-2M) | winding loss | extra loss per uH of added leakage |
|---|---|---|---|
| none | 6.2 uH | 41.4 W | - |
| 0.3 mm, mu 8 | 9.6 uH | 47.8 W | 1.9 W/uH |
| 1.4 mm, mu 15 | 25.2 uH | 94.4 W | 2.8 W/uH |
| 1.4 mm, mu 30 | 32.9 uH | 127.8 W | 3.2 W/uH |
Findings: thick shunt overshoots the 10-11 uH target and winding loss follows the leakage (about 2-3 W per uH at 14 A, 4 oz copper). L11 != L22 (leakage split unequal). Papers' low-loss results are 25 W / 35 um copper; not transferable as-is.
Best tested for ~10 uH: thin shunt (47.8 W). Open ideas: thin (1-2 oz) copper on the layers next to the shunt, bigger shunt-to-copper buffer (stack height limits it), weaker shunt (mu_eff 3-5).

## DESIGN v1 FROZEN (owner decision 2026-11-28) + SYSTEM CHOICES
Design v1 = thin-shunt design: grouped P6|S6, 12 layers x 4 oz, N=12:12 (2 turns/layer, 4.9 mm traces), E64/10/50+plate, gap 1.493 mm, shunt 0.3 mm mu_r 8, d_ps 1.8 mm, 160 kHz. Files: 02_maxwell_icepak/design_v1/. Maxwell (coarse): Lm 91.8 uH, leakage 9.6 uH, winding loss 47.8 W.
System (owner answers): DC link VARIABLE (PFC follows battery 250-450 V) -> LLC near resonance (DCX style), high Lm/Lr acceptable; FULL bridge; generic ideal devices first.
FHA note: with a FIXED 400 V bus, Ln=9.6 could only regulate ~360-450 V (250-300 V needs >350 kHz; no-load gain floor ~0.91). Not an issue with the variable DC link.
Next: Q3D capacitance extraction of v1 -> Twin Builder LLC (full bridge, Cr ~103 nF for fr=160 kHz) -> compare currents/ZVS/loss with the optimizer.

## Q3D RESULT (design v1, fast settings, core as floating conductor, shunt eps_r 4/10/20)
C(P,S) 48-56 pF, C(P,core) 40 pF, C(S,core) 45 pF, core series path ~21 pF => common-mode total 70-77 pF (optimizer predicted Cps 47-58, Ccm 85). Intra-winding capacitance (~205 pF) is analytic only (Q3D nets are single conductors).
## TIME-DOMAIN LLC (07_converter/llc_sim.py, ideal devices, full bridge, fixed fr=160 kHz, Cr=103 nF, battery = ideal source)
Operating points (assumption [VERIFY]: I_max 9.2 A): 250 V/2.3 kW, 360 V/3.3 kW, 450 V/3.3 kW. Vbus ~ 0.95 Vbat at resonance.
Ip_rms 11.4/11.7/10.2 A, Is_rms 10.4/10.3/8.3 A, Ip_pk ~16 A, ZVS current at edge 4-8 A (ample), B_pk 0.06-0.11 T.
Copper loss with Maxwell R (R1 0.242, R2 0.285 ohm, equal split assumed): 62/64/45 W; core 2/5/8 W => transformer eff 97.3/98.0/98.4 %.
KEY: the worst case is 360 V (3.3 kW => 9.17 A), not 400 V (8.25 A) used by the optimizer: loss ~ +25 %. Rated-power voltage must be specified.
Twin Builder: component names found (Simplorer Elements\Basic Elements\Circuit\Passive Elements:R/L/C, Sources:E/I, Semiconductors System Level:D, Ideal Switches:S, Transformers\Single-Phase Systems:TFR1P2); schematic wiring not yet scripted.

## MAXWELL: INTERLEAVED AND THIN-COPPER TESTS (coarse mesh, throttled)
| design | leakage | Lm | winding loss | note |
|---|---|---|---|---|
| v1: block P6|S6, 4 oz, thin shunt (ref) | 9.6 uH | 91.8 | 47.8 W | 14.0 A pk primary |
| v1 with 2 oz on the 4 layers around the P-S boundary | 9.3 uH | 92.2 | 48.2 W | NO gain from thin copper |
| pairs PPSSPPSS, N8, 4 oz, 200 kHz, stagger 4 mm, 3 shunts | 2.1 uH (optimizer predicted ~8.8) | 47.1 (target 75) | 44.4 W (optimizer 43.2) | 15.6 A pk primary; leakage model for stagger+multi-shunt WRONG |
Conclusions: thin copper near the shunt does not help; partially interleaved+stagger misses leakage 4x and does not reduce loss; K_loss 1.5 confirmed again. Measured Maxwell AC/DC winding-loss ratio for v1 is ~3.5 (DC 13.6 W vs 47.8 W). Only the grouped block family is validated.
Template now supports per-layer copper thickness (h_layers_mm) and a shunt in every P-S gap.

## CONVERTER CHECK AT Lr 6.2 uH (07_converter/llc_check_lr.py) + RE-OPTIMIZATION WITH FREE Lr
With the variable DC link Lr is a FREE parameter (Cr is chosen to set fr=160 kHz). No-shunt design (L11 93.93, L22 95.49, M 91.59 uH -> Lr 6.24 uH, Cr 159 nF, Q 0.20) works:
ZVS current 4.3-7.7 A at 250/360/450 V, secondary current at switching ~0 (ZCS diodes), Vcr_pk ~100 V, light load (1 A) OK. Transformer loss at 360 V/3.3 kW 58.5 W vs 68.2 W with shunt (eff 98.26 vs 97.97 %).
Tolerance (Lr +-10 %, Cr +-5 % => fr 149-173 kHz): Vbus changes <1 %, ZVS kept; if fr < f_sw secondary diodes hard-commutate (0.7-1.8 A) => set f_sw at/below the lowest fr or trim.
Optimizer with free Lr (2.5-8 uH), NO shunt: best 32.0 W (400 V basis; ~37 W at 360 V) = PPPPPPSSSSSS(rev), 12 layers, 4 oz, N=12, 120 kHz, trace 8.0-8.3 mm, d_ps 1.8 mm, Lr 4.1 uH, Lm 133-188 uH, gap 0.6-0.9 mm, Ccm ~150 pF, dT ~20 K. Ccm<=100 pF: 34.7 W (L10, 160 kHz, N10, Lr 2.7 uH).
NOT YET VERIFIED IN MAXWELL (120 kHz, 8 mm traces are outside the calibrated geometry).

## DESIGN v2 (shunt-free, Lr free) VERIFIED  -> 02_maxwell_icepak/design_v2/
Maxwell (coarse): L11 193.9, L22 195.9, M 192.7 uH => leakage 4.55 uH (pred 4.13), Lm 192.7 (target 187.7: gap rule OK at 0.57 mm), winding loss 19.7 W (pred 22.4; loss factor 1.43 vs 1.53 assumed).
Q3D: C(P,S) 86 pF, C(P,core) 66, C(S,core) 68, core path 34, CM total 120 pF (pred 147).
Converter (variable bus, full bridge, ideal devices, 120 kHz, Cr 387 nF, R1 0.109 / R2 0.117 ohm): 360 V/3.3 kW: Ip_rms 10.7 A, ZVS current 3.9 A, Ptr 31.2 W (99.06 %); 250 V 27 W; 450 V 28 W; light load OK.
vs v1: 68 W -> 31 W transformer loss at 360 V, no shunt, no thin 0.3 mm sheet, CM 75 -> 120 pF. vs regular (+external inductor 28-38 W, CM 1.3-2.7 nF): loss PARITY, CM ~15x lower, no external inductor.
Est. thermal rise (R_cu 0.75, R_core 0.30 K/W, unverified): ~20 K at 360 V -> fits even 85 C coolant (25 K budget). Needs Fluent confirmation.

## TWIN BUILDER LLC (07_converter/build_llc_tb.py -> tb_v2_360V/llc_v2.aedt) - design v2, 360 V / 3.3 kW, 120 kHz
Schematic built and solved by script: +-Vbus trapezoid (ideal full bridge), Cr 387 nF, built-in transformer T-model (TFR1P1+TFR1P2: Lm 192.7 uH, Lk1 1.27, Lk2 3.28 uH, Rcu 0.109/0.117 ohm, Rfe 20 kohm), diode bridge (Vf 1 mV), battery 360 V + 5 mohm.
Results (last 10 cycles): Ip 10.5 A rms / 15.3 pk, Is 10.0 A rms / 14.9 pk, Vcr 53 V pk, Io 8.98 A, P_in 3269.5 W, P_out 3233.9 W; Cu 23.9 W + core(Rfe) 6.7 W = 30.6 W transformer loss (Python model 31.2 W); diodes 2.8 W (ideal-ish), battery ESR 0.5 W.
Primary current at bridge edges 3.6-4.2 A (ZVS), rectifier current at edges 0.0 A (ZCS). Agreement with llc_sim.py within ~2 %.
Tooling notes: component values via SetPropertyValue("Quantities",...); source period is TPERIO (PERIO = flag); setup edit needs ["NAME:TR","Name:=","TR","TransientData:=",[Tend,Hmin,Hmax,False,"0"]]; results read from .sdb with ole_read.py + sdb_read.py (no reports needed).
Schematic wiring is electrically verified (netlist) but visually untidy (diagonal wires): redraw before using as a report figure.
Figures: 08_report_figures/ (waveforms, comparison, operating points) and screenshots/ (Maxwell v2 model, Q3D v2 model, Twin Builder schematic).

## FIELD PLOTS + TIDY SCHEMATIC (no re-solve needed; post-processing of the solved v2 project)
Fields exported from the solved Maxwell project with FieldsReporter.ExportOnGrid (needs varVals ["Freq:=","120kHz","Phase:=","0deg"] and the stack quantity B or J), then drawn in matplotlib with the geometry overlaid (02_maxwell_icepak/export_fields*.py, plot_fields.py). ANSYS's own plot-image export from a script did not write files, so plots are drawn outside ANSYS.
Figures: 08_report_figures/fig6 (|B| + flux lines), fig7 (|J| in the 12 layers: strong edge crowding, up to ~120 A/mm2 vs ~10 average), fig8 (gap zoom; coarse because of the fast mesh).
Core flux: 100-130 mT in plate/base (analytic 133 mT at 400 V), local hot spots to ~170 mT on the colour scale (max 242 mT at a leg corner in the coarse export), saturation 340 mT.
Tidy Twin Builder schematic: 07_converter/llc_tb_template_tidy.py (build_llc_tb.py ... --tidy); identical results to the diagonal-wire version. Screenshot: screenshots/shot3b_twinbuilder_llc_schematic_tidy.png.
HOW THE CIRCUIT IS LINKED TO THE MODEL: not a live link. Parameters are extracted from Maxwell (L11, L22, L12 -> Lm, Lk1, Lk2; winding loss -> Rcu), analytic iGSE (core loss -> Rfe), and typed into Twin Builder's transformer T-model. Q3D capacitances are NOT yet in the circuit.

## Thermal hand-off release rel_20261128_v1 (2026-11-28)
Package in 06_thermal_handoff/rel_20261128_v1 (STEP with 26 named bodies, bodies.csv, materials.csv, bc.json, operating_point.json, results template, README, QUESTIONS, heat_map.png), generated by 06_thermal_handoff/make_release.py.
Heat at 360 V/3.3 kW: Cu 24.7 W (primary 15.2, secondary 9.6) + core 6.5 W = 31.2 W. Copper split from Maxwell per-object ohmic loss scaled by (I_op/I_run)^2. Core loss analytic. Material k values and pad/potting are assumptions marked VERIFY. Friend to return temperatures via results_template.csv.
