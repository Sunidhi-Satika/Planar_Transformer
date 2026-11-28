# padhihenu design-space optimizer (E64/10/50 only)

Automated sweep + Pareto engine for the 3.3 kW planar LLC transformer. **Hard constraint: must fit Ferroxcube E64/10/50.**

```
python test_physics.py      # unit tests of every physics model (Dowell, iGSE, MMF, ...)
python calibrate.py         # fit analytic models to the 2D field solver -> calibration.json
python run_optimizer.py     # ~4 M combinations in seconds -> out/*.csv, out/*.png
python sensitivity.py       # what-if on every uncertain assumption
python verify.py            # re-check the top 5 with the 2D solver
```
Files: `spec.py` (all assumptions, tagged [VERIFY]), `physics.py` (equations + citations), `engine.py` (vectorised sweep),
`pareto.py` (non-dominated sort + knee), `run_optimizer.py` (report/plots), `calibrate.py`, `sensitivity.py`, `verify.py`.

Models: energy-method leakage with HF eddy drop, magnetic shunt, +-10 % d_ps tolerance; Ferreira/Dowell per-layer AC loss from the MMF profile;
iGSE core loss; gap fringing pullback rule (>=2.5 lg, exclude <1 lg); thermal dT; capacitance network (Cps, energy-weighted Cintra, Ccore via floating ferrite),
SRF >= 5 f_sw and no-load FHA gain distortion.  Validation: leakage within ~10 %, Cps within ~2 %, AC factor within ~25 % of the 2D solver.
Known limits: end-turn leakage (K_end), gap fringing coefficient, shunt permeability and stagger corrections are NOT yet confirmed -> Maxwell 3D / Q3D.
