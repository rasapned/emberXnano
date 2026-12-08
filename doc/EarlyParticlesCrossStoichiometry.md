# Early particles: one parameter set for lean, stoichiometric and rich? (2026-11-25/26)

Status: **open.** Lean and stoichiometric can be brought close with one set; rich cannot
with the parameters varied so far.

## Setup

- Cases: `single_Igor_impingingJet_fixedT_particlesEnergy.py` (early particles, energy,
  evaporation, OpenFOAM surface reactions, prescribed heats). It runs with the OpenFOAM
  temperature **and** centre-line flow prescribed (`single_Igor_impingingJet_fixedT_fixedU.py`),
  with the stagnation plane at the end of the domain.
  - Mechanism: compact `opt-compact-mech-OF2_OFkinetics_FeTransp.yaml`. It is *not* the
    kinetics of the OpenFOAM jet cases (CombSymp_26, 81 reactions): five Fe reactions differ
    and two are missing, see `caseLog/CASE_LOG.md` (2026-11-26).
  - Cases: lean L500, stoichiometric S500, rich R500. Extra lean XL is left out.
  - Inlet: from the sccm flows.
- Grid: `python/ember/examples/run/jetGridT_fixedU_2026-11/` (local only).
  - `jet_grid.py <variant>`: `case=S`/`case=R` selects the case; new option `sigma=` scales
    the surface tension.
  - `metrics.py`, `plot_cases.py`.
  - `dispatch.sh` keeps 4 runs going from `pending.txt`.
  - Details are in `caseLog/CASE_LOG.md`.
- Measurements:
  - Lean T_p band: the five optical models in `run/EXP/TEMP/BB TEMP*_LEAN 500.dat`.
  - S/R T_p band: `TEMP_PART_S500.dat`, `TEMP_PART_R500.dat` (added 2026-11-25). Points
    where the measured volume fraction is < 5 % of its peak are dropped (e.g. S at 11 mm,
    2370–3410 K).
  - Volume fraction (arbitrary units), Fe, FeO.
- Targets:
  - **Extinction:** L, R 8–12 mm; S 9–13 mm, from where the measured volume fraction vanishes
    (L ≈ 9.5, S ≈ 11, R ≈ 9.5 mm).
  - **T_p** inside the band (25 K tolerance).
  - **Regrowth** < 0.1 % of the peak.
  - **Peak d_p** ≥ 1 nm.
  - **Gas Fe** below the no-particle run.
- **Early zone only (x ≤ 25 mm).** In S and R, particle mass builds up in a thin layer at the
  end of the domain. That boundary is the free stagnation plane (V = 0, U ≈ 20 1/s radial
  outflow), not a wall.
  - Cause: the residence time diverges as V → 0. The last 0.9 mm takes 45–52 ms, as long as
    the whole stretch from 25 mm to L − 1 mm.
  - The gas there is cool (S 1190 K, R 920 K) and still carries most of its Fe (S 4.5e-4,
    R 1.9e-4 without particles; lean only 6e-6), so the Fe condenses.
  - Size: in S, 0.18× the early peak at L − 1 mm and 13× at the last node (d_p 28 nm); in R,
    0.3–0.4× within the last mm; none in lean.
  - It is beyond the measured early zone (the signal is gone by ~10 mm), so it is reported as
    `plane%` and not scored.

![cases](figures/earlyParticles_crossStoichiometry.png)

## Results

| Set | L: xEnd / T_p miss mean, max / regr. / d_p | S: xEnd / T_p miss / d_p | R: xEnd / T_p miss / d_p |
|---|---|---|---|
| reference (OpenFOAM heats, rates) | 6.3 mm / 59, 293 K / 0.02 % / 0.54 nm | 12.2 / 21, 115 K / 0.54¹ | 8.9 / 0, 0 K / 0.54 |
| **lean pass** (fdH 0.82, pairNeutral, A_O2-O 2, A_H2O-H2 2, sdH_O2-O 1.3, A_H-OH 0.95, A_OH-FEOH 0.1) | **8.3 / 2, 16 / 0.080 / 1.19 (all met)** | 12.1 / **236, 299** / 1.18 | 7.0 / **150, 334** / 0.77 |
| **compromise** (no pairNeutral: dH_H2-H2O +35 kJ/mol, A_H2-H2O 0.1, sdH_O2-O 1.0, sdH_O-X 1.5, Tolman 0.23 nm; rest as R2) | 7.6 / 0, 0 / 0.047 / 1.20 | 10.1 / 64, 169 / 1.02 | 7.0 / 15, 74 / **0.64** |
| same, sdH_O-X 2 | 6.9 / 0, 0 / 0.005 / 1.16 | 10.1 / 45, 129 / 0.99 | 7.2 / 8, 45 / **0.62** |

¹ The metric gives 1.01 nm for the S reference from trace particle mass at 2–3 mm (T_p 4500–5000 K); in the particle zone it stays at 0.53–0.54 nm.

Prescribed flow, lean only: of the 57 old grid variants rerun (xEnd 6.3–8.7 mm, T_p miss
≤ 40 K, regrowth ≤ 0.1 % in the old grid), **13 meet every lean target** (8.0–8.9 mm,
d_p,max 1.12–1.19 nm, F mean 0.62–0.65). All are
variants of the old structure: pairNeutral, fdH 0.8–0.85, A_OH-FEOH 0.1. The lean-only
problem is solved with the prescribed flow.

## Stoichiometric alone (2026-11-26)

Can S meet all its targets on its own (lean not required)? 25 runs from the compromise set
(`sTune1/2/3.txt`, current mechanism). **Yes, but only just, and not physically:** compromise +
Tolman 0.2 nm, O-uptake heat ×3.4, surface tension ×0.3 gives extinction 11.1 mm, T_p miss
2/16 K, no regrowth, F mean 0.74, d_p,max 1.00 nm.

- O-uptake heat brings T_p into the band (×2.5 → ×3.5: worst miss 90 → 2 K), but hotter
  particles stay smaller (0.96 → 0.91 nm).
- Lower surface tension adds only ~0.02 nm per step (×0.7 → ×0.3): at the measured T_p the
  bulk vapour pressure of the partly metallic particles limits their size, not the Kelvin factor.
- Rates of the oxidation reactions are at the collision cap (probability per collision ~1 at
  3–6 mm), so raising them does nothing.
- The passing heat is 578 × 0.8 × 3.4 ≈ 1570 kJ/mol per O atom, ~3× the thermochemical
  Fe(s) + O(g) → FeO(s) (≈ 521 kJ/mol), and σ ×0.3 is far below iron's.

![S only](figures/earlyParticles_S_only.png)

## What limits one set for all cases

1. **Lean-tuned sets make S and R 150–250 K too cold.**
   - Lean particles are heated mainly by O2 → O. In S and R the O2 is used up early, and H2 is
     plentiful.
   - With pairNeutral (H2 → H2O heat = −(H2O → H2 heat) = +70 kJ/mol), the plentiful H2
     reduction cools the particles.
   - Extinction (S 12–13, R 7–7.5 mm) and regrowth are fine; only T_p fails.
2. **More heat brings S/R T_p into the band but costs particle survival.** The S/R particles are
   partly metallic (O/Fe 0.44–0.78, lean 1.0–1.24). At the measured T_p (1700–1900 K) their Fe
   evaporates: they stay at the 0.55 nm nucleus size, and lean extinguishes too early
   (5.8–6.9 mm).
   - **Lean/S reconciled:** remove the pairNeutral H2 cooling, cut the H2 reduction rate
     (×0.1, keeps the particles more oxidised), move heat from O2 → O (lean-only) to O uptake
     (O → particle, also present in S), and raise the Tolman length 0.14 → 0.23 nm (less
     evaporation, so the lean extinction moves back to ~7.6 mm).
   - **What still misses:** S T_p is still 40–60 K low on average (up to 130–170 K at 4–6 mm),
     and lean extinction is 0.4–1.1 mm early.
3. **Rich: no set gives both T_p in the band and particle growth.**
   - Whenever R T_p is in the band, the particles stay at 0.54–0.65 nm.
   - Tried: rates, heats, Tolman length up to 0.3 nm, surface tension ×0.7 and ×0.5.
     Tolman 0.3 nm and surface tension ×0.7 make lean regrow (12–18 %), and lean never
     extinguishes at ×0.5.
   - The measurement points the other way. In R, the measured gas Fe is ~10× below the model
     (with and without particles), and the measured volume fraction is substantial (0.58 of
     lean). The iron goes into particles in reality, while in the model hot metallic Fe
     nanoparticles evaporate as fast as they form.
4. **Gas-phase Fe is far above the measurement downstream** (no-particle runs, X_Fe model /
   measured):

   | x | L | S | R |
   |---|---|---|---|
   | 5 mm | 4× | 0.4× | 2× |
   | 8–12 mm | 7–8× | 1–3× | 3–5× |
   | 20 mm | 3× | 9× | 11× |

   - OpenFOAM's centre-line Fe (S, R initial-condition profiles, `Y_of_x-<case>500.csv`) is
     the same as ember's up to 20 mm (S 4.47e-4 vs 4.42e-4, R 4.11e-4 vs 3.77e-4). The excess
     is therefore not a 1D effect; it comes from the shared chemistry/inlet, or from how the
     measurement compares.
   - Beyond ~25 mm, OpenFOAM's Fe falls 2–3× below ember's (S, 38 mm: 1.5e-4 vs 4.5e-4).
     That part is 2D (radial transport), and it feeds the build-up at the plane.
   - With particles, ember's S and R gas Fe in the early zone rises 2–4× above the
     no-particle run (R 5 mm: 2.8e-4 vs 0.8e-4), from particle evaporation.
   - The condensation/evaporation balance is driven by this partial pressure, so any
     calibration of T_p and survival is entangled with it.
5. **Volume fraction:**
   - The model peaks at 3.5 mm (lean), against the measured 7 mm.
   - Peak ratios to lean (if the arbitrary units are the same calibration): measured S 3.4,
     R 0.58; lean pass S ~1, R 0.57; compromise S ~1, R 0.2.

## Open questions / possible next steps (not done)

- **Gas Fe:** is the measured Fe (LIF, ppm) on the same footing as the model mole fraction?
  OpenFOAM gives the same Fe, so if the excess is real, the gas phase (FEC5O5 decomposition, Fe oxidation) has to be fixed
  before the particle parameters.
- **Rich survival:** the evaporation of metallic Fe at sub-nm sizes. One option is a
  phase-specific surface tension (Fe vs oxide; currently one σ(T) for iron) or a Kelvin
  treatment for clusters. This is a model change, not a parameter.
- Stoichiometric T_p near 4–6 mm (still 100–170 K low).
- Extra lean (XL) not yet run.
- A further search could refine around the compromise (sdH_O-X 1.5–2, Tolman 0.2–0.25 nm,
  A_H2-H2O 0.1–0.3, dH_H2-H2O 0–35), but it will not fix R.
