# Compact vs detailed (ELTE) iron mechanism: gas phase and what it means for particles (2026-11-25)

Case: `single_Igor_impingingJet_fixedT_fixedU.py L [mechanism.yaml]`, lean L500 (400/400/600 sccm
H2/O2/Ar + 500 ppm FEC5O5, 3000 Pa), OpenFOAM temperature and centre-line flow prescribed,
stagnation plane at 44.95 mm, **no particles**. Mechanisms:

- compact `opt-compact-mech-OF2_OFkinetics_FeTransp.yaml` (30 species, 79 reactions; the OpenFOAM
  kinetics of an earlier OpenFOAM case, used by all particle cases so far; the OpenFOAM jet cases,
  CombSymp_26, use 81 reactions with five different Fe rates, see `caseLog/CASE_LOG.md`, 2026-11-26);
- detailed `Iron_elte_Syngas-newTransp.yaml` (46 species, 171 reactions; adds the Fe–CO
  intermediates FeCO…FeC4O4 and Fe_nCO, plus FeH, FeOOH and He). It contains every species the
  particle cases use.

Runs: `run/single_Igor/noParticles/TU_L500_compact_OF26` and
`run/single_Igor/noParticles/TU_L500_elte_OF26` (local only). Details: `python/ember/examples/caseLog/CASE_LOG.md`.

![compact vs ELTE](figures/gasMechanism_compact_vs_elte_L500.png)

## Gas phase

- **Flow:** identical (u within 0.002 m/s, inlet mass flux within 0.1 %).
- **Main species:** close up to 10 mm (O2 ≤ 1 %, H2O ≤ 3 %, H2 ≤ 4 %). Downstream O2 is identical,
  H2O 1–2 % lower with ELTE, H2 25–110 % higher (but small: 0.016 → 0.003). The mechanism does
  not explain the H2O/O2 difference to OpenFOAM beyond 10–15 mm (that is radial dilution in 2D).
- **Radicals:** 4–13 % higher with ELTE up to 10 mm; downstream the difference grows:

  | ELTE vs compact | 20 mm | 30 mm | 44 mm |
  |---|---|---|---|
  | H  | +44 % | +117 % | +265 % |
  | O  | +29 % | +70 %  | +149 % |
  | OH | +12 % | +28 %  | +43 %  |

  Compact is closer to OpenFOAM for the radicals, but OpenFOAM runs the compact kinetics, so this
  is not an independent check.
- **Iron** (share of all Fe atoms):

  | | compact | ELTE |
  |---|---|---|
  | FEC5O5 left at 2 mm | baseline | −96 % (decomposes faster) |
  | Fe_n clusters (n ≥ 2) at 2–5 mm | 46–52 % | 68–72 % |
  | Fe atom peak (X) | 3.3e-4 | 4.1e-4 (= OpenFOAM) |
  | FeO2 | baseline | ~50× lower everywhere |
  | FE2O3(s) at 20 / 30 / 44 mm | 0.5 / 6 / 22 % | 31 / 73 / 90 % |

  Downstream, compact keeps the iron in gas-phase oxides/hydroxides (FE2OOOH/FE2OO2H2 39 % at the
  wall, FeO2H2, FeO2, FeOH); ELTE moves nearly all of it into the FE2O3(s) pseudo-species
  (via FE2OOOH + OH), a sink that does not react back to gas-phase oxides. Fewer gas-phase Fe
  oxides/hydroxides catalyse radical recombination, hence the higher H/O/OH.

## Implications for the particle models

What each population takes from the gas:

- **Early** (`single_Igor_impingingJet_fixedT_particlesEnergy.py`, jetGrid base): collision
  nucleation FE…FE7 with i + j ≥ 8; condensation of FE…FE7 and FEO; surface reactions with O2, O,
  H2O, H2, H, OH (OH → FEOH removes Fe).
- **Late** (`single_Igor_impingingJet_fixedT_particles_late.py`, bimodal): FE2O3(s) is the only
  precursor (conversion at 1e5 1/s, "every molecule a monomer", plus condensation on the aggregates).

### Early particles: moderate changes, mostly in the cluster region

ELTE / compact, gas only (nucleation estimate: hard-sphere free-molecular, d ∝ i^1/3, m ∝ i):

| x [mm] | 1 | 2 | 3 | 5 | 8 | 10 | 15 | 20 |
|---|---|---|---|---|---|---|---|---|
| nucleation estimate | 0.19 | 2.0 | 1.4 | 1.1 | 0.77 | 0.10 | ~0 | ~0 |
| condensable Fe (FE…FE7 + FEO) | 0.55 | 1.5 | 1.3 | 1.2 | 1.3 | 1.3 | 1.2 | 1.1 |
| H / O | 1.1 | 1.1 | 1.1 | 1.1 | 1.1 | 1.1 | 1.2 | 1.4 / 1.3 |

- **Nucleation:** about the same in total (×1.07 over the domain), but for different reasons.
  ELTE starts it slightly later (FEC5O5 breaks up faster, but clusters build up after 1 mm) and
  ends it more sharply after 8 mm. The cluster distributions differ: compact puts almost all
  cluster iron in FE7 (FE5 ~1e-9); ELTE has FE3–FE6 at ~1e-5, so many more pairs reach i + j ≥ 8.
  The initial particle number should not change much.
- **Growth and extinction:** 20–30 % more condensable iron between 2 and 20 mm → more
  condensation; evaporation in the model does not depend on the gas iron, so net loss is slower.
  Expect extinction further downstream and more survivors. These are the directions in which the
  OpenFOAM flow already moved the jetGridT candidates out of tolerance (extinction 9.0–9.8 mm,
  regrowth 0.2–5 %), so ELTE would probably make the misses worse.
- **Regrowth after extinction pulls both ways:** almost no nucleation tail beyond 10 mm (fewer new
  nuclei) but more iron condensing onto survivors. The sign needs a run.
- **Surface reactions:** before extinction (< 10 mm) H, O, OH are only ~10 % higher; the large
  radical differences (H ×2–4) come after the early particles are gone and would matter only for
  regrown particles.
- **FeO2 ~50× lower:** not a model input, no direct effect.

### Late particles: a large change

- **Precursor amount:** FE2O3(s) at the wall holds 90 % of the iron with ELTE vs 22 % with compact
  (×4.3). With compact, 39 % sits in FE2OOOH/FE2OO2H2, one + OH step from FE2O3(s) but not counted
  as precursors. With fast conversion the late particle mass follows the FE2O3(s) production:
  expect ~4× more late particle mass.
- **Earlier formation:** FE2O3(s) reaches 10 % of its wall value at 17 mm (7.5 ms residence time)
  vs 27 mm (13.6 ms); near 10 mm it is 100–200× higher. The late population forms ~6 ms earlier,
  closer to the early-particle extinction zone, where the two populations could compete for the gas.
- **Larger aggregates:** coagulation ∝ N², so 4× more monomers plus ~6 ms more time give fewer,
  much larger mode-2 aggregates (the Fuchs kernel softens this somewhat at larger sizes).
- **Little gas-phase iron left downstream:** FeOH, FeO2H2, FeO2 are 2–3× lower at the wall;
  almost all the iron ends in the late particles.

## Caveats

- The particle cases were set up and tuned with the compact mechanism: jetGrid surface-reaction
  heats and rate multipliers, the nucleation threshold i + j ≥ 8, the late conversion rate.
  Switching mechanism needs a re-check, not only a rerun.
- OpenFOAM uses the compact kinetics, so comparisons with OpenFOAM favour it; that does not make it
  more correct (ELTE matches the OpenFOAM Fe peak better, compact the radicals).
- Gas-only and lean only; with particles present, their uptake of iron changes these fields.
- Not yet run: the early case with the best jetGridT candidate (R2) and the late case with ELTE —
  the two runs that would settle these expectations.
