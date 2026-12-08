# Ember vs OpenFOAM, Igor jet cases: mechanism effect and 1D vs 2D (2026-12-01)

Cases: Igor's burner at 3000 Pa, 500 ppm FEC5O5. Four stoichiometries:
XL (φ = 0.25), L (0.5), S (1.0) and R (1.5). All runs are gas phase only, with
**no particles**, and the temperature is prescribed from OpenFOAM's centre line.
OpenFOAM is the raw 2D axisymmetric output of `CombSymp_26_OF_PCwiek_LIGHT`,
read on the first cell row at the axis (r = 0.2 mm).

Ember variants, two mechanisms × two flow treatments:

| | mechanism | flow |
|---|---|---|
| **OF mech** | `opt-compact-mech-OF2_CombSymp26_FeTransp.yaml`: OpenFOAM's own jet kinetics, with the species, thermo and transport of the compact yaml | either |
| **compact** | `opt-compact-mech-OF2_OFkinetics_FeTransp.yaml`, used by all particle cases | either |
| **fixed T + U** | | OpenFOAM centre-line flow prescribed (`strainProfile`) |
| **fixed T** | | only T prescribed; mass-flux control sets the strain rate |

The two yamls differ in 7 reactions. Each factor below is the OF-mech rate
divided by the compact rate:

| reaction | OF mech / compact |
|---|---|
| 2FE + M → FE2 | ×0.048 |
| FE2 + M → 2FE | ×0.052 |
| FE + O2 + M = FEO2 | ×0.27 / 0.21 / 0.15 at 1000 / 1500 / 2000 K |
| FE + O2 = FEO + O | ×0.46 |
| FE2O3(s) reductions | ×1e-15, i.e. switched off |
| CO2 + FE = CO + FEO | added |
| CO2 + FEO = CO + FEO2 | added |

Third-body efficiencies are the same in both yamls, and OpenFOAM's thermo equals
the yaml thermo (|ΔG| < 0.1 kJ/mol). Run details are in
`python/ember/examples/caseLog/CASE_LOG.md`, entries 2026-11-26 and 2026-11-30.

Unless stated otherwise, numbers are ember/OpenFOAM ratios of mole fractions
on the axis, for the fixed T + U runs. "Plane" means 0.2 mm before the
stagnation plane.

## Summary

1. **The mechanism does not change the flow.** Velocity, strain rate and
   residence time are equal to within 0.2 ms between the two yamls in all four
   cases.
2. **The mechanism decides where the Fe goes.** With OpenFOAM's kinetics,
   FE2O3(s) becomes the main Fe sink downstream in the lean cases, as it is in
   OpenFOAM (80–84 % of the Fe at the plate). The compact yaml keeps much of
   that Fe in FeO2, FeOH and FeO2H2 instead. Gas Fe near the burner and FeO2
   also move to OpenFOAM's values. In the lean cases, H, O and OH downstream
   rise by up to 3×.
3. **With the same mechanism, 1D and 2D agree near the burner but separate
   downstream, for two 2D effects:**
   - **Ar entrainment.** OpenFOAM's outer boundary lets pure Ar flow in, and it
     mixes into the jet. At the plate, 60–68 % of the gas on the OpenFOAM axis
     is entrained Ar. That dilution alone explains the 1.5–3.4× excess of H2O,
     O2, Fe and FE2O3(s) in ember near the plate. Once it is removed, the lean
     cases agree to within about 0.6–1.5 everywhere.
   - **The OpenFOAM axis is leaner than ember's.** Its H/O ratio is 15–25 %
     lower from 5 mm on. This barely matters for the lean cases, but in S it
     moves the axis from rich (ember) to lean (OpenFOAM). It is behind what
     remains in S and R: too much H2 and H in ember, too little O2, and less
     oxidised Fe (FeO, FeOH, FeO2H2, FE2O3(s) at 0.1–0.4).
4. **Prescribing only T is not enough.** The 1D flow then reaches 20–30 mm
   15–25 % sooner than OpenFOAM's, which delays the Fe-oxide conversion along
   x. For species, this effect is smaller than either the mechanism or the
   2D effects.

## 1. Mechanism differences (same flow, ember OF mech vs ember compact)

Figures: `figures/mechOF_vs_compact_<case>500_vs_OF.png`, one per case. In
them, solid lines are the OF mech, dashed the compact one, dotted OpenFOAM;
blue is fixed T + U and orange fixed T.

![L500](figures/mechOF_vs_compact_L500_vs_OF.png)

### Fe budget (share of all Fe atoms on the axis, %)

| | | OpenFOAM | OF mech | compact |
|---|---|---|---|---|
| **FE2O3(s)**, at 20 / 30 mm / plate | L | 34 / 68 / 82 | 26 / 63 / 84 | 0 / 6 / 22 |
| | XL | 25 / 65 / 76 | 20 / 65 / 80 | 1 / 32 / 51 |
| | S | 2 / 15 / 21 | 0 / 1 / 2 | 0 / 0 / 0 |
| | R | 0 | 0 | 0 |
| **FeO2**, at 10 / 20 / 30 mm | L | 6 / 8 / 5 | 5 / 8 / 5 | 17 / 15 / 14 |
| | XL | 21 / 10 / 6 | 16 / 10 / 6 | 41 / 26 / 13 |
| **gas Fe**, at 5 / 10 mm | L | 36 / 69 | 37 / 72 | 28 / 60 |
| | S | 16 / 20 | 15 / 21 | 5 / 16 |
| | R | 22 / 28 | 23 / 30 | 14 / 24 |
| | XL (10 mm only) | 24 | 25 | 13 |

The largest mechanism effects:

- **FE2O3(s)** (lean cases). With the reductions switched off it only
  accumulates. With the compact yaml, FE2O3(s) is reduced back to the gas,
  which ends up at FeO2, FeOH and FeO2H2. As ember/OF ratios at 5–30 mm:
  - OF mech: 0.56–0.97 (L) and 0.68–1.28 (XL).
  - compact: 0.00–0.09 (L) and 0.00–0.56 (XL).
- **FeO2.** The FE + O2 + M rate is 4–7× slower with the OF mech, which
  removes the compact yaml's 1.6–2.9× FeO2 excess.

  | ember/OF X at 5–30 mm | L | XL | S | R |
  |---|---|---|---|---|
  | OF mech | 0.76–1.19 | 0.80–1.32 | 0.32–0.70 | 0.35–0.69 |
  | compact | 1.85–2.90 | 1.61–2.73 | 0.95–1.83 | 1.35–2.16 |

  In S and R the OF mech makes ember too low, but that is the 2D effect of
  section 2.3, not the mechanism.
- **Gas Fe near the burner** (ember/OF at 5 mm). The slower FeO2 formation
  leaves more Fe atoms:

  | | L | S | R | XL |
  |---|---|---|---|---|
  | OF mech | 1.03 | 1.00 | 0.96 | 1.68 |
  | compact | 0.77 | 0.30 | 0.60 | 0.18 |
- **Radicals in the lean cases** (ember OF mech / ember compact, at
  20 / 30 mm / plane):

  | | H | O | OH |
  |---|---|---|---|
  | L | 1.40 / 1.94 / 2.98 | 1.26 / 1.58 / 2.15 | 1.11 / 1.24 / 1.34 |
  | XL | 1.38 / 1.86 / 2.20 | 1.28 / 1.54 / 1.76 | 1.11 / 1.21 / 1.23 |

  S changes by 5–12 %, R by 0–3 %. These radicals move *away* from OpenFOAM
  (L: H at 20/30 mm is 1.78/2.08 times OpenFOAM's, against 1.27/1.07 with the
  compact yaml). The likely cause is that FE2O3(s) locks up the gas-phase Fe
  that catalyses radical recombination. This is not checked with a
  reaction-path analysis.
- **H2 in the lean cases** follows H: at the plane it is 3.26 (L) and 2.36
  (XL) times OpenFOAM's with the OF mech, against 1.74 and 1.55 with the
  compact yaml. O2 and H2O are within a few % between the mechanisms.

## 2. 1D vs 2D with the same mechanism (ember OF mech vs OpenFOAM)

![Ar entrainment and Fe budget](figures/emberVsOpenFOAM_ArEntrainment_FeBudget.png)

### 2.1 Near the burner (≤ 10 mm)

In this region the residual is the leaner OpenFOAM axis of section 2.3, not
dilution.

| ember/OF at 5 mm | L | XL | S | R |
|---|---|---|---|---|
| H2O | 1.14 | 1.36 | 1.51 | 1.17 |
| H | 1.21 | 1.41 | 1.76 | 1.49 |
| gas Fe | 1.03 | 1.68 | 1.00 | 0.96 |
| Fe oxides | 0.85–0.88 | 1.3–1.5 | 0.65–0.76 | 0.5–0.7 |
| FE2O3(s) | 0.72 | 1.28 | 0.89 | 0.48 |

### 2.2 Ar entrainment (the main downstream difference)

The 2D domain's `outlet` patch is `inletOutlet` with `inletValue 0` for every
species. Ar is the `inertSpecie`, so any inflow there is pure Ar at 310 K, and
there is inflow: up to 0.66 m/s inward in R. The gas on that boundary has
x_Ar = 0.93–1.0 in all four cases. This Ar mixes into the jet:

- **On the OpenFOAM axis,** x_Ar rises from about 0.48 at the burner to
  0.79–0.88 at the plate, and the atom ratios H/Ar, O/Ar and Fe/Ar all fall
  to 0.2–0.3 of their 1D values.
- **In ember,** x_Ar and those ratios stay flat.

The share of the OpenFOAM axis gas that is entrained Ar is
e = x_Ar,OF · (1 − (O/Ar)_OF / (O/Ar)_1D). It uses O atoms as the tracer and
assumes that the entrained gas is pure Ar and that mixing is molar:

| e | 5 mm | 10 mm | 20 mm | 30 mm | plane |
|---|---|---|---|---|---|
| L | 0.02 | 0.06 | 0.18 | 0.36 | 0.66 |
| S | 0.01 | 0.03 | 0.19 | 0.41 | 0.63 |
| R | 0.02 | 0.08 | 0.24 | 0.43 | 0.68 |
| XL | 0.00 | 0.02 | 0.15 | 0.37 | 0.60 |

Ember diluted the same way, X·(1 − e), compared with OpenFOAM at the plane.
Each cell is raw ratio → dilution-corrected ratio:

| species | L | XL | S | R |
|---|---|---|---|---|
| H2O | 3.41 → 1.15 | 3.12 → 1.24 | 2.87 → 1.05 | 2.84 → 0.90 |
| O2 | 2.43 → 0.82 | 2.26 → 0.90 | 0.62 → **0.23** | 0.20 → **0.06** |
| H2 | 3.26 → 1.10 | 2.36 → 0.94 | 8.08 → **2.97** | 7.09 → **2.25** |
| H | 3.07 → 1.04 | 2.35 → 0.93 | 7.78 → **2.86** | 3.82 → 1.21 |
| Fe | 2.17 → 0.73 | 1.55 → 0.61 | 3.56 → 1.31 | 2.08 → 0.66 |
| FeO2 | 2.11 → 0.71 | 1.84 → 0.73 | 0.80 → **0.29** | 0.73 → **0.23** |
| FE2O3(s) | 2.39 → 0.81 | 2.37 → 0.94 | 0.19 → **0.07** | 0.37 → **0.12** |

- **Lean cases:** dilution explains the growing downstream disagreement. With
  it removed, all 12 compared species are within 0.52–1.47 of OpenFOAM at
  5–44 mm. The exception is XL at 5 mm, where Fe and the Fe oxides are at
  1.3–1.7 (the near-burner difference of section 2.1).
- **H2O:** in every case it agrees within 0.9–1.25 once diluted, so the
  "H2O keeps falling in OpenFOAM" pattern is entrainment.
- **S and R:** the values in bold remain off after correction.

Whether a pure-Ar surrounding is right depends on the experiment's chamber
gas. If the chamber is filled with exhaust, or the jet is shrouded by
something else, OpenFOAM's downstream dilution is a boundary-condition
artefact. A 1D model cannot represent it either way.

### 2.3 The leaner OpenFOAM axis (residual in S and R)

Local equivalence ratio on the axis, computed from the H and O atoms
(φ = H / 2O, without the O bound in CO, CO2 and FEC5O5):

| φ | inlet | 1 mm | 5 mm | 10 mm | 20 mm | 30 mm | plane |
|---|---|---|---|---|---|---|---|
| L, OpenFOAM | 0.50 | 0.34 | 0.38 | 0.43 | 0.44 | 0.44 | 0.46 |
| L, ember | | 0.36 | 0.42 | 0.48 | 0.52 | 0.53 | 0.54 |
| S, OpenFOAM | 1.00 | 0.78 | 0.67 | 0.68 | 0.81 | 0.86 | 0.91 |
| S, ember | | 0.84 | 0.81 | 0.91 | **1.07** | **1.11** | **1.14** |
| R, OpenFOAM | 1.50 | 1.17 | 1.12 | 1.19 | 1.20 | 1.19 | 1.23 |
| R, ember | | 1.27 | 1.33 | 1.49 | 1.54 | 1.55 | 1.56 |
| XL, OpenFOAM | 0.25 | 0.21 | 0.17 | 0.17 | 0.22 | 0.22 | 0.23 |
| XL, ember | | 0.22 | 0.19 | 0.21 | 0.28 | 0.29 | 0.30 |

How the two compare:

- **From 5 mm on,** OpenFOAM's φ is 15–25 % below ember's. The gap is already
  there before entrained Ar reaches the axis (e ≤ 0.08 at 10 mm).
- **Both codes** are H-depleted near the inlet (H2 diffuses upstream).
  Downstream, ember rises slightly *above* the inlet φ, whereas OpenFOAM
  stays below it.

The most likely cause is preferential radial diffusion of H2 and H out of the
jet core. H/Ar falls faster than O/Ar on the OpenFOAM axis: at the plane,
H/Ar is 0.16–0.23 of the 1D value against 0.19–0.29 for O/Ar. A 1D model
cannot represent this, because it has no radial gradients.

Consequences:

- **S:** OpenFOAM's axis is lean (φ 0.67–0.91) while ember's is rich
  (1.07–1.14) beyond 15 mm. Ember therefore burns its O2 out (0.23–0.37 of
  OpenFOAM after dilution correction) and keeps excess H2 and H (×2–3). Fe
  stays as Fe atoms in ember (88–93 % of the Fe) rather than being oxidised;
  in OpenFOAM 15–21 % ends up in FE2O3(s) and 9–16 % in FeOH.
- **R:** both are rich, but OpenFOAM is less so (1.2 against 1.55). The result
  is the same pattern on a smaller scale: O2, O, OH and the Fe oxides are low
  in ember, H2 high.
- **L and XL:** both are lean with O2 in excess, so a lower φ changes little.

## 3. Fixed T only vs fixed T + U

| residence time from the burner [ms] | to 20 mm | to 30 mm |
|---|---|---|
| L, OpenFOAM | 8.8 | 15.8 |
| L, ember fixed T + U | 8.9 | 15.9 |
| L, ember fixed T only | 7.5 | 11.9 |
| S, OpenFOAM | 12.3 | 22.4 |
| S, ember fixed T + U | 12.4 | 22.5 |
| S, ember fixed T only | 10.6 | 17.2 |

With T + U prescribed, residence times match OpenFOAM to within 0.1 ms up to
30 mm in all four cases. R and XL behave like L and S. With fixed T only, the
1D strained flow is 15–25 % faster at 20–30 mm, so the oxidation sequence is
pushed downstream along x. For example, L FE2O3(s) at 20 mm is 0.72 of
OpenFOAM with fixed T + U and 0.48 with fixed T only. In the fixed-T-only
runs, mass-flux control settles at:

| | L | S | R | XL |
|---|---|---|---|---|
| a [1/s] | 104.6 | 102.7 | 91.7 | 89.9 |

## Caveats

- **Convergence.** At 0.15 s every species changes by less than 0.1 % over the
  last 50 ms, except trace FE2O3(s): 6 % (R fixed T only), 1 % (R fixed T + U)
  and 0.3 % (S fixed T + U), decaying about 5× per 25 ms. R's FE2O3(s) is
  about 0 anyway.
- **Missing run.** R has no compact fixed-T-only run, because Cantera's
  ImpingingJet does not converge for R. R's OF-mech fixed-T run was started
  from its fixed T + U solution.
- **Assumptions behind e.** The entrainment estimate assumes pure-Ar
  entrainment and molar mixing, and uses O as the tracer. Using Fe/Ar gives
  similar values; using H/Ar gives larger ones, because of section 2.3.

## Reproduction

All of these files are local only, not in git. Run each script from
`python/ember/examples` with the ember-build python.

| file in `run/single_Igor/` | what it is |
|---|---|
| `noParticles/{T,TU}_<case>500_CS26_OF26` | OF-mech runs (fixed T / fixed T + U) |
| `noParticles/{T,TU}_<case>500_compact_OF26` | compact runs |
| `noParticles/TU_{L,S}500_compact_OFcomp` | compact runs on the T, U of the OpenFOAM compact rerun |
| `analysis/OF_vs_ember/compare_mech_vs_OF.py` | per-case figures and ratio tables |
| `analysis/OF_vs_ember/compare_mech_split.py` | the same, one figure per mechanism |
| `analysis/OF_vs_ember/ar_entrainment_vs_OF.py` | entrainment, dilution-corrected ratios, the summary figure |
| `analysis/OF_vs_ember/phi_axis_vs_OF.py` | axis φ |
| `analysis/OF_vs_ember/fe_budget_vs_OF.py` | element ratios and Fe budget |
| `analysis/OF_vs_ember/of_raw.py` | OpenFOAM centre-line reader |
