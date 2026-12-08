# Fe mechanisms used in ember and OpenFOAM, compared with Nanjaiah 2019 (2026-12-03)

This page lists every gas-phase mechanism used so far in the ember runs and the OpenFOAM
cases. It compares their Fe kinetics with the skeletal scheme of Nanjaiah et al. (2019),
Table 2 (35 reactions, cm, s, mol, K).

**In short:** ember and OpenFOAM have used only **two** Fe kinetics sets, called A and B
below. ember also briefly used the detailed ELTE mechanism. Neither A nor B is exactly the
paper's scheme. A is the closer one: 31 of the 35 rates match.

Method:
- Each mechanism's Fe reactions were matched to Table 2 by reactants and products.
- The paper's A was converted to SI by reaction order. For an overall order o, counting M
  as a reactant, the factor is 10^(−3(o−1)) (cm³/mol → m³/kmol).
- Rates were compared as k_mech / k_paper at 1000, 1500 and 2000 K.
- OpenFOAM `constant/reactions` files were grouped by a checksum of their `reactions`
  section.
- Script: `python/ember/examples/run/mechanisms/compare_mech_vs_Nanjaiah2019.py` (local
  only). It takes `name=file` pairs, each a yaml or an OpenFOAM reactions file.

## The two kinetics sets

| | **A: "corrected" (compact)** | **B: "CombSymp26"** |
|---|---|---|
| Reactions | 79 | 81: A's reactions plus CO2 + Fe → CO + FeO and CO2 + FeO → CO + FeO2 |
| ember yaml | `opt-compact-mech-OF2_OFkinetics_FeTransp.yaml` (current, since 2026-10-16) | `opt-compact-mech-OF2_CombSymp26_FeTransp.yaml`. The old `opt-compact-mech-OF2_OFkinetics.yaml` and `..._OFkinetics_FeTransp.yaml` from before 2026-10-16 (now in the Trash) have **the same kinetics** |
| OpenFOAM cases (identical reaction files) | `~/OpenFOAM/piotr-5.x/run/1D_OF-corrMech/*` (1D burner), `/media/piotr/BEA6-BBCE/SimResults/{500,S500,R500}ppm` (jet rerun, profiles "OFcomp"), `~/OpenFOAM/piotr-5.x/run/corrOF_exhaustOutlet/*` (not run yet) | `CombSymp_26_OF_PCwiek_LIGHT/*`, all 15 jet cases (profiles "OF26") |

The species, thermo and transport of both ember yamls are the same. The H2/O2/CO reactions
are the same in A and B (`caseLog/CASE_LOG.md`, 2026-11-26). Table 2 only covers Fe, so
those reactions are not compared with the paper.

## Deviations from Nanjaiah 2019, Table 2

k_mech / k_paper; "=" means within 3 % at 1000–2000 K.

| # | Reaction | Paper (cm, mol, K) | A (compact) | B (CombSymp26) |
|---|---|---|---|---|
| 2 | 2Fe + M → Fe2 + M | 9.7E20, 0, 0 | = | ×0.048 |
| 3 | Fe2 + M → 2Fe + M | 8.4E23, 0, 17 800 | **×0.001** | **×5.2e-5** |
| 19 | Fe + O2 + M = FeO2 + M | 1.2E18, 0, 554 | = | ×0.27 / 0.21 / 0.15 at 1000 / 1500 / 2000 K |
| 21 | Fe + O2 = FeO + O | 3.1E15, 0, 11 225 | ×1.2 (n = 0.022 instead of 0) | ×0.54 |
| 34 | Fe2O3 + 3 H2 → 2Fe + 3 H2O | 4.3E25, 0, 3020 | **×1e6** | **×1e-9** (off) |
| 35 | Fe2O3 + 3 CO → 2Fe + 3 CO2 | 4.9E22, 0, 1007 | **×1e6** | **×1e-9** (off) |
| other 29 | | | = | = |

Notes:
- **Fe2 stability (#2, #3).** Both sets make Fe2 about 1000× more stable than the paper
  (kf/kr is 1000× the paper's in A and 920× in B). A raised both of B's rates by about 20×
  and kept their ratio. With the thermo of the compact yaml, the paper's #3 gives
  kf/kr ≈ 0.1–0.6 K_c at 1000–2000 K, while A gives 80–600 K_c. The Fe3 and Fe4 pairs,
  which match the paper, are not thermo-consistent either (9–800 K_c), so thermodynamics
  alone does not decide which value is right.
- **Fe2O3 reductions (#34, #35).** Both sets miss the paper's value, in opposite
  directions. Neither yaml sets reaction orders, so Cantera and OpenFOAM apply the
  stoichiometric 4th order, and the paper's A converts with a factor of 1e-9.
  - A used 1e-3, the bimolecular factor. With it, Fe2O3(s) is reduced back to Fe within
    microseconds in H2-rich gas.
  - B used 1e-18, apparently cm → m without mol → kmol, which effectively switches the
    reductions off. Fe2O3(s) then accumulates downstream and becomes the main Fe sink in
    the lean jet cases (`doc/OpenFOAMMechanismComparison.md`).
- **`opt-compact-mech-OF2.yaml`** (git-tracked, not used by any run) is B with #34/#35
  exactly as in the paper and a different #19 (×3.1 / 1.1 / 0.51).

## ELTE

`Iron_elte_Syngas-newTransp.yaml` (46 species, 171 reactions) is a different, detailed
mechanism. It adds the Fe–CO intermediates FeCO…FeC4O4 and Fe_nCO, plus FeH and FeOOH. Most
of the Nanjaiah reactions are missing from it or have other rates. Comparison with A:
`doc/MechanismComparison.md`.

## Which runs used what

| Mechanism | ember runs | OpenFOAM |
|---|---|---|
| **A** | Everything since about 2026-10-16: all particle cases (single_Igor, caseA, jet grid `run/jetGridT_fixedU_2026-11`), `burnerFla*`, `T/TU_*_compact_*`, all Sellmann 2019 DFF/UFF runs | 1D burner (`1D_OF-corrMech`), jet rerun (`SimResults`, OFcomp), `corrOF_exhaustOutlet` |
| **B** | Burner runs up to 2026-10-15 (under the "OFkinetics" filename); 2026-11-26 lean jet-grid test (reverted); 2026-11-30 gas-only `T/TU_*_CS26_OF26` | CombSymp_26 jet cases |
| **ELTE** | First single_Igor runs (Sep/Oct 2026, `run/single_Igor/archive/`); `TU_L500_elte_OF26` | — |

Two pitfalls:
- **One filename, two kinetics sets.** Before about 2026-10-16, `..._OFkinetics_FeTransp.yaml`
  contained kinetics B. Since then it contains kinetics A.
- **Mixed chemistry in the jet particle cases.** Until 2026-12-01 they ran ember with
  kinetics A, but with T and U prescribed from the CombSymp26 OpenFOAM runs (kinetics B,
  "OF26" profiles). Only the OFcomp profiles (L, S) and the coming `corrOF_exhaustOutlet`
  runs have the same chemistry in 1D and 2D.

None of the runs used the Nanjaiah 2019 scheme as published. Doing that would need, in A:
- #3: A = 8.4e20 m³/kmol/s (SI);
- #21: n = 0;
- #34: A = 4.3e16, and #35: A = 4.9e13 (4th order, SI).

These four changes are now available as files (2026-12-03):
- ember: `opt-compact-mech-OF2_Nanjaiah2019_FeTransp.yaml`;
- OpenFOAM: `python/ember/examples/run/mechanisms/OpenFOAM/reactions_Nanjaiah2019` (local
  only), the `corrOF_exhaustOutlet` reactions file with the same four changes.

Both match all 35 reactions of Table 2 within 3.5 %. The other A and Ta values keep the
compact yaml's extra digits, e.g. 6.081e8 for the paper's 6.1E08. Species, thermo and
transport are unchanged, so for OpenFOAM only `constant/reactions` is replaced.

## Fe cluster formation vs Wen et al. 2007

Reference: Wen et al., J. Phys. Chem. C 111 (2007) 5677, Table 2, "growth of iron
clusters", reactions #69–104. Units there: A in mol, cm, s, K; Ea in cal/mol. Most
association reactions have two rows: an unlabelled row and a 1.2 atm row. The unlabelled row
is 2–4× slower, so it is for a lower pressure; the excerpt does not say which. Only Fe–Fe₇
are compared here. The particle channels B(1)/B(2) (#75, 86, 87, 92–104) are left out.

Script: `python/ember/examples/run/mechanisms/compare_clusters_vs_Wen2007.py` (local only).

### ELTE = Wen (pure-Fe clusters)

All 20 Wen reactions among Fe–Fe₇ are in `Iron_elte_Syngas-newTransp.yaml` (#69–74,
76–85, 88–91), all reversible:
- A and n are identical to Wen's, and Ea = Wen's cal/mol value / R to within 0.5 K.
- The unlabelled row is used, without pressure dependence and without M (except for
  Fe + Fe + M, which has no third-body efficiencies).
- The B channels are missing. Fe₇ is therefore a dead end, apart from Fe₇ + CO ⇌ Fe₇CO.
  FE8 is in the species list but in no reaction.
- ELTE's Fe–CO cluster block (FeₙCO, Fe₂C₂O₂, …) is not part of Wen's Table 2.

### Compact (= Nanjaiah 2019) vs Wen

The equilibrium constants of n Fe ⇌ Feₙ (n = 2–7) are identical in the compact and ELTE
yamls at 1000–2000 K, so the difference is in the kinetics only. The compact cluster block
equals Nanjaiah's Table 2, apart from #3 (see above).

Effective rate constants at 3000 Pa (Ar bath, [M] included), compact / Wen, from 1000 to
2000 K:

| Reaction | Growth direction | Reverse direction |
|---|---|---|
| Fe + Fe → Fe₂ | 4.5e4 – 6.4e4 | 74 – 840 |
| Fe + Fe₂ → Fe₃ | 370 – 2100 | 43 – 92 |
| Fe + Fe₃ → Fe₄ | 320 – 5600 | 1.2 – 6.9 |
| Fe + Fe₄ → Fe₅ | 8.7e3 – 1e6 | 8e7 – 2e9 |
| Fe + Fe₅ → Fe₆ | 140 – 1.4e4 | 22 – 47 |
| Fe + Fe₆ → Fe₇ | 27 – 740 | 0.35 – 1.4 |
| Fe₂ + Fe₂ → Fe₄, Fe₂ + Fe₃ → Fe₅, Fe₂ + Fe₄ → Fe₆, Fe₃ + Fe₄ → Fe₇ | 200 – 7.5e5 | missing (irreversible in compact) |
| Fe₃ + Fe₃ → Fe₆ | 0.04 – 5 | missing |
| Fe₂ + Fe₅ → Fe₇ | missing (Wen 8e11 cm³/mol/s at 1500 K) | missing |
| 8 exchange reactions (Fe₂ + Fe₂ → Fe + Fe₃, Fe₂ + Fe₃ → Fe + Fe₄, …) | missing (Wen 3e13 – 1.3e14 cm³/mol/s, about the collision rate) | missing |

What the table shows:
- **Association is much faster in compact.** It runs close to the collision limit, with M
  added to the first steps (Fe + Fe, Fe + Fe₂, Fe + Fe₃). Wen's association rates are far
  into falloff at low pressure, and in Wen clusters grow mainly by the exchange reactions,
  which compact does not have.
- **Compact's reverse rates do not follow the thermo.** The table's growth/reverse ratios
  give kf/kr relative to K_c: about 600 for Fe₂, 9–22 for Fe₃, 270–800 for Fe₄,
  5–300 for Fe₆ and 77–530 for Fe₇. Fe₅ is the exception at 1e-4–5e-4, i.e. strongly
  under-bound. Wen is reversible through the thermo by construction.
- **These are lower bounds** if Wen's unlabelled row is for a pressure above 3000 Pa,
  because Wen's rates would then be lower still at 3000 Pa.

0-D test: fixed T, 3000 Pa, X_Fe = 5e-4 in Ar, Fe atoms only at the start, cluster
reactions only. Share of Fe atoms in Fe₂–Fe₇:

| T | compact, 0.1 ms | compact, 10 ms | Wen, 10 ms | Equilibrium |
|---|---|---|---|---|
| 600 K | 99 % | 100 % | 12 % | 100 % (Fe₇) |
| 800 K | 89 % | 99.6 % | 0.3 % | 99.5 % |
| 1000 K | 6 % | 69 % | 0 % | 8 % |
| ≥ 1200 K | ≈ 0 | ≈ 0 | 0 | 0 |

- Below about 1000 K, compact clusters form about 10⁴× faster than Wen's.
- At 1000 K, compact overshoots equilibrium. Its cluster–cluster steps cannot run backwards,
  and Fe₇ is over-stable.
- Above about 1200 K, neither mechanism has clusters.

**Consequence.** Nanjaiah's cluster block is not a reduction of Wen. It looks like a set of
effective rates; the scheme was presumably optimised for Fe and the large species, not for
the cluster distribution. The 0-D test starts from bare Fe atoms, so it covers only the
pure-iron route.

**Correction (flame test below).** In the flame, the pure-iron route is not the one that
forms the clusters in ELTE. In the no-particle Igor L run, 95–98 % of the Fe entering
Fe₂–Fe₇ at 1–2 mm comes through ELTE's Fe–CO reactions (FeₙCO losing CO, and exchange between
the carbonyl clusters). Only 2–5 % comes from the pure-Fe reactions compared above. ELTE
therefore forms *more* clusters than compact (72 % vs 55 % of the gas Fe at about 3 mm),
not fewer. The Fe–CO block is not in the excerpt of Wen's Table 2 (#69–104). It may be in
the earlier part (#1–68, "thermodecomposition of Fe(CO)₅"), which was not checked.

## Flame test: lean early particles with three mechanisms (2026-12-03)

Case: the jet-grid **lean pass** set (`run/jetGridT_fixedU_2026-11/jet_grid.py`, fdH 0.82,
A_OH-FEOH 0.1, pairNeutral, A_O2-O 2, A_H2O-H2 2, sdH_O2-O 1.3, A_H-OH 0.95). It is Igor L500
with the OpenFOAM T and centre-line flow prescribed, and was fitted with the compact yaml.
Only the gas mechanism changes; each run starts from a no-particle run with its own
mechanism (`run/single_Igor/noParticles/TU_L500_<tag>_OF26`).

- `compact`: `opt-compact-mech-OF2_OFkinetics_FeTransp.yaml`. The rerun reproduces the
  original lean pass exactly.
- `nanjaiah`: `opt-compact-mech-OF2_Nanjaiah2019_FeTransp.yaml`, the compact yaml with
  #3, #21, #34 and #35 as published. All 35 reactions then match Table 2.
- `elteFeT`: `Iron_elte_Syngas_FeTransp.yaml`, ELTE kinetics and thermo with the compact
  Fe-species transport. Raw ELTE's oversized Fe diameters (Fe₇ 18 Å vs 5.08 Å) would also
  change the collision nucleation.

Lean targets (`metrics.py`; gas Fe ratio F against the no-particle run with the same mechanism):

| | extinction [mm] (8–12) | T_p miss mean / max [K] (≤ 25) | regrowth [%] (< 0.1) | F mean (< 0.8) | peak d_p [nm] (≥ 1) | peak f_v at [mm] (measured 7) |
|---|---|---|---|---|---|---|
| compact | 8.3 | 2 / 16 | 0.080 | 0.62 | 1.19 | 3.5 |
| Nanjaiah | 9.0 | 5 / **32** | 0.013 | 0.73 | 1.47 | 4.6 |
| ELTE | **7.9** | 0 / 0 | 0 | 0.65 | 1.30 | 3.8 |

![lean pass, three mechanisms](figures/leanPass_mechanisms.png)

Results:
- **The fit almost holds with either mechanism.** Each misses one target, and only just:
  Nanjaiah's worst T_p miss is 32 K (tolerance 25 K); ELTE's particles are gone at 7.9 mm
  (target 8–12 mm).
- **Nanjaiah:** almost no clusters (at most 6 % of the gas Fe with particles, about 2 %
  without, vs 35 % and 55 % for compact). As expected from #3, Fe₂ is 1000× less stable.
  - Particles still form: 2–3× fewer, with 0.73× the peak mass.
  - They grow larger (1.47 nm) and their mass peaks later (5 vs 4.2 mm), which moves the
    f_v peak and the extinction downstream, slightly towards the measurement.
  - Gas Fe rises earlier (1–3 mm). In the no-particle run FeO has an extra peak at 2.5 mm,
    from the Fe that compact holds in clusters.
- **ELTE:** clusters as in compact or more (through the Fe–CO route above).
  - Particle number and mass are close to compact; d_p 1.30 nm.
  - Gas Fe peaks higher (4.2e-4 vs 3.2e-4 at 7.5 mm).
- **Downstream FeO:** the mechanism changes it by at most 20 %. All three stay 3–5× above
  the measured FeO and 6–10× above the measured Fe beyond 5 mm.
- Scripts (local only): `run/mechanisms/plot_leanPass_mechanisms.py`; `jet_grid.py`
  `mech=compact|nanjaiah|elteFeT`; `metrics.py` is mechanism-aware.
