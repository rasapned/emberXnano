# Physics & numerics changelog

One entry per implementation commit, newest first, written by the `physics-changelog` skill
(`.claude/skills/physics-changelog/SKILL.md`). The full current model is in
[`PhysicsAndNumerics.md`](PhysicsAndNumerics.md). Commits up to `5837ad2` (2026-10-13) are
summarised in its §7.

## 2026-12-08 — feat: prescribed T/U profiles for burner-stabilised flames (staged)

**Area:** BC: burner (`InletFlux`) | I/O (config)

**What changed (physics):** the prescribed temperature and radial strain of the impinging jet
(§5.5–5.6 of `PhysicsAndNumerics.md`) are now available to a premixed burner-stabilised flame,
to impose a 2D centre line (heat loss, buoyancy, flow divergence) on the 1D flame. Same
operator treatment as for the jet; only the continuity BC differs.

**Equations:** $T = T^*(x)$, $U = U^*(x)$ interpolated each step, $\partial_t T = \partial_t U
\equiv 0$. Continuity integrated forward from the burner face with the inlet flux $V_0$
fixed (from the initial $V$):

$$
V(x) = V_0 - \int_0^x \beta\,\rho\,U^*\,dx',\qquad \beta = 2\ (\text{disc}),\ 1\ (\text{planar})
$$

so a centre-line mass flux $m^*(x)$ is reproduced with $U^* = -(dm^*/dx)/(\beta\rho)$ and
$m^*(0) = V_0$ (jet: $m^*(L) = 0$, integrated from the wall).

**Discretisation / numerics:** no new terms. The grid extents are frozen whenever $T$ or $U$
is prescribed (`regridUnstrained`/`regrid` skipped; interior adaptation still runs), since
the profiles are given on a fixed domain and $a = 0$ would otherwise size the domain from the
heat release.

**Conservation & units:** unchanged; $x$ in m, $T$ in K, $U$ in 1/s.

**Code:** `flameSolver.cpp::finishStep` (extent freeze); `_ember.pyx` maps either
`ImpingingJet.temperatureProfile/strainProfile` or `PrescribedProfiles(temperature, strain)`
to `fixedTemperature`/`fixedStrain`; validation in `input.py::Config.validate` (premixed,
`unburnedLeft`, `continuityBC='fixedLeft'`, `fixedLeftLocation`, no twin/cylindrical/
PositionControl; not both profile options; not with `massFlux`).

**Verification:** `test_config.test_validate_prescribed_profiles`. Cases
`Sellmann2019_UFF_flameA_fixedU.py` (and its `fixedT` variant) run; no quantitative check
recorded here.

**Limits / open points:** $V$ follows ember's own $\rho$, so with $T$ not prescribed (or a
composition different from the 2D source) $\rho u \neq m^*$. The jet case freezes the extents
independently of this change (as before).

## 2026-11-23 — feat: optional Tolman length in the Kelvin factors (staged)

**Area:** particles: evaporation, nucleation (Kelvin limit)

**What changed (physics):** the Kelvin factor used the flat-surface $\sigma(T)$ also for
0.5–2 nm particles (5–100 Fe atoms). Optionally, $\sigma$ now depends on size through a Tolman
length $\delta$, as fitted to MD free energies of Fe$_2$–Fe$_{100}$ by Khrabry et al., Aerosol
Sci. Technol. 59 (2025) 743 ($\delta \approx 0.14$ nm for Fe). Default $\delta = 0$ (unchanged).

**Equations:** with $\sigma(d) = \sigma(T)/(1+4\delta/d)$ the surface energy $\sigma(d)\pi d^2$
gives, per added molecule of volume $v_m$, the Kelvin exponent

$$
K = \frac{4\sigma v_m}{d\,k_BT}\;\Phi_T(d),\qquad \Phi_T = \frac{d\,(d+6\delta)}{(d+4\delta)^2}
$$

used in evaporation ($d = \tilde d_p = \max(d_p, d_{min})$, $T = T_p$) and in the nucleation
Kelvin limit $p_{eq} = p_{sat,1}e^{K}$ ($d = d_n$, gas $T$). Old form: $\Phi_T = 1$. Note that
$\Phi_T \neq 1/(1+4\delta/d)$: the latter would insert $\sigma(d)$ into the flat-surface formula
without the $d\sigma/dV$ term.

**Discretisation / numerics:** production operator, per point; `kelvinTolmanFactor` multiplies
the exponent. $\delta = 0$ gives $\Phi_T = d^2/d^2 = 1$ exactly (bit-identical results).

**Conservation & units:** unchanged; $\delta$ in m.

**Code:** `particleUtils.cpp::kelvinTolmanFactor`, `nucleusEquilibriumPressure`;
`sourceSystem.cpp::computeCondensationRates`; `Particles.tolmanLength`.

**Verification:** `ParticleUtils.KelvinTolmanFactor` (gtest): $\Phi_T$ equals $d(\sigma A)/dV$
by central difference to 1e-6; build and test suites pass (pre-existing failure
`DiffusionSystemTest.CylindricalCoordinates`). At 1700 K, $\delta$ = 0.14 nm: $\Phi_T$ = 0.60 /
0.76 / 0.87 at $d$ = 0.5 / 1 / 2 nm. Energy jet, capped candidates with 0.14 nm (vs 0):
particles gone at 14.3 / 14.0 mm (7.7 / 8.0) in (b) / (c′), $d_{p,max}$ 2.0 / 2.5 nm (1.2),
particle mass regrowing towards the wall to 5 / 9 % of the peak; (a) not steady at 185 ms,
particles never vanish (regrow to 80 % of the peak at the wall); reference: particles stay at
$d_{min}$, $T_p - T$ 902 K (596 K) from the reduced evaporative cooling. Gas Fe peak 3.4 → 2.5 ×10⁻⁴.

**Limits / open points:** constant $\delta$ (the paper's $\delta$ falls from 0.155 to 0.12 nm
between 1300 and 2000 K); the paper's effective $\sigma(T)$ is not adopted (it is consistent with
its MD vapour pressure, not with the NASA thermo used here); Fe values used for all phases (no
FeO data); magic-number oscillations and dimers/trimers not captured. CNT branch unchanged.

## 2026-11-23 — fix: evaporation kernel at the particle temperature (staged)

**Area:** particles: evaporation (reversible condensation)

**What changed (physics):** the evaporation term reused the condensation kernel, whose mean
relative speed is at the gas $T$, while the saturation concentration is at $T_p$. The emission
of a particle therefore depended on the surrounding gas temperature. The kernel speed of the
evaporation term is now evaluated at $T_p$ (Hertz–Knudsen: the particle emits at its own
temperature). Condensation is unchanged (molecules arrive from the gas at $T$).

**Equations:** per condensing species $k$ with matching phase $i$ [kmol m⁻³ s⁻¹]

$$
R_k = n_p\Big[\beta_{kp}(T)\,c_k - \beta_{kp}(T_p)\,a_i\,c_{sat,k}(T_p)\,e^{K}\Big],\qquad
\beta_{kp}(\Theta) = \tfrac{\pi}{4}(d_p+d_k)^2\sqrt{\frac{8k_B\Theta}{\pi\mu_{kp}}}
$$

with $K = 4\sigma v_{m,k}/(d_pk_BT_p)$, $c_{sat,k} = p_{sat,k}(T_p)/(R_uT_p)$. Old form:
$\beta_{kp}(T)$ in both terms, i.e. evaporation lower by $\sqrt{T/T_p}$. Per unit area the new
evaporation flux is $p_{sat}e^K/\sqrt{2\pi\mu_{kp}k_BT_p}$, the Hertz–Knudsen flux with unit
coefficient, on the hard-sphere area $\pi(d_p+d_k)^2$ and with the reduced mass.

**Discretisation / numerics:** production operator, per grid point; implemented as
$\beta_{kp}(T_p) = \beta_{kp}(T)\sqrt{T_p/T}$. No new option.

**Conservation & units:** unchanged; mass exact (the same $R^{ev}_k$ enters $Y_k$, $M_M$, $M_O$),
evaporated molecules carry $h_k(T_p)$ out of $H$. Net exchange now vanishes at
$p_k/\sqrt{T} = a_i p_{sat,k}(T_p)e^K/\sqrt{T_p}$ (Hertz–Knudsen), before at $p_k/T = a_ip_{sat,k}(T_p)e^K/T_p$.

**Code:** `sourceSystem.cpp::computeCondensationRates`; `Particles(evaporation=True)`.

**Verification:** build and test suites pass (pre-existing failure
`DiffusionSystemTest.CylindricalCoordinates` unrelated). Without particle energy $T_p \equiv T$
is assigned exactly, so $\sqrt{T_p/T} = 1$ and results are bit-identical. Energy jet,
capped candidates (a), (b), (c′) (`jet_grid.py`, 3000 Pa, $T_p - T \approx 500$–600 K):
$T_p - T$ at 2–8 mm −4 to −11 K, particles gone 0.6–0.7 mm earlier (8.6 → 7.9, 8.3 → 7.7,
8.6 → 8.0 mm), $d_{p,max}$ −0.02 to −0.03 nm.

**Limits / open points:** affects steady state as well as transients, only with
`energy=True`. Evaporation/condensation coefficients stay 1; the bimodal model has no evaporation.

## 2026-11-20 — feat: prescribed radial strain profile for the impinging jet (staged)

**Area:** BC / config: impinging jet, tangential momentum

**What changed (physics):** with `ImpingingJet(strainProfile=(x, U))` the tangential momentum
equation is not solved. $U(x)$ is imposed, and $V$ follows from continuity. This lets ember reproduce
an axial mass-flux profile taken from another model, for example the centre line of a 2D
simulation with buoyancy and free radial spreading. The 1D similarity flow with a single
pressure curvature $\Lambda$ cannot produce those. It is the momentum counterpart of
`temperatureProfile` (§5.5).

**Equations:** the momentum equation (§3) is replaced by
$U(x,t) = U^*(x)$ [1/s] (linear interpolation onto the grid each step) with $\partial U/\partial t \equiv 0$.
The strain rate $a$ and $\Lambda$ no longer enter. Continuity is unchanged and integrated from the wall:

$$
(rV)_{j-1} = (rV)_j + h_{j-1}\, r_{j-\frac12}\big(\dot\rho + \beta\rho U^*\big)_{j-1},\qquad (rV)_{J}=0
$$

To reproduce a target mass flux $m^*(x)=\rho u$ [kg m⁻² s⁻¹] with $m^*(L)=0$, use
$U^* = -(dm^*/dx)/(\beta\rho)$. Then $V = m^*$ at steady state, provided ember's
$\rho = pW/(R_uT)$ equals the $\rho$ used to build $U^*$.

**Discretisation / numerics:** $U$ is reset in `setupStep` after the wall/inlet BC, so the
profile overrides plug flow ($U_0 = 0$) and the wall no-slip condition. It is held in every
operator:
- convection (UTW): $\dot U = 0$;
- momentum diffusion: $B = 0$;
- production (CVODE and QSS): $\dot U = 0$;
- `finishStep`: the $\dot U$ rows of `ddtConv/Diff/Prod` are zeroed, so they don't feed the split constants.

**Conservation & units:** mass is conserved as before. The inlet mass flux $V_0$ is an output. Not to be combined
with `massFlux` (its controller acts on $a$, now unused); `Config.validate` reports it.

**Code:** `flameSolver.cpp::setupStep`, `::prepareIntegrators`, `::finishStep`;
`ConvectionSystemUTW::f` (`fixedStrain`); `SourceSystemCVODE::f`, `SourceSystemQSS::odefun`.
Options: `ImpingingJet.strainProfile`; C++ `ConfigOptions.fixedStrain`, `Ufixed_x`, `Ufixed_U`.

**Verification:**
- *Tests:* `scons test` gives 27/28 C++ tests and 15/15 Python tests. The failing
  `DiffusionSystemTest.CylindricalCoordinates` doesn't touch the changed code.
- *Sellmann et al. (2019) flame A, DFF:* `Sellmann2019_DFF_flameA.py`, with T and $U^*$ from the
  paper's centre line. Ember's $u$ matches the paper's markers within 1 % up to 40 mm, and the
  residence time within ~3 %. Before, with the strained jet, the peak velocity was 3.5 vs 2.65 m/s.
- *Run time:* 0.2 s in 475 s.

**Limits / open points:**
- The match of $V$ relies on ember's $\rho$; composition drift against the source of $U^*$
  enters directly.
- Kinks or steps in $U^*$ make the grid refine hard. With raw digitised data, the diffusion step
  fell ~4× on 0.56 µm cells in hot gas, so smooth $U^*$ first.
- The option is only wired for `ImpingingJet` (wall continuity).

## 2026-11-19 — feat: independent particle populations, monomer-conversion nucleation, bimodal model (staged)

**Area:** particles: populations, nucleation, coagulation, sintering, condensation

**What changed (physics):** several independent populations, one moment block each, coupled
only through the gas. Nucleating species may contain O. A new "every precursor molecule is a
particle" channel. A bimodal population model (Jeong & Choi 2003, as in Sellmann et al. 2019):
fixed-size nuclei (mode 1) and fractal aggregates (mode 2), with Fuchs coagulation, sintering
and condensation. Single-mode results are unchanged.

**Equations:** monomer conversion of species $k$ at rate constant $k_c$ [1/s]:
$J = k_c c_k$ [kmol m⁻³ s⁻¹], with $\dot N = J/\rho$, $\dot M_M = J(W_k-\nu_OW_O)/\rho$,
$\dot M_O = J\nu_OW_O/\rho$ and $\dot Y_k = -JW_k/\rho$. For oxide collision nuclei the event
mass splits the same way. Bimodal rows: $N_1, N_2$ [kmol/kg], $M_2$ [kg/kg], $A_2$ [m²/kg]. The
nucleus mass $m_1$ is fixed and $d_1 = (6m_1/\pi\rho_p)^{1/3}$. With $n_i = N_i\rho N_A$ and
$r = \max(m_2/m_1, 2)$:

$$
\dot n_1 = J_n - \tfrac12\beta_{11}n_1^2\tfrac{r}{r-1} - \beta_{12}n_1n_2,\quad
\dot n_2 = \tfrac12\beta_{11}n_1^2\tfrac{1}{r-1} - \tfrac12\beta_{22}n_2^2,\quad
\dot{(\rho M_2)} = S\,m_1 + \textstyle\sum_k W_kR_k,
$$

$$
\dot{(\rho A_2)} = S\,\pi d_1^2 - \rho\frac{A_2-A_s}{\tau} + \sum_k\frac{4W_kR_k}{d_{pp}\rho_p},\quad
S = \tfrac12\beta_{11}n_1^2\tfrac{r}{r-1}+\beta_{12}n_1n_2,\quad
\tau = A\,T d_{pp}^4 e^{T_a/T}
$$

Here $J_n$ = nucleated mass / $m_1$. $\beta_{ij}$ is the Fuchs kernel (Seinfeld) at collision
diameters $d_c = d_{pp}n_p^{1/D_f}$, with $d_{pp} = 6v/a$ and $n_p = a^3/(36\pi v^2)$. $R_k$ is
the hard-sphere rate of §4.4(e) at $d_c$. $A_s$ is the area of the volume-equivalent spheres.

**Discretisation / numerics:** the sources live in the production operator (CVODE BDF).
Tolerances are set per row (`momentAbsTolScale`: H ×1e7, A₂ × $6/(\rho_pd_1)$). Diffusivity is
set per row: N₁ at $d_1$, mode 2 at $d_c$ (Kruis).

**Conservation & units:** gas + particle mass is conserved exactly by every source. All units
are kmol-based ($N_A$ = 6.022e26).

**Code:** `sourceSystem.cpp::computeParticleSources`, `::computeBimodalRates`;
`particleUtils.cpp::fuchsCoagulationKernel`, `aggregateGeometry`, `bimodalCoagulation`,
`bimodalAggregate`, `fractalCollisionDiameter`. Options: `Particles(name, model,
fractalDimension, sintering, primaryDiameter)`, `NucleationChannel(conversionSpecies,
conversionRate)`.

**Verification:**
- The two single-population cases are bit-identical to the previous code.
- 8 gtest unit tests: Fuchs limits, aggregate geometry, number/volume conservation, constant
  kernel.
- Jet candidate (a) with an added late Fe₂O₃ population: extinction moves 8.57 → 8.29 mm and the
  metrics by under 2 %. An empty late population changes nothing (8.57 mm).

**Limits / open points:**
- Sintering acts from both sides ($A_2 < A_s$ is pushed back up). The one-sided form of the
  paper ran away under balanced splitting.
- Mode 2 counts as empty below 1 aggregate/m³, and its area is bounded between that of the
  sphere and that of the unsintered monomers.
- Mode-1 particles do not grow by condensation.
- With no wall deposition, late mass piles up at the jet wall (3× the gas Fe at x = 0).
- The paper gives no τ.

## 2026-11-17 — feat: optional collision-rate cap on surface reactions (staged)

**Area:** particles: surface reactions

**What changed (physics):** with `Particles.surfaceCollisionLimit = True` the surface rate
coefficient is capped at the gas–particle collision rate, so a reaction cannot happen more than
once per collision of the reactant with an available site. The collision rate is the hard-sphere
kernel already used for condensation, at the gas temperature. Off by default (old rate unchanged).

**Equations:** per unit particle area, $k_r$ [m/s]:

$$
R_r = \min\!\Big(A_r e^{-T_{a,r}/T_p},\;k_{coll}\Big)\,\theta_r\,(\pi d_p^2 n_p)\,c_{k_r},\qquad
k_{coll} = \frac14\Big(1+\frac{d_k}{d_p}\Big)^2\sqrt{\frac{8k_BT}{\pi\mu_{kp}}}
$$

$d_k$ = reactant collision diameter [m] (mechanism transport data), $\mu_{kp} = m_k m_p/(m_k+m_p)$
[kg], $m_k = W_k/N_A$, $m_p = (M_M + \max(M_O,0))/(N N_A)$ [kg], $T$ gas, $T_p$ particle
temperature [K]. $k_{coll}\,\pi d_p^2 n_p c_k$ equals the condensation rate $R_k$ of §4.4e.
Old form: $R_r = A_r e^{-T_{a,r}/T_p}\theta_r(\pi d_p^2 n_p)c_{k_r}$.

**Discretisation / numerics:** production operator, per grid point; below $d_{min}$ the cap is
evaluated with the floored $d_p = d_{min}$ and $m_p$ scaled by $(d_p/d_{min})^3$, consistent with
`floorParticleSize`. Steady solution affected where the cap is active.

**Conservation & units:** unchanged ($R_r$ still enters gas and moments with the same
$W$-weighted terms); units checked: $k_{coll}$ [m/s], kmol-based $N_A$ in $m_k$, $m_p$.

**Code:** `sourceSystem.cpp::computeSurfaceReactionRates`; `Particles.surfaceCollisionLimit`
(`input.py`), `ConfigOptions::surfCollisionLimit`, `surfDiameter` (from
`_speciesCollisionProperties` in `_ember.pyx`).

**Verification:** jet grid, impinging-jet energy case: cap off reproduces the uncapped reference
exactly; with the cap the raw demand $A e^{-T_a/T_p}/k_{coll}$ exceeds 1 for O→p over ~58 % of
the particle zone without changing the metrics (ΔT ≤ 3 K, extinction ≤ 0.1 mm), and for the
×2.5/×3 O2/H2O boosts over 80–96 %, which removes their effect (extinction 8.6 → 6.7 mm).

**Limits / open points:** the cap uses the site fraction $\theta_r$ as the available-site
probability and $T_{gas}$ for the collision rate (molecules arrive from the gas); the Arrhenius
factor stays at $T_p$. No smooth transition (hard min), so $\partial R/\partial A$ jumps to 0.

## 2026-11-17 — feat: floor for the moments termination check (staged)

**Area:** numerics: termination

**What changed (numerics):** the `'moments'` termination measure can leave out grid points where
a moment is below a fraction `momentsFloor` of its peak. At an evaporation front the moments are
near zero and flicker by ±0.1–0.3 % of the peak from step to step, which kept the RMS rate above
`momentsTol` although the profiles were steady.

**Equations:** with $\phi_m$ moment $m$ (per kg gas), $\dot\phi_m = $ sum of the operator rates
(diffusion, convection, production, cross) and $f$ = `momentsFloor` [-]:

$$
\max_m \frac{1}{\max_j|\phi_{m,j}|}\sqrt{\frac{1}{N_{pts}}\sum_{j:\,\phi_{m,j}\ \ge\ f\max_j|\phi_{m,j}|}\dot\phi_{m,j}^2}
\;<\;\texttt{momentsTol}\ [1/s]
$$

$N_{pts}$ stays the total number of points. $f = 0$ (default) gives the old measure except at
points with $\phi_{m,j} < 0$, which are now also left out.

**Discretisation / numerics:** evaluated in `checkTerminationCondition` after each step from
`ddtDiff + ddtConv + ddtProd + ddtCross`; affects only when the run stops, not the solution.

**Conservation & units:** none affected.

**Code:** `flameSolver.cpp::checkTerminationCondition`; `TerminationCondition.momentsFloor`
(`input.py`) → `ConfigOptions::termination_momentsFloor`.

**Verification:** jet grid (158 runs) with `momentsFloor = 1e-3`; in the H→OH +20 kJ/mol jet case
the profile at the 20 ms stop equals the 205 ms profile (ΣN and ΣY_p to 0.1 %).

**Limits / open points:** with the default $f = 0$ the change is not strictly a no-op: negative
(undershoot) values are excluded. A large $f$ can declare a run steady while the low-concentration
tail still moves.

## 2026-11-12 — feat: surface-reaction heat modes; sticking molecules' sensible heat split with conduction (staged)

**Area:** particles: energy (surface reactions, condensation, conduction)

**What changed (physics):** (1) `Particles.surfaceReactionHeat` selects one of two exclusive
reaction-heat models: `'thermo'` (default, from the thermochemistry; `deltaH` must be 0) or
`'prescribed'` (only $-\Delta H_r$ = `SurfaceReaction.deltaH`, as OpenFOAM). (2) Conduction counts
every gas collision with the accommodation $\alpha_T$; a molecule that sticks (reacts or condenses)
fully accommodates, so the source terms now add only the remaining $(1-\alpha_T)$ of its sensible
heat. Before, `'thermo'` counted it fully *and* with $\alpha_T$ in conduction. (3) The $d_{min}$
floor of the surface sources is also applied in the heat transfer.

**Equations** (per event, [J/kmol]; $S_k = h_k(T) - h_k(T_p)$):

$$
\Delta H_p^{thermo} = h_R(T_p) - h_P(T_p) + (1-\alpha_T)S_R
\qquad\text{(was } h_R(T) - h_P(T_p)\text{)}
$$

$$
\Delta H_p^{prescribed} = (h_p - x_O h_p')\,\Delta n_M + h_p'\,\Delta n_O - \Delta H_r + (1-\alpha_T)S_R,
\qquad h_p' = \partial h_p/\partial x_O
$$

$$
\Delta H_p^{cond} = h_k(T_p) + (1-\alpha_T)S_k \qquad\text{(was } h_k(T)\text{)}
$$

$h_p(x_O,T_p)$ [J/kmol metal] the lever-rule particle enthalpy; in `'prescribed'` the composition
term carries the gained/lost atoms at their enthalpy in the particle, so $T_p$ changes only through
$-\Delta H_r$ and $S_R$. $\dot H \mathrel{+}= R\,\Delta H_p/\rho$. Nucleation ($h_k(T)$) and
evaporation ($-h_k(T_p)$) unchanged. Heat transfer below $d_{min}$: $n \to n(d_p/d_{min})^3$,
$d_p \to d_{min}$ (radiation $\propto n d_p^3$ unchanged, conduction $\propto n d_p^2$ reduced).

**Discretisation / numerics:** production operator, per point; no change to the integrator.

**Conservation & units:** `'thermo'` with $\alpha_T = 1$ is the previous energy-conserving form
minus the double count; for $\alpha_T<1$ the sticking molecule's sensible heat is split between
conduction ($\alpha_T$, mixture-averaged) and the source term ($1-\alpha_T$, species $h$).
`'prescribed'` is not energy conserving. Steady solution affected only with `energy=True`.

**Code:** `sourceSystem.cpp::computeSurfaceReactionRates`, `computeCondensationRates`,
`computeParticleHeatTransfer`; `_ember.pyx` (`surfPrescribedHeat`, error for `deltaH` ≠ 0 in
`'thermo'`); option `Particles.surfaceReactionHeat`.

**Verification:** 15 Python tests pass. Impinging jet without particle energy bit-identical.
Energy jet, no evaporation: `'thermo'` $T_p - T$ −129/−97/−107/−88 K at 1/3/5/10 mm (was
−123/−88/−97/−81); `'prescribed'`, $\Delta H = 0$: +6/+8/+8/+14 K (was +8/+11/+12/+19); gas Fe and
$d_p$ within 0.01. `'thermo'` before this change reproduced bit-identically by the mode switch.

**Limits / open points:** conduction is mixture-averaged ($\bar c$, $\gamma$ at $T$), the
source-term part is species-specific, so the split is exact only for a single-species gas; the
correction uses the free-molecular $\alpha_T$ also when the continuum limit dominates (not the case
at nm sizes). $\alpha_T = 0.3$ has no cited source. OpenFOAM's H + particle-O rate exceeds the
H collision rate above ~1400 K at full O coverage.

## 2026-11-12 — feat: Kelvin-limited collision nucleation (staged)

**Area:** particles: nucleation

**What changed (physics):** optional gate on collision nucleation (`NucleationChannel(kelvinLimit=True)`,
default off). A channel whose nucleus is below the critical size at the local monomer pressure
forms no particles; above it the rate is reduced by the fraction of the monomer flux not
balanced by evaporation from the nucleus. The nucleus is treated as a bulk pure-metal sphere
(capillarity approximation, same $\sigma(T)$ and thermo as evaporation), at the gas temperature.

**Equations:** for channel $c$ with $n_c$ metal atoms per nucleus,

$$
J_c \leftarrow J_c\,\max\!\left(0,\;1-\frac{p_{eq}(n_c,T)}{p_1}\right),\qquad
p_1 = \frac{Y_1\rho}{W_1}R_uT,\qquad
p_{eq} = p_{sat,1}(T)\,\exp\!\left(\frac{4\sigma(T)v_1}{d_n k_BT}\right),
$$

$$
p_{sat,1} = p^\circ\exp\!\left(\frac{g_{0}(T)-g_1^\circ(T)}{R_uT}\right),\quad
v_1 = \frac{W_1}{\rho_{p,0}N_A},\quad d_n = \left(\frac{6n_cv_1}{\pi}\right)^{1/3},\quad
\sigma = \sigma_A - \sigma_BT
$$

$p_1$ [Pa] monomer (species of composition {metal: 1}) partial pressure; $g_0$ [J/kmol] molar
Gibbs energy of the pure-metal phase (`phases[0]` condensed species, lowest $g$ per $T$),
$g_1^\circ$ that of the gas monomer, $p^\circ$ the reference pressure; $\rho_{p,0}$ the phase-0
density; $n_c = \mathrm{round}(\nu_A n_{M,A} + \nu_B n_{M,B})$.

**Discretisation / numerics:** production operator (`computeNucleationRates`), evaluated per
point; $\ln p_{sat,1}$ tabulated on the 2 K `particleThermoT` grid, linear interpolation (shared
with the condensation $p_{sat}$ table). The factor is not differentiated separately; it enters
the CVODE RHS like the rest of $J$.

**Conservation & units:** only $J$ is scaled, so the gas/particle mass and enthalpy transfer of
each event is unchanged and $\sum Y_k + M_M + M_O$ is still conserved. $R_u$, $N_A$ kmol-based.
Affects the steady solution.

**Code:** `sourceSystem.cpp::computeNucleationRates`, `particleUtils.cpp::nucleusEquilibriumPressure`,
`_ember.pyx` (tables, $n_c$, monomer); option `NucleationChannel.kelvinLimit` (needs condensed
species in `Particles.phases`).

**Verification:** $p_{eq}(8, 1300\,\mathrm K) = 1.49$ Pa, same as an independent Python
evaluation. Burner nucl-only and cond cases: gate = 1 below ~1100 K, 0.70 at 1190 K, 0 above
~1250 K; $N$ −0.5 to −1 % downstream, $d_p$ and $T$ unchanged; with evaporation the residual
negative moments halve (min $N$/peak −1.8 % → −0.86 %). Impinging jet (no particle energy,
evaporation): no visible change.

**Limits / open points:** bulk $\sigma$ and density for 8-atom nuclei; gate uses $T_{gas}$, not
$T_p$; only the monomer pressure enters (clusters Fe$_2$–Fe$_7$ are not counted as supersaturation);
the mechanism's own Fe$_n$ clusters are less stable than this model, so the gate is a consistency
limit, not a calibrated rate.

## 2026-11-12 — fix: surface sources of sub-d_min particles evaluated at d_min (staged)

**Area:** particles: surface reactions, condensation / evaporation, disintegration

**What changed (numerics/physics):** below $d_{min}$ (`minParticleDiameter`) particles
disintegrate instead of shrinking, so their surface sources are now evaluated for the same
mass in particles of diameter $d_{min}$. Before, $d_p \to 0$ with $N$ finite kept the
evaporation sink finite (Kelvin factor floored, $n_p$ unchanged) while the particle mass
vanished: mass and $N$ crossed zero in finite time, the $N, M_M \le 0$ guard then switched all
sinks off, and the mean particle mass became $\ll$ one atom ($\dot N/N \sim 10^{17}$ 1/s),
which made CVODE fail at the evaporation front.

**Equations** ($m_p = (M_M+M_O)/(NN_A)$, $n_p = \rho N N_A$): for $d_p < d_{min}$

$$
d_p \to d_{min},\qquad n_p \to n_p\left(\frac{d_p}{d_{min}}\right)^3,\qquad
m_p \to m_p\left(\frac{d_{min}}{d_p}\right)^3
$$

(same $\rho_p(x_O)$, so $n_p m_p$ is kept), used in $\pi d_p^2 n_p$ of the surface reactions
and in $\beta_{kp}(d_p, m_p)\,n_p$ of condensation and evaporation; the Kelvin diameter is this
$d_p$ (replaces $\max(d_p, d_{min})$). Mass sinks are then $\propto M_M+M_O$, and the
disintegration term $\dot N = -N\dot m_{loss}/(M_M+M_O)$ (ramp = 1) becomes
$\dot N = -kN$ with the same $k$ as $\dot m = -k\,(M_M+M_O)$: $N$ and mass decay together.
Continuous at $d_p = d_{min}$; no change for $d_p \ge d_{min}$.

**Conservation & units:** unchanged; mass-specific moments, kmol-based $N_A$.

**Code:** `particleUtils.cpp::floorParticleSize`, called in
`sourceSystem.cpp::computeSurfaceReactionRates` and `computeCondensationRates`. Coagulation
and the particle diffusivity (already floored in `flameSolver.cpp`) are unchanged.

**Verification:** `burnerFla_particles_cond` (no evaporation) unchanged (max $\Delta N/N_{max}$
1.4e-5, $\Delta T$ 4e-4 K). `burnerFla_particles_cond_evap` ($d_{min}$ = 0.4 nm): t = 0.08 s
with 0 CVODE failures (before: abort at 0.031 s after 500); particles evaporate at
15–22 mm (1400–1570 K). Python tests pass; `DiffusionSystemTest.CylindricalCoordinates`
fails as before (diffusion code unchanged).

**Limits / open points:** affects the steady solution only where $d_p < d_{min}$. Residual
negative moments downstream of the evaporation front (N to −3 % of its peak, mass to −0.5 %):
sub-tolerance $N$ (~1e-14 kmol/kg vs abstol 1e-12) flips sign in the source stage, and the
balanced-splitting carry-over of the production rate acts in the transport stages.

## 2026-10-22 — test: example cases on OpenFOAM kinetics mechanism, local OpenFOAM thermo (staged)

No physics/numerics change: burner particle cases and the impinging-jet cases use
`opt-compact-mech-OF2_OFkinetics_FeTransp.yaml`, OH etching A −2.568e26, and read Sutherland
coefficients from the local copy `examples/OF_thermo.compressibleGas`.

## 2026-10-22 — feat: reversible condensation with Kelvin evaporation; coagulation and nucleation multipliers (staged)

**Area:** particles: condensation / evaporation, coagulation, nucleation

**What changed (physics):** With `Particles(evaporation=True)` heterogeneous condensation is
reversible: each condensing species whose O/metal ratio matches a particle phase also
evaporates, at the same collision rate times its saturation concentration over the bulk phase,
the surface activity of that phase (lever-rule fraction) and the Kelvin factor. Species
without a matching phase (e.g. FeO$_2$) only condense. Evaporated mass below $d_{min}$ removes
particles (same disintegration ramp as surface reactions). Two sensitivity multipliers:
`Particles.coagulationEnhancement` ($\beta_c$) and `NucleationChannel.efficiency` ($J$).

**Equations** ($\beta_{kp}$ hard-sphere gas–particle collision kernel at $T$ [m³/s], $n_p$
[1/m³], $c_k$ [kmol/m³], $a_i$ lever-rule weight of phase $i$, $v_{m,k} = W_k/(\rho_i N_A)$
[m³], $\sigma = a_\sigma - b_\sigma T_p$ [J/m²], $p^\circ$ gas reference pressure, $g$ standard
molar Gibbs energies [J/kmol], $\Delta_M$ metal atoms in $k$, $g_i$ per kmol metal):

$$
R_k = \beta_{kp}\,n_p\left[c_k f_{cap} - a_i\,c_{sat,k}(T_p)\,
\exp\!\frac{4\sigma v_{m,k}}{\max(d_p,d_{min})\,k_BT_p}\right],\qquad
c_{sat,k} = \frac{p^\circ}{R_uT}\exp\frac{\Delta_M g_i(T) - g_k(T)}{R_uT}
$$

Evaporation part: $\dot M_{M,O} \mathrel{-}= \Delta_{M,O}W_{M,O}R^{ev}_k/\rho$,
$\dot Y_k \mathrel{+}= W_kR^{ev}_k/\rho$, $\dot H \mathrel{-}= R^{ev}_k h_k(T_p)/\rho$;
$\dot N = -\text{ramp}\,N\,\dot m_{ev}/(M_M+M_O)$ below $1.1d_{min}$.
Multipliers: $\beta_c \to f_{coag}\beta_c$, $J \to \eta J$.

**Discretisation / numerics:** production operator; $\ln p_{sat,k}$ tabulated in Python on the
`particleThermoT` grid (200–5000 K, 2 K) from the gas thermo and the lowest-Gibbs condensed
species of `Particles.phases` (`_phaseEnthalpyTable` now also returns $g_i$), interpolated
linearly in $T_p$. The Kelvin diameter is floored at $d_{min}$: the factor grows faster than
$d_p^2$ shrinks, and without the floor the first step diverged.

**Conservation & units:** mass exactly ($W_k = \Delta_MW_M+\Delta_OW_O$); energy with $h_k(T_p)$
leaving. Fe element flux (inflow vs radial outflow, gas + particles) closes to 0.995–0.998 in
the impinging-jet runs (gas-only 0.998).

**Code:** `sourceSystem.cpp::computeCondensationRates`, `addDisintegration` (shared with surface
reactions), `computeCoagulationRates`, `computeNucleationRates`;
`particleUtils.cpp::phaseActivity`, `condensationSaturationPressure`; options
`Particles.evaporation`, `surfaceTension`, `coagulationEnhancement`,
`NucleationChannel.efficiency`.

**Verification:** $p_{sat}$(Fe) = 3.5 Pa at 1811 K (literature ≈ 3.6 Pa). `evaporation=False`
reproduces the previous jet result bit for bit. Jet case: below 1400 K unchanged, particles
evaporate from ~13 mm and are gone by 15–18 mm (T ≈ 1600–1700 K). Python tests pass; C++
`DiffusionSystemTest.CylindricalCoordinates` fails, unrelated (diffusion code unchanged from
main).

**Limits / open points:** activity = lever-rule fraction (surface-coverage picture, not
two-phase equilibrium); bulk $\sigma$ and thermo at 1 nm; clusters (Fe$_n$) evaporate as whole
molecules; $N$ slightly negative at the wall node in some runs.

## 2026-10-22 — feat: thermo-consistent surface-reaction heat for the particle energy (staged)

**Area:** particles: energy (surface reactions)

**What changed (physics):** The heat a surface reaction deposits in the particle is no longer
prescribed (`SurfaceReaction.deltaH`, previously the OpenFOAM values) but follows from the
thermochemistry: the particle receives the absolute enthalpy of the impinging gas molecule and
loses that of the released one. Since $H$ is the absolute particle enthalpy and $T_p$ comes from
the condensed-phase tables, the reaction heat (including the enthalpy of the atom attached to or
removed from the Fe$_x$O$_y$ particle) is implied by gas + condensed thermo, and energy is
conserved exactly. `deltaH` remains as an optional extra heat (default 0, not conserving).

**Equations** ($R_r$ [kmol/m³/s], $h_k(T)$ absolute molar enthalpy of gas species $k$
[J/kmol] from the mechanism, $\rho$ gas density):

$$
\dot H\big|_{surf} = \sum_r \frac{R_r\,\big[h_{react}(T) - h_{prod}(T_p) - \Delta H_r^{extra}\big]}{\rho},
\qquad h_{prod} = 0 \text{ if no gas product}
$$

Replaced: $\dot H|_{surf} = \sum_r R_r\big[(h - x_O h')\Delta_M + h'\Delta_O - \Delta H_r\big]/\rho$
(composition change at $T_p$ plus user heat $-\Delta H_r$).

**Discretisation / numerics:** production operator (CVODE); $h_{prod}(T_p)$ from the species'
NASA polynomials (`CanteraGas::getSpeciesEnthalpy`).

**Conservation & units:** gas enthalpy flux of the reactant/product + $\dot H$ balance exactly;
J/kg gas for $H$.

**Code:** `sourceSystem.cpp::computeSurfaceReactionRates`, `chemistry0d.cpp::getSpeciesEnthalpy`;
`SurfaceReaction.deltaH` (meaning changed).

**Verification:** impinging-jet energy case (`single_Igor_impingingJet_fixedT_particlesEnergy.py`):
with the OpenFOAM deltaH table $T_p$ reached ~5000 K; now $T_p$ is bounded,
$T_p - T$ = −16 to −123 K. 300 K reaction enthalpies (thermo, kJ/mol): O$_2$→O −23, O→p −521,
H$_2$O→H$_2$ −30, H$_2$→H$_2$O +30, H→OH +91, OH→FeOH +68 (OpenFOAM: all exothermic).

**Limits / open points:** bulk condensed thermo for nm particles (no surface energy);
particles end up colder than the gas because reduction and etching are endothermic, while the
experiment reports hotter particles; heat budget not yet analysed.

## 2026-10-21 — fix: coagulation kernel guard constant (staged)

**Area:** particles: coagulation

**What changed (physics):** No model change. The Brownian coagulation kernel now evaluates the
equations it was meant to: the division guard `ROOTVSMALL` was 1e-18 (OpenFOAM's
single-precision value) and dominated the particle mass and squared diameter it was added to,
which made coagulation ~300× too slow, i.e. effectively off.

**Equations** (unchanged intent, §4.4c of PhysicsAndNumerics.md):

$$
\dot N = -\tfrac12\beta_c\,\rho N_A N^2,\quad
\beta_c = \left(\beta_{fm}^{-1}+\beta_{c\ell}^{-1}\right)^{-1},\quad
\beta_{fm} = 4d_p^2\sqrt{\frac{\pi k_BT}{m_p}},\quad
\beta_{c\ell} = \frac{4k_BTd_p}{3\mu}\left(\frac{2}{d_p} + \frac{5.028\,\lambda_g}{d_p^2}\right)
$$

Previously implemented: $m_p \to m_p + 10^{-18}$ kg and $d_p^2 \to d_p^2 + 10^{-18}$ m² inside
the kernel. For iron nuclei $m_p \sim 10^{-24}$ kg and $d_p^2 \sim 3\times10^{-19}$ m², so
$\beta_{fm}$ was reduced by $\approx\sqrt{10^{-18}/m_p}$. Now the guard is $10^{-150}$
(OpenFOAM's double-precision `ROOTVSMALL`, as used by the reference `monoCalcBeta`).

**Discretisation / numerics:** none; production operator (per grid point, CVODE).

**Conservation & units:** unchanged; coagulation changes only $N$ [kmol/kg gas], particle
mass moments conserved.

**Code:** `particleUtils.cpp::monodisperseCoagulationKernel`; option `Particles.coagulation`.

**Verification:** at 50 mm in `burnerFla_particles_cond` ($d_p$ = 0.565 nm,
$m_p = 7.4\times10^{-25}$ kg, $T$ = 1738 K) the logged kernel was $1.35\times10^{-18}$ m³/s,
reproduced exactly with the old guard; correct value $4.06\times10^{-16}$ (×301). Before the
fix, cond with and without coagulation differed by 1.7 % in $N$ at 100 mm. After: vs the
OpenFOAM reference (same kernel), $N$ within 0.2–3 %, $d_p$ 1.639 vs 1.633 nm at 100 mm.

**Limits / open points:** all earlier runs with `coagulation=True` (cond, oxid cases) are
affected and must be rerun.

## 2026-10-20 — feat: OpenFOAM Sutherland viscosity/conductivity option (staged)

**Area:** gas transport

**What changed (physics):** Optional replacement of Cantera's mixture viscosity and thermal
conductivity by OpenFOAM 5's `sutherland` transport with `reactingMixture` mixing: species
Sutherland coefficients are averaged by mass fraction and the conductivity follows a modified
Eucken relation. Species diffusion is unchanged (still from `transportModel`). Intended for
code-to-code comparison with OpenFOAM, not as a better transport model.

**Equations** ($Y_k$ mass fractions as normalised by Cantera; $A_{s,k}$ [Pa·s·K$^{-1/2}$],
$T_{s,k}$ [K]; $c_v$ mixture mass-specific heat [J/kg/K]; $R = R_u/W$ [J/kg/K]):

$$
A_s = \sum_k Y_k A_{s,k},\quad T_s = \sum_k Y_k T_{s,k},\quad
\mu = \frac{A_s\sqrt{T}}{1 + T_s/T},\quad
\lambda = \mu\, c_v\left(1.32 + 1.77\,\frac{R}{c_v}\right)
$$

Previously (and still with `'cantera'`): $\mu$, $\lambda$ from the Cantera transport object
(mixture-averaged: Wilke / Mathur, mole-fraction based). Species without given coefficients:
least-squares fit $\sqrt{T}/\mu_k = 1/A_{s,k} + (T_{s,k}/A_{s,k})/T$ to Cantera's pure-species
viscosity at 28 temperatures in 300–3000 K.

**Discretisation / numerics:** none new; $\lambda$ enters the energy diffusion operator
($B = 1/(\rho c_p)$, $D = \lambda$), $\mu$ the momentum diffusion, the grid damping length and,
with particles, the mean free path and Stokes–Einstein particle diffusivity. Evaluated per grid
point in `updateChemicalProperties`. Affects the steady solution.

**Conservation & units:** no change to conservation; coefficients in SI as in OpenFOAM's
`thermo.compressibleGas`.

**Code:** `chemistry0d.cpp::CanteraGas::getViscosity/getThermalConductivity`,
`_ember.pyx::_sutherlandCoefficients`, `utils.readFoamSutherland`; options
`Chemistry.conductivityModel` (`'cantera'` | `'sutherland'`), `Chemistry.sutherlandCoefficients`.

**Verification:** ember $\mu$, $\lambda$ equal an independent evaluation of the formulas to
$6\times10^{-16}$; $\lambda/\lambda_{Cantera}$ = 0.58 (0.5 mm) … 0.99 (100 mm) in the
H$_2$/O$_2$/Ar burner flame. `burnerFla_test_OFgrid.py` vs OpenFOAM without radiation (same
grid): $T$ within 4–9 K (was up to 41 K near the burner), mean RMS deviation of $T$ + 11 species
2.89 % → 1.57 %.

**Limits / open points:** mass-fraction mixing strongly under-weights H$_2$ (13–42 % lower
$\lambda$ in the preheat zone than Wilke/Mathur); diffusion coefficients do not use the
Sutherland data; remaining ember–OpenFOAM differences come from the correction-flux and
energy-equation formulations.

