#!/usr/bin/python
"""
Sellmann et al., Proc. Combust. Inst. 37 (2019) 1241-1248, flame A
(H2/O2/Ar 400/400/600 sccm, 200 ppm Fe(CO)5, 3000 Pa, T_in = 300 K) in the
up-firing configuration (UFF), as a plain burner-stabilised flame: no
prescribed T or U, so adiabatic and unstrained (constant mass flux rho*u).
This is the baseline that shows how far the 1D flame is from the paper's
2D centre line, where heat loss to the housing cools the gas and the flow
decelerates. Late (iron oxide) particles only, with the bimodal model of
Sellmann2019_DFF_flameA.py.

Domain 0-190 mm (the paper's UFF domain, Fig. 2) on a fixed stretched grid
(as burnerFla_particles_cond.py: regridUnstrained would size the domain
from the heat release, far shorter than 190 mm). Initial gas profiles from
Cantera's BurnerFlame; the particles start from zero. The run stops at tEnd
(about two flow-through times of the 190 mm domain).

    python Sellmann2019_UFF_flameA_burner.py
    cd run/Sellmann2019; python plot_Sellmann2019_UFF_flameA.py
"""
from ember import *
import numpy as np
import cantera as ct

output = 'run/Sellmann2019/UFF_flameA_burner'
mech = 'opt-compact-mech-OF2_OFkinetics_FeTransp.yaml'

# Flame A (Table 1): 200 ppm FEC5O5, volume flow rates in sccm
X_FEC5O5 = 0.0002
VS_total = (400 + 400 + 600) / (1 - X_FEC5O5)
X_H2 = 400 / VS_total
X_O2 = 400 / VS_total
X_AR = 1.0 - (X_H2 + X_O2 + X_FEC5O5)
react = f"H2:{X_H2:.8e}, AR:{X_AR:.8e}, FEC5O5:{X_FEC5O5:.8e}, O2:{X_O2:.8e}"

pressure = 3000.0  # [Pa]
Tu = 300.0         # [K]
xRight = 0.19      # [m]

# Inlet mass flux: standard (1 bar, 273.15 K) volume flow through the
# 36 mm burner matrix
gas = ct.Solution(mech, transport_model='mixture-averaged')
gas.TPX = 273.15, 1e5, react
mdot = gas.density * VS_total / 60e6 / (0.25 * np.pi * 0.036**2)
gas.TPX = Tu, pressure, react
print('inlet mass flux {:.5f} kg/m2/s, inlet velocity {:.3f} m/s'.format(mdot, mdot / gas.density))

# *** Cantera BurnerFlame (gas phase only), wider than ember's domain ***
flame = ct.BurnerFlame(gas, width=xRight + 0.02)
flame.burner.mdot = mdot
flame.set_refine_criteria(ratio=3.0, slope=0.06, curve=0.12, prune=0.01)
flame.solve(loglevel=0, refine_grid=True, auto=True)
print('Cantera: {} points, T_max = {:.1f} K, T(190 mm) = {:.1f} K'.format(
    len(flame.grid), flame.T.max(), np.interp(xRight, flame.grid, flame.T)))

# Fixed grid: geometric stretching from ~50 um at the burner to ~0.45 mm
nCells, grading = 700, 9.0
r = grading**(1 / (nCells - 1))
x = np.r_[0.0, np.cumsum(r**np.arange(nCells))]
x *= xRight / x[-1]

T0 = np.interp(x, flame.grid, flame.T)
Y0 = np.array([np.interp(x, flame.grid, flame.Y[k]) for k in range(gas.n_species)])
Y0 = np.clip(Y0, 0.0, None)
Y0 /= Y0.sum(axis=0)
# ember takes the inlet stream composition from the first point of the given
# profile, so that point must hold the supplied mixture (gas was left at a
# burned state by the Cantera solve)
gas.TPX = Tu, pressure, react
T0[0] = Tu
Y0[:, 0] = gas.Y

conf = Config(
    Paths(outputDir=output),
    Chemistry(mechanismFile=mech,
              transportModel='Mix'),
    General(flameGeometry='planar',
            nThreads=4,
            chemistryIntegrator='cvode',
            continuityBC='fixedLeft',
            unburnedLeft=True,
            fixedBurnedVal=False,
            fixedLeftLocation=True),
    InitialCondition(reactants=react,
                     Tu=Tu,
                     pressure=pressure,
                     xLeft=0.0,
                     xRight=xRight,
                     haveProfiles=True,
                     x=x,
                     T=T0,
                     U=np.zeros(len(x)),
                     V=np.full(len(x), mdot),
                     Y=Y0),
    StrainParameters(initial=0.0,
                     final=0.0),
    # Fixed grid: never regrid
    Times(regridTimeInterval=1e9,
          regridStepInterval=10**9),
    CvodeTolerances(relativeTolerance=1e-7,
                    speciesAbsTol=1e-12,
                    energyAbsTol=1e-8,
                    minimumTimestep=1e-16),
    TerminationCondition(measurement=None,
                         tEnd=0.15),
    Particles(
        name='late',
        model='bimodal',
        metal='Fe',
        phases=[(1.5, 5240.0)],               # Fe2O3 [kg/m3]
        nucleation=NucleationChannel(
            conversionSpecies=['FE2O3(s)'],   # gas-phase Fe2O3 of the mechanism
            conversionRate=1e5,               # [1/s]: every molecule a monomer
        ),
        coagulation=True,
        fractalDimension=1.8,                 # Poliak et al. (2015)
        # tau = A T d_pp^4 exp(Ta/T): A [s/(K m^4)], Ta [K]
        sintering=(8e16, 30000.0),
    ),
)

if __name__ == '__main__':
    conf.run()
