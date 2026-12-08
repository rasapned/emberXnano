#!/usr/bin/python
"""
Igor's burner (500 ppm FEC5O5, 3000 Pa) as an impinging jet, solved
first with Cantera's ImpingingJet and then with ember started from it.
Cases (first argument): L (lean, default), S (stoichiometric), R (rich),
XL (extra lean); inlet from the experimental sccm flows.

Cantera's converged pressure curvature Lambda gives the equivalent ember
strain rate, a = beta*sqrt(-Lambda/rhou), and its profiles are the initial
condition for ember, so ember starts close to its own steady state. The mass
flux controller then only has to correct the small remaining difference.

With fixedTemperature = True the energy equation is not solved in either code:
T is the OpenFOAM profile T_of_x-<case>500.csv (burner and plate temperatures are
its end values), as in drobnostki/mechCompare/mechCompare.py.
"""

from ember import *
import sys
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import cantera as ct

fixedTemperature = True
# Usage: python single_Igor_impingingJet_fixedT.py [L|S|R|XL] [initial profNow.h5] [mechanism.yaml]
# (initial profNow.h5: start ember from that solution instead of Cantera's,
# e.g. for R, where Cantera's ImpingingJet does not converge)
args = sys.argv[1:]
case = next((a for a in args if a in ('L', 'S', 'R', 'XL')), 'L')
init = next((a for a in args if a.endswith('.h5')), None)
mechDefault = 'opt-compact-mech-OF2_OFkinetics_FeTransp.yaml'  # OpenFOAM kinetics, corrected Fe diameters (was Iron_elte_Syngas-newTransp.yaml)
mech = next((a for a in args if a.endswith('.yaml')), mechDefault)

# (run/single_Igor/archive/single_Igor_impingingJet_fixedT, without the case suffix, is
# the lean run of 2026-10-22, the no-particle reference of the jetGrid studies)
# run/single_Igor/noParticles/T_<case>500_<mechanism>_OF26 (profiles of the OpenFOAM run with the
# CombSymp26 jet mechanism)
MECHNAME = {mechDefault: 'compact', 'opt-compact-mech-OF2_CombSymp26_FeTransp.yaml': 'CS26',
            'Iron_elte_Syngas-newTransp.yaml': 'elte'}
output = ('run/single_Igor/noParticles/' + ('T' if fixedTemperature else 'energy') + '_' + case + '500_'
          + MECHNAME.get(mech, mech[:-len('.yaml')]) + '_OF26')

# Volume flow rates [sccm] H2, O2, Ar, plus 500 ppm FEC5O5;
# phi = 0.25 (XL), 0.5 (L), 1.0 (S), 1.5 (R)
SCCM = {'XL': (265, 535, 600), 'L': (400, 400, 600), 'S': (400, 200, 800), 'R': (600, 200, 600)}
X_FEC5O5 = 0.0005
VS_total = sum(SCCM[case]) / (1 - X_FEC5O5)
X_H2 = SCCM[case][0] / VS_total
X_O2 = SCCM[case][1] / VS_total
X_AR = 1.0 - (X_H2 + X_O2 + X_FEC5O5)
react = f"H2:{X_H2:.8e}, AR:{X_AR:.8e}, FEC5O5:{X_FEC5O5:.8e}, O2:{X_O2:.8e}"

pressure = 3000.0  # [Pa]

# Measured temperature profile: nozzle at x = 0, plate at x = L
xProfile, TProfile = np.genfromtxt('T_of_x-%s500.csv' % case, delimiter=',', comments='#').T
L = xProfile[-1]
Tburner = TProfile[0]
Tplate = TProfile[-1]

# Inlet mass flux: standard (1 bar, 273.15 K) volume flow through the nozzle
gas = ct.Solution(mech, transport_model='mixture-averaged')
gas.TPX = 273.15, 1e5, react
mdot = gas.density * VS_total / 60e6 / (0.25 * np.pi * 0.036**2)
gas.TPX = Tburner, pressure, react
rhou = gas.density

if init:
    # *** ember, started from a given ember solution of this case ***
    struct0 = utils.load(init)
    x0, T0, U0, V0, Y0 = struct0.x, struct0.T, struct0.U, struct0.V, struct0.Y.copy()
    aCantera = 2.0 * U0[0]  # first guess, the mass flux control adjusts a
    u0 = V0 / struct0.rho
    ref = 'initial'
else:
    # *** Cantera ***
    jet = ct.ImpingingJet(gas=gas, width=L)
    jet.inlet.mdot = mdot
    jet.surface.T = Tplate
    jet.set_refine_criteria(ratio=3, slope=0.05, curve=0.1, prune=0.02)
    if fixedTemperature:
        jet.flame.set_fixed_temp_profile(xProfile / L, TProfile)
        jet.energy_enabled = False
        jet.solve(loglevel=0, refine_grid=True)
    else:
        jet.set_initial_guess(products='equil')
        jet.solve(loglevel=0, auto=True)
    aCantera = 2.0 * np.sqrt(-jet.L[0] / rhou)  # beta = 2 (disc)
    print('Cantera: {} points, equivalent strain rate a = {:.3f} 1/s'.format(
        len(jet.grid), aCantera))
    x0, T0, U0, V0, Y0 = jet.grid, jet.T, jet.spread_rate, jet.density * jet.velocity, jet.Y.copy()
    u0 = jet.velocity
    ref = 'Cantera'

# *** ember, started from the Cantera solution (or the given one) ***
# ember takes the inlet stream composition from the first point of the given
# profile, so that point must hold the supplied mixture, not Cantera's inlet
# node (depleted in H2, which diffuses upstream against the inlet flux)
gas.TPX = Tburner, pressure, react
Y0[:, 0] = gas.Y

conf = Config(
    Paths(outputDir=output),
    Chemistry(mechanismFile=mech,
              transportModel='Mix'),
    General(flameGeometry='disc',
            nThreads=4,
            chemistryIntegrator='cvode'),
    InitialCondition(reactants=react,
                     Tu=Tburner,
                     pressure=pressure,
                     xRight=L,
                     haveProfiles=True,
                     x=x0,
                     T=T0,
                     U=U0,
                     V=V0,
                     Y=Y0),
    ImpingingJet(wallTemperature=Tplate,
                 massFlux=mdot,
                 temperatureProfile=((xProfile, TProfile) if fixedTemperature
                                     else None)),
    StrainParameters(initial=aCantera,
                     final=aCantera),
    CvodeTolerances(relativeTolerance=1e-7,
                    speciesAbsTol=1e-12,
                    energyAbsTol=1e-8,
                    minimumTimestep=1e-16),
    # Fixed end time: with T prescribed the heat release criterion is
    # meaningless (it stopped the lean run at 13 ms, a still 5 % off), and the
    # mass flux controller and the species downstream need ~0.1 s
    TerminationCondition(measurement=None,
                         tEnd=0.15),
)

if __name__ == '__main__':
    conf.run()

    struct = utils.load(output + '/profNow.h5')
    print('Stopped at t = {:.4f} s'.format(struct.t))
    print('Inlet mass flux: target {:.5f}, ember {:.5f} kg/m^2/s'.format(
        mdot, struct.V[0]))
    print('Equivalent strain rate: {} {:.3f}, ember {:.3f} 1/s'.format(
        ref, aCantera, struct.a))
    print('Maximum temperature: {} {:.1f}, ember {:.1f} K'.format(
        ref, T0.max(), struct.T.max()))

    fig, ax = plt.subplots(2, 3, figsize=(15, 8))
    ax = ax.ravel()
    ax[0].plot(x0, T0, 'k--', label=ref)
    ax[0].plot(struct.x, struct.T, label='ember')
    if fixedTemperature:
        ax[0].plot(xProfile, TProfile, 'r:', label='T_of_x-%s500.csv' % case)
    ax[0].set_ylabel('Temperature [K]')
    ax[1].plot(x0, u0, 'k--')
    ax[1].plot(struct.x, struct.V / struct.rho)
    ax[1].set_ylabel('Axial velocity [m/s]')
    ax[2].plot(x0, U0, 'k--')
    ax[2].plot(struct.x, struct.U)
    ax[2].set_ylabel('Radial velocity / r [1/s]')
    for i, species in enumerate(['H2O', 'FEC5O5', 'FE']):
        k = gas.species_index(species)
        ax[3+i].plot(x0, Y0[k], 'k--')
        ax[3+i].plot(struct.x, struct.Y[k])
        ax[3+i].set_ylabel('Y ' + species)
    for a in ax:
        a.set_xlabel('Position [m]')
    ax[0].legend()
    plt.suptitle('Impinging jet, p={:.0f} Pa, mdot={:.4f} kg/m²s, {}'.format(
        pressure, mdot, 'fixed T profile' if fixedTemperature else 'energy equation'))
    plt.tight_layout()
    plt.savefig(output + '/comparison.png')
    plt.close()
