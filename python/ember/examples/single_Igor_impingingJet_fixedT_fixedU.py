#!/usr/bin/python
"""
Igor's burner (500 ppm FEC5O5, 3000 Pa) with the OpenFOAM temperature AND
flow on the centre line, no particles: single_Igor_impingingJet_fixedT.py
with the radial strain prescribed instead of solved with mass flux control.
Cases (first argument): L (lean, default), S (stoichiometric), R (rich),
XL (extra lean). Inlet mixture from the experimental sccm flows (the OpenFOAM
inlet mass fractions differ by < 1 %; T(0) of the profiles is the OpenFOAM
inlet temperature).

The flame fires downwards; buoyancy stops it at a free stagnation point
(OpenFOAM u = 0, the flow rises again beyond). The ember "wall" is that
stagnation plane, at the end of T_of_x-<case>500.csv (L: 44.95 mm, where the
OpenFOAM u is 0.002 m/s). With the prescribed strain U(L) > 0 there (radial
outflow), so it is a free stagnation plane, not a no-slip wall.

T: T_of_x-<case>500.csv, OpenFOAM centre line (L: from the .vtk cut plane
OFvsEXP_plots/SIM/T/T_L500-myMesh-BCIO.vtk; S, R, XL: from the raw OpenFOAM
output, as the .vtk files of R and XL are older runs).
U: from the OpenFOAM centre-line u, U_of_x-<case>500.csv (same sources),
as axial mass flux m = rho*u (rho of Cantera's gas-only solution at the same
T) and continuity dm/dx = -beta*rho*U (beta = 2, disc), as in
Sellmann2019_DFF_flameA.py. Initial composition: L from Cantera's
ImpingingJet (mass flux control, same fixed T); S, R, XL from the OpenFOAM
centre line (Y_of_x-<case>500.csv), as Cantera fails for R. The OpenFOAM
composition (2D mixing on the axis) gives a density that is not ember's, so
ember's u then misses OpenFOAM's (S/R/XL by 5-18 %): run again from that
solution (second argument, its profNow.h5), which takes the density for U
from it.

    python single_Igor_impingingJet_fixedT_fixedU.py [L|S|R|XL] [initial profNow.h5] [mechanism.yaml] [profiles=<tag>]

Output: run/single_Igor/noParticles/TU_<case>500_<mechanism>_<profiles> (compact, CS26,
elte; OF26 = default profiles, else the tag, e.g. OFcomp). With another
mechanism, the initial profNow.h5 must be a run with the same mechanism.
"""

from ember import *
import sys
import h5py
import numpy as np
import cantera as ct
from scipy.ndimage import gaussian_filter1d

args = sys.argv[1:]
case = next((a for a in args if a in ('L', 'S', 'R', 'XL')), 'L')
init = next((a for a in args if a.endswith('.h5')), None)
mechDefault = 'opt-compact-mech-OF2_OFkinetics_FeTransp.yaml'
mech = next((a for a in args if a.endswith('.yaml')), mechDefault)
# profiles=<tag>: T_of_x-<case>500_<tag>.csv and U_of_x-<case>500_<tag>.csv instead of the
# default profiles (e.g. profiles=OFcomp: OpenFOAM rerun with the compact mechanism)
tag = next((a[len('profiles='):] for a in args if a.startswith('profiles=')), '')
sfx = '_' + tag if tag else ''
# run/single_Igor/noParticles/TU_<case>500_<mechanism>_<profiles>; profiles OF26 = the default
# T_of_x-/U_of_x-<case>500.csv (OpenFOAM run with the CombSymp26 jet mechanism)
MECHNAME = {mechDefault: 'compact', 'opt-compact-mech-OF2_CombSymp26_FeTransp.yaml': 'CS26',
            'Iron_elte_Syngas-newTransp.yaml': 'elte',
            'opt-compact-mech-OF2_Nanjaiah2019_FeTransp.yaml': 'nanjaiah',
            'Iron_elte_Syngas_FeTransp.yaml': 'elteFeT'}
output = ('run/single_Igor/noParticles/TU_' + case + '500_' + MECHNAME.get(mech, mech[:-len('.yaml')])
          + '_' + (tag or 'OF26'))
pressure = 3000.0  # [Pa]

# Experimental volume flow rates [sccm] H2, O2, Ar, plus 500 ppm FEC5O5;
# phi = 0.25 (XL), 0.5 (L), 1.0 (S), 1.5 (R)
SCCM = {'XL': (265, 535, 600), 'L': (400, 400, 600), 'S': (400, 200, 800), 'R': (600, 200, 600)}

# OpenFOAM temperature profile: burner exit at x = 0, stagnation plane at x = L
xProfile, TProfile = np.genfromtxt('T_of_x-%s500%s.csv' % (case, sfx), delimiter=',', comments='#').T
L = xProfile[-1]
Tburner = TProfile[0]
Tplate = TProfile[-1]
xU, uU = np.genfromtxt('U_of_x-%s500%s.csv' % (case, sfx), delimiter=',', comments='#').T

gas = ct.Solution(mech, transport_model='mixture-averaged')
# Inlet mass flux: standard (1 bar, 273.15 K) volume flow through the nozzle
# (only the initial guess; the prescribed flow sets the inlet mass flux)
X_FEC5O5 = 0.0005
VS_total = sum(SCCM[case]) / (1 - X_FEC5O5)
X_H2 = SCCM[case][0] / VS_total
X_O2 = SCCM[case][1] / VS_total
X_AR = 1.0 - (X_H2 + X_O2 + X_FEC5O5)
react = f"H2:{X_H2:.8e}, AR:{X_AR:.8e}, FEC5O5:{X_FEC5O5:.8e}, O2:{X_O2:.8e}"
gas.TPX = 273.15, 1e5, react
mdot = gas.density * VS_total / 60e6 / (0.25 * np.pi * 0.036**2)
gas.TPX = Tburner, pressure, react
rhou = gas.density

if init:
    # Initial state (and the density for U) from an ember solution of this
    # case: U = -(d(rho*u)/dx)/(beta*rho) must use ember's density, or ember's
    # mass flux V = int beta*rho*U differs from rho*u of OpenFOAM
    with h5py.File(init, 'r') as f:
        x0, Y0, rho0 = f['x'][()], f['Y'][()], f['rho'][()]
    x0 = x0 * L / x0[-1]  # stretched if the stagnation plane of the profiles moved
    aCantera = 100.0  # placeholder, not used with strainProfile
elif case == 'L':
    # *** Cantera (gas phase only, mass flux control), initial condition ***
    jet = ct.ImpingingJet(gas=gas, width=L)
    jet.inlet.mdot = mdot
    jet.surface.T = Tplate
    jet.set_refine_criteria(ratio=3, slope=0.05, curve=0.1, prune=0.02)
    jet.flame.set_fixed_temp_profile(xProfile / L, TProfile)
    jet.energy_enabled = False
    jet.solve(loglevel=0, refine_grid=True)
    aCantera = 2.0 * np.sqrt(-jet.L[0] / rhou)  # beta = 2 (disc)
    print('Cantera: {} points, equivalent strain rate a = {:.3f} 1/s'.format(
        len(jet.grid), aCantera))
    x0, Y0, rho0 = jet.grid, jet.Y.copy(), jet.density
else:
    # Initial composition: OpenFOAM centre line (Y_of_x-<case>500.csv). Cantera's
    # ImpingingJet does not converge with the R temperature profile (negative
    # density in its time stepping, any mixture), so S, R and XL skip it.
    fname = 'Y_of_x-%s500.csv' % case
    with open(fname) as f:
        names = [l for l in f if l.startswith('#')][-1][2:].strip().split(',')[1:]
    data = np.genfromtxt(fname, delimiter=',', comments='#')
    x0 = np.r_[0.0, data[1:, 0], L]
    Yd = np.r_[data, data[-1:]][:, 1:]
    Y0 = np.zeros((gas.n_species, len(x0)))
    for i, s in enumerate(names):
        Y0[gas.species_index(s)] = Yd[:, i]
    rho0 = np.empty(len(x0))
    for j in range(len(x0)):
        gas.TPY = np.interp(x0[j], xProfile, TProfile), pressure, Y0[:, j]
        rho0[j] = gas.density
    aCantera = 100.0  # placeholder, not used with strainProfile

# Prescribed flow: m = rho*u of OpenFOAM, m = 0 at the stagnation plane x = L.
# The OpenFOAM points below 0.1 mm (burner/plug interface) are 3-6 % above
# the inlet mass flux and are dropped; m is constant to x = 0 (from 0.12 mm
# on m equals mdot within 0.1 %). U is smoothed (Gaussian, 0.2 mm), and m
# follows from continuity, integrated from the wall.
sel = (xU >= 1e-4) & (xU < L)
xU, uU = np.r_[0.0, xU[sel], L], np.r_[uU[sel][0], uU[sel], 0.0]
xFlow = np.linspace(0, L, int(round(L / 1e-4)) + 1)
rhoProfile = np.interp(xFlow, x0, rho0)
mU = np.interp(xU, x0, rho0) * uU
mU[0] = mU[1]
UProfile = gaussian_filter1d(-np.gradient(np.interp(xFlow, xU, mU), xFlow) / (2 * rhoProfile),
                             2.0, mode='nearest')
mProfile = np.r_[np.cumsum((2 * rhoProfile * UProfile * np.gradient(xFlow))[:0:-1])[::-1], 0.0]
print('prescribed flow: inlet mass flux {:.5f} kg/m2/s (mdot {:.5f}), U from {:.1f} to {:.1f} 1/s, '
      'U(L) = {:.1f} 1/s'.format(mProfile[0], mdot, UProfile.min(), UProfile.max(), UProfile[-1]))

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
            nThreads=int(next((a[len('threads='):] for a in args if a.startswith('threads=')), 5)),
            chemistryIntegrator='cvode'),
    InitialCondition(reactants=react,
                     Tu=Tburner,
                     pressure=pressure,
                     xRight=L,
                     haveProfiles=True,
                     x=x0,
                     T=np.interp(x0, xProfile, TProfile),
                     U=np.interp(x0, xFlow, UProfile),
                     V=np.interp(x0, xFlow, mProfile),
                     Y=Y0),
    ImpingingJet(wallTemperature=Tplate,
                 temperatureProfile=(xProfile, TProfile),
                 strainProfile=(xFlow, UProfile)),
    StrainParameters(initial=aCantera,     # not used with strainProfile
                     final=aCantera),
    CvodeTolerances(relativeTolerance=1e-7,
                    speciesAbsTol=1e-12,
                    energyAbsTol=1e-8,
                    minimumTimestep=1e-16),
    # Fixed end time: the heat release (near the burner) is steady after
    # ~12 ms, but the initial condition has Cantera's faster flow, and the
    # species downstream need a few residence times (~80 ms to 44 mm)
    TerminationCondition(measurement=None,
                         tEnd=0.15),
)

if __name__ == '__main__':
    conf.run()
