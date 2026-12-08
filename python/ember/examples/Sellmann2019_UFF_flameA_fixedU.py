#!/usr/bin/python
"""
Sellmann et al., Proc. Combust. Inst. 37 (2019) 1241-1248, flame A
(H2/O2/Ar 400/400/600 sccm, 200 ppm Fe(CO)5, 3000 Pa, T_in = 300 K) in the
up-firing configuration (UFF, Duisburg), as a burner-stabilised flame with
the paper's centre-line flow prescribed (PrescribedProfiles.strain), late
(iron oxide) particles with the bimodal model of Sellmann2019_DFF_flameA.py.
Two variants (first argument):

  fixedT    T prescribed as well (PrescribedProfiles.temperature)
  heatLoss  T from ember's energy equation with a volumetric heat loss
            q = k(T)*(T - T_w)/L**2 (ExternalHeatFlux), the 1D stand-in for
            radial conduction to the housing. L = 31.1 mm: fit of a marching
            model with this loss to the paper's T over 25-80.5 mm (10.6 K
            rms; R/2.405 = 20.8 mm for the 50 mm housing radius). It predicts
            1003/901/848 K at 100/120/134 mm (Fig. 3 colours ~990/815/770 K)

Digitised paper data (Sellmann2019/*_UFF_flameA.csv): T(x) to 80.5 mm, u(x)
to 67 mm (Fig. 4) and the DFB(t) markers to 82 mm (Fig. 5). Beyond the data,
to the end of the paper's domain (190 mm, the PMS points reach 190 mm):
- T relaxes to T_w = 350 K (housing wall) in distance,
  T = T_w + (T_80 - T_w) exp(-(x - x_80)/lambda), lambda fitted to the paper's
  T over 25-80.5 mm. Checked against the colours of the paper's UFF
  temperature field on the centre line (Fig. 3, 72 K bands): ~990 K at
  100 mm, ~815 K at 120 mm, ~770 K at 134 mm (end of the plot). Relaxation
  in residence time (tau = 81 ms fits 25-80.5 mm as well) cools far too fast
  beyond (560 K at 134 mm);
- u goes from the last Fig. 5 value (0.78 m/s at 78.5 mm) to 0.71 m/s at
  90 mm and stays there: the Fig. 3 velocity colours on the centre line,
  ~0.7 m/s (+-0.1) from 90 to 130 mm.
The centre-line mass flux is m = rho*u (rho from the paper's T and the mean
molar mass of the plain burner run), the radial strain follows from
continuity, U = -(dm/dx)/(beta*rho), beta = 2 ('disc'); U < 0 beyond ~90 mm,
where the gas cools at constant u. m(0) is the inlet mass flux mdot (the
paper's u at x = 0 is hidden under the other markers). Both variants use the
same U.

    python Sellmann2019_UFF_flameA_fixedU.py fixedT
    python Sellmann2019_UFF_flameA_fixedU.py heatLoss
    cd run/Sellmann2019; python plot_Sellmann2019_UFF_flameA.py UFF_flameA_fixedU_<variant>
"""
import sys
import os
import threading
from ember import *
import numpy as np
import cantera as ct
import h5py
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d

variant = sys.argv[1] if len(sys.argv) > 1 else 'fixedT'
assert variant in ('fixedT', 'heatLoss')
output = 'run/Sellmann2019/UFF_flameA_fixedU_' + variant
mech = 'opt-compact-mech-OF2_OFkinetics_FeTransp.yaml'
baseline = 'run/Sellmann2019/UFF_flameA_burner/prof000150.h5'  # plain burner flame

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
Twall = 350.0      # [K], housing wall (Sec. 3.2)
Lloss = 0.0311     # [m], conduction length of the heat loss (heatLoss variant)

gas = ct.Solution(mech, transport_model='mixture-averaged')
gas.TPX = 273.15, 1e5, react
mdot = gas.density * VS_total / 60e6 / (0.25 * np.pi * 0.036**2)

csv = lambda name: np.genfromtxt('Sellmann2019/' + name, delimiter=',', comments='#').T
xT, TT = csv('T_of_x-UFF_flameA.csv')
xu, uu = csv('Ux_UFF_flameA.csv')
tq, xq = csv('DFB_of_t-UFF_flameA.csv')

# Mean molar mass and initial composition from the plain burner flame
with h5py.File(baseline, 'r') as f:
    xB, TB, rhoB, YB = f['x'][:], f['T'][:], f['rho'][:], f['Y'][:]
WB = rhoB * ct.gas_constant * TB / pressure
rhoOf = lambda x, T: pressure * np.interp(x, xB, WB) / (ct.gas_constant * T)

# Profiles on a uniform 0.1 mm grid
xFlow = np.linspace(0, xRight, int(round(xRight / 1e-4)) + 1)

# T: the data, then relaxation to Twall in distance
fitSel = xT >= 0.025
kT = np.polyfit(xT[fitSel], np.log(TT[fitSel] - Twall), 1)
TProfile = np.interp(xFlow, xT, TT)
far = xFlow > xT[-1]
TProfile[far] = Twall + (TT[-1] - Twall) * np.exp(kT[0] * (xFlow[far] - xT[-1]))
rhoProfile = rhoOf(xFlow, TProfile)

# Centre-line velocity: the Fig. 4 markers from 3.7 mm, the Fig. 5 marker
# velocities (u = dx/dt between markers) beyond 67 mm, then 0.71 m/s
# (Fig. 3) from 90 mm; m = rho*u, m(0) = mdot
xm5 = 0.5 * (xq[1:] + xq[:-1])
um5 = np.diff(xq) / np.diff(tq)
sel = xm5 > xu[-1] + 1e-3
uFar, xFar = 0.71, 0.090
xm = np.r_[xu[1:], xm5[sel], xFar]
um = np.r_[uu[1:], um5[sel], uFar]
mm = np.r_[mdot, np.interp(xm, xFlow, rhoProfile) * um]
xm = np.r_[0.0, xm]
mProfile = PchipInterpolator(xm, mm)(np.minimum(xFlow, xFar))
mProfile[xFlow > xFar] = rhoProfile[xFlow > xFar] * uFar
# U smoothed (Gaussian, 0.5 mm) as in Sellmann2019_DFF_flameA.py; m then
# follows from continuity, integrated from the inlet
UProfile = gaussian_filter1d(-np.gradient(mProfile, xFlow) / (2 * rhoProfile), 5.0, mode='nearest')
mProfile = mdot - np.r_[0.0, np.cumsum((2 * rhoProfile * UProfile)[1:] * np.diff(xFlow))]
print('T relaxation length {:.1f} mm; T(100/120/134/190 mm) = {} K; m/mdot(80/190 mm) = {:.3f}/{:.3f}'.format(
    -1e3 / kT[0], np.round(np.interp([0.1, 0.12, 0.134, 0.19], xFlow, TProfile)),
    np.interp(0.08, xFlow, mProfile) / mdot, mProfile[-1] / mdot))

# Fixed grid as Sellmann2019_UFF_flameA_burner.py
nCells, grading = 700, 9.0
r = grading**(1 / (nCells - 1))
x = np.r_[0.0, np.cumsum(r**np.arange(nCells))]
x *= xRight / x[-1]
T0 = np.interp(x, xFlow, TProfile)
Y0 = np.array([np.interp(x, xB, y) for y in YB])
gas.TPX = Tu, pressure, react
Y0[:, 0] = gas.Y


_local = threading.local()


def heatLoss(x, t, U, T, Y):
    """Volumetric loss to the housing [W/m3], conduction k*(T - Twall)/L**2.
    Called from ember's worker threads: one Cantera object per thread."""
    if not hasattr(_local, 'gas'):
        _local.gas = ct.Solution(mech, transport_model='mixture-averaged')
    g = _local.gas
    g.TPY = T, pressure, Y
    return g.thermal_conductivity * (T - Twall) / Lloss**2


conf = Config(
    Paths(outputDir=output),
    Chemistry(mechanismFile=mech,
              transportModel='Mix'),
    General(flameGeometry='disc',
            nThreads=8,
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
                     U=np.interp(x, xFlow, UProfile),
                     V=np.interp(x, xFlow, mProfile),
                     Y=Y0),
    PrescribedProfiles(temperature=(xFlow, TProfile) if variant == 'fixedT' else None,
                       strain=(xFlow, UProfile)),
    ExternalHeatFlux(heatLoss=heatLoss if variant == 'heatLoss' else None),
    StrainParameters(initial=0.0,
                     final=0.0),
    # Fixed grid: never regrid
    Times(regridTimeInterval=1e9,
          regridStepInterval=10**9),
    CvodeTolerances(relativeTolerance=1e-7,
                    speciesAbsTol=1e-12,
                    energyAbsTol=1e-8,
                    minimumTimestep=1e-16),
    # about two flow-through times of the 190 mm domain (~0.26 s)
    TerminationCondition(measurement=None,
                         tEnd=0.5),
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


def writeInputProfiles():
    """Profiles fed to ember, for run/Sellmann2019/plot_Sellmann2019_UFF_flameA.py"""
    os.makedirs(output, exist_ok=True)
    np.savetxt(output + '/inputProfiles.csv',
               np.c_[xFlow, TProfile, UProfile, mProfile, mProfile / rhoProfile],
               delimiter=',', header='x [m], T [K], U [1/s], rho*u [kg/m2/s], u [m/s]')


if __name__ == '__main__':
    writeInputProfiles()
    conf.run()
