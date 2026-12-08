#cython: embedsignature=True, language_level=3
#distutils: language = c++

import numpy as np
cimport numpy as np
import os
import sys
import cantera

from cython.operator cimport dereference as deref
from ._ember cimport *

cdef int _pythonMajorVersion = sys.version_info[0]

cdef string stringify(x) except *:
    """ Converts Python strings to std::string. """
    # This method works with both Python 2.x and 3.x.
    if isinstance(x, bytes):
        return string(<bytes>x)
    else:
        tmp = bytes(x.encode())
        return string(tmp)

cdef pystr(string x):
    cdef bytes s = x.c_str()
    if _pythonMajorVersion == 2:
        # Python 2.x
        return s
    else:
        # Python 3.x
        return s.decode()

cdef np.ndarray[np.double_t, ndim=1] getArray_vector(vector[double]& vec):
    cdef np.ndarray[np.double_t, ndim=1] v = np.empty(vec.size())
    cdef int i
    for i in range(len(v)):
        v[i] = vec[i]
    return v

cdef np.ndarray[np.double_t, ndim=1] getArray_Vec(CxxEigenVec& vec):
    cdef np.ndarray[np.double_t, ndim=1] v = np.empty(vec.size())
    cdef int i
    for i in range(len(v)):
        v[i] = vec.item(i)
    return v

cdef np.ndarray[np.double_t, ndim=2] getArray_Matrix(CxxEigenMatrix& M):
    cdef np.ndarray[np.double_t, ndim=2] v = np.empty((M.rows(), M.cols()))
    cdef int i, j
    for i in range(M.rows()):
        for j in range(M.cols()):
            v[i,j] = M.item(i,j)
    return v

cdef np.ndarray[np.double_t, ndim=1] getArray_MatrixRow(CxxEigenMatrix& M, int i):
    cdef np.ndarray[np.double_t, ndim=1] v = np.empty(M.cols())
    cdef int j
    for j in range(M.cols()):
        v[j] = M.item(i,j)
    return v

cdef np.ndarray[np.double_t, ndim=1] getArray_VecMap(CxxEigenVecMap& vec):
    cdef np.ndarray[np.double_t, ndim=1] v = np.empty(vec.size())
    cdef int i
    for i in range(len(v)):
        v[i] = vec.item(i)
    return v

cdef np.ndarray[np.double_t, ndim=2] getArray_MatrixMap(CxxEigenMatrixMap& M):
    cdef np.ndarray[np.double_t, ndim=2] v = np.empty((M.rows(), M.cols()))
    cdef int i, j
    for i in range(M.rows()):
        for j in range(M.cols()):
            v[i,j] = M.item(i,j)
    return v


cdef class LoggerCallback:
    """
    A wrapper for functions that are used to extract information from a
    FlameSolver object at specific points during the integration, e.g. to save
    periodic output files.
    """
    def __cinit__(self, func):
        """
        :param func:
            A callable object that takes the default output file name as an
            argument.
        """
        self.callback = new CxxLoggerCallback(logger_func_callback, <void*>self)
        self.func = func
        self.exception = None

    def __dealloc__(self):
        del self.callback

    def eval(self, name, flag):
        self.func(name, flag)


cdef void logger_func_callback(const string& name, int flag,
                               void* obj, void** err) noexcept nogil:
    """
    This function is called from C/C++ to evaluate a `LoggerCallback` object
    *obj*. If an exception occurs while evaluating the function, the Python
    exception info is saved in the two-element array *err*.
    """
    with gil:
        try:
            (<LoggerCallback>obj).eval(pystr(name), flag)
        except BaseException as e:
            exc_type, exc_value, exc_traceback = sys.exc_info()

            # Stash the exception info to prevent it from being garbage collected
            (<LoggerCallback>obj).exception = exc_type, exc_value, exc_traceback
            err[0] = <void*>exc_type
            err[1] = <void*>exc_value
            err[2] = <void*>exc_traceback


cdef class IntegratorCallback:
    """
    A wrapper for functions that are evaluate a function of the form
    z = f(x, t, U, T, Y) where x, t, U, T and z are scalars, and Y is a vector.
    """
    def __cinit__(self, func):
        """
        :param func:
            A callable object with the signature
            `float = f(float, float, ndarray)`
        """
        self.callback = new CxxIntegratorCallback(integrator_func_callback,
                                                  <void*>self)
        self.func = func
        self.exception = None

    def __dealloc__(self):
        del self.callback

    def eval(self, x, t, U, T, Y):
        return self.func(x, t, U, T, Y)


cdef double integrator_func_callback(double x, double t, double U, double T,
                                     CxxEigenVec& y, void* obj, void** err) noexcept nogil:
    """
    This function is called from C/C++ to evaluate a `IntegratorCallback` object
    *obj*. If an exception occurs while evaluating the function, the Python
    exception info is saved in the two-element array *err*.
    """
    with gil:
        try:
            return (<IntegratorCallback>obj).eval(x, t, U, T, getArray_Vec(y))
        except BaseException as e:
            exc_type, exc_value, exc_traceback = sys.exc_info()

            # Stash the exception info to prevent it from being garbage collected
            (<IntegratorCallback>obj).exception = exc_type, exc_value, exc_traceback
            err[0] = <void*>exc_type
            err[1] = <void*>exc_value
            err[2] = <void*>exc_traceback
            return np.nan

def addCanteraDirectory(dirname):
    CxxAddCanteraDirectory(stringify(dirname))


def _speciesCollisionProperties(gas, name):
    """(index, collision diameter [m], molecular mass [kg/molecule]) for *name*."""
    k = gas.species_index(name)
    transport = gas.species(k).transport
    if transport is None or transport.diameter is None:
        raise ValueError("Species '%s' has no transport data (collision"
                         " diameter) in the mechanism." % name)
    d = transport.diameter
    m = gas.molecular_weights[k] / cantera.avogadro
    return k, d, m


def _sutherlandCoefficients(gas, given):
    """Per-species Sutherland (As [Pa*s/K^0.5], Ts [K]) in mechanism order.

    Species in *given* ({name: (As, Ts)}) use those values; the others are
    fitted to Cantera's pure-species viscosity over 300-3000 K, linearising
    mu = As*sqrt(T)/(1 + Ts/T) as sqrt(T)/mu = 1/As + (Ts/As)/T.
    """
    given = given or {}
    unknown = set(given) - set(gas.species_names)
    if unknown:
        raise ValueError("Chemistry.sutherlandCoefficients: species %s not in"
                         " the mechanism." % sorted(unknown))
    missing = [name for name in gas.species_names if name not in given]
    fitted = {}
    if missing:
        state = gas.TPY
        transportModel = gas.transport_model
        gas.transport_model = 'mixture-averaged'
        Ts = np.linspace(300.0, 3000.0, 28)
        mu = []
        for T in Ts:
            gas.TP = T, state[1]
            mu.append(gas.species_viscosities)
        mu = np.array(mu)
        gas.transport_model = transportModel
        gas.TPY = state
        for name in missing:
            b, a = np.polyfit(1.0 / Ts, np.sqrt(Ts) / mu[:, gas.species_index(name)], 1)
            fitted[name] = (1.0 / a, b / a)
        print("Warning: Sutherland coefficients fitted to Cantera viscosity"
              " for: %s" % ', '.join(missing))
    coeffs = [given[n] if n in given else fitted[n] for n in gas.species_names]
    return [float(c[0]) for c in coeffs], [float(c[1]) for c in coeffs]


def writelog(text):
    CxxSingletonLogfile.write(stringify(text))


cdef int _setParticleOptions(CxxParticleOptions* opts, particles, gas, general,
                             int offset) except -1:
    """
    Fill *opts* from the :class:`Particles` options *particles* of one
    population, whose moment rows start at row *offset* of the moment block.
    """
    bimodal = particles.model == 'bimodal'
    opts.bimodal = bimodal
    opts.offset = offset
    opts.fractalDimension = particles.fractalDimension
    opts.primaryDiameter = particles.primaryDiameter or 0.0
    if particles.sintering is not None:
        if not bimodal:
            raise ValueError("Particles.sintering requires model = 'bimodal'.")
        opts.sintering = True
        opts.sinterA, opts.sinterTa = [float(v) for v in particles.sintering]
    if bimodal:
        # Fixed rows N1, N2, M2, A2 of a single material
        if particles.nMoments:
            raise ValueError("Particles(model='bimodal') has its own 4 moments;"
                             " leave nMoments unset.")
        unsupported = [name for name, value in (
            ('energy', particles.energy),
            ('surfaceReactions', particles.surfaceReactions),
            ('evaporation', particles.evaporation),
            ('primaryDiameter', particles.primaryDiameter))
            if value]
        if unsupported:
            raise ValueError("Particles(model='bimodal') does not support %s."
                             % ', '.join(unsupported))
        nucleation = particles.nucleation
        if (nucleation is None or nucleation.precursorSpecies.value or
                nucleation.kelvinLimit.value or not
                (nucleation.collisionSpeciesA.value or
                 nucleation.conversionSpecies.value)):
            raise ValueError("Particles(model='bimodal') requires nucleation"
                             " by collision and/or monomer conversion (no CNT,"
                             " no kelvinLimit).")
        opts.nMoments = 4
    else:
        # The particle enthalpy is an extra moment after N, mM, mO
        if particles.energy and particles.nMoments != 3:
            raise ValueError("particles.energy requires nMoments = 3.")
        opts.nMoments = particles.nMoments + (1 if particles.energy else 0)
    opts.momentDiffusivity = particles.momentDiffusivity
    opts.momentBCLeft = particles.momentBCLeft
    opts.momentBCRight = particles.momentBCRight

    # Particle material: metal + oxygen, densities of its phases
    metal = particles.metal
    if opts.nMoments > 0 and metal not in gas.element_names:
        raise ValueError("particles.metal: element '%s' is not in the"
                         " mechanism." % metal)
    phases = [(float(p[0]), float(p[1])) for p in particles.phases]
    if bimodal:
        if len(phases) != 1 or phases[0][0] < 0 or phases[0][1] <= 0:
            raise ValueError("Particles(model='bimodal'): phases must be the"
                             " single particle material, [(O/metal ratio,"
                             " density)]; got %r." % (phases,))
    elif (not phases or phases[0][0] != 0.0 or
            any(b[0] <= a[0] for a, b in zip(phases, phases[1:])) or
            any(rho <= 0 for _, rho in phases)):
        raise ValueError("particles.phases must be (O/metal ratio, density"
                         "[, species]) entries with ascending ratios starting"
                         " at 0 (pure metal) and positive densities; got %r."
                         % (phases,))
    opts.phaseRatio = [x for x, _ in phases]
    opts.phaseDensity = [rho for _, rho in phases]
    opts.metalWeight = cantera.Element(metal).weight
    opts.oxygenWeight = cantera.Element('O').weight

    # Particle energy: enthalpy tables of the phases [J per kmol metal]
    opts.thermalAccommodation = particles.thermalAccommodation
    opts.radiationAbsorption = particles.radiationAbsorption
    opts.radiationTsurr = particles.radiationTsurr
    evaporation = (particles.evaporation and
                   len(particles.condensationSpecies) > 0)
    kelvinLimit = (particles.nucleation is not None and
                   particles.nucleation.kelvinLimit.value)
    if particles.energy or evaporation or kelvinLimit:
        if any(len(p) < 3 or not p[2] for p in particles.phases):
            raise ValueError("particles.phases: with energy = True,"
                             " evaporation = True or nucleation.kelvinLimit"
                             " = True every phase needs its condensed"
                             " species, as (ratio, density, [species]).")
        Tgrid = np.arange(200.0, 5000.0 + 1.0, 2.0)
        table, gibbs = _phaseEnthalpyTable(particles.thermoFile,
                                           [list(p[2]) for p in particles.phases],
                                           opts.phaseRatio, metal, Tgrid)
        opts.particleThermoT = list(Tgrid)
        opts.phaseEnthalpy = list(table.ravel())
    if particles.energy:
        if general.chemistryIntegrator != 'cvode':
            print("Warning: the particle energy moment relaxes on ~us time"
                  " scales; use chemistryIntegrator='cvode'.")
    opts.coagulation = particles.coagulation
    opts.coagulationEnhancement = particles.coagulationEnhancement
    opts.minParticleDiameter = particles.minParticleDiameter

    surfReactant, surfProduct = [], []
    surfA, surfTa, surfDeltaH = [], [], []
    surfDeltaM, surfDeltaO = [], []
    surfDiameter = []
    for reaction in particles.surfaceReactions:
        dM, dO = reaction.particleChange(gas, metal)
        if dO != 0 and particles.nMoments < 3:
            raise ValueError(
                "Particles.surfaceReactions: '%s -> %s' changes the"
                " particle's oxygen content, which requires nMoments = 3."
                % (reaction.reactant.value, reaction.product.value))
        surfReactant.append(gas.species_index(reaction.reactant.value))
        if reaction.product.value is None:
            surfProduct.append(-1)
        else:
            surfProduct.append(gas.species_index(reaction.product.value))
        surfA.append(reaction.A.value)
        surfTa.append(reaction.Ta.value)
        surfDeltaH.append(reaction.deltaH.value * 1000.0) # [J/kmol]
        if (particles.surfaceReactionHeat == 'thermo' and
                reaction.deltaH.value != 0.0):
            raise ValueError(
                "Particles.surfaceReactions: '%s -> %s' has deltaH = %g J/mol,"
                " but with surfaceReactionHeat = 'thermo' the reaction heat"
                " follows from the thermochemistry; set deltaH = 0 or"
                " surfaceReactionHeat = 'prescribed'."
                % (reaction.reactant.value, reaction.product.value,
                   reaction.deltaH.value))
        surfDeltaM.append(dM)
        surfDeltaO.append(dO)
        if particles.surfaceCollisionLimit:
            surfDiameter.append(_speciesCollisionProperties(
                gas, reaction.reactant.value)[1])
        else:
            surfDiameter.append(0.0)
    opts.surfReactant = surfReactant
    opts.surfProduct = surfProduct
    opts.surfA = surfA
    opts.surfTa = surfTa
    opts.surfDeltaH = surfDeltaH
    opts.surfPrescribedHeat = (particles.surfaceReactionHeat == 'prescribed')
    opts.surfDeltaM = surfDeltaM
    opts.surfDeltaO = surfDeltaO
    opts.surfCollisionLimit = particles.surfaceCollisionLimit
    opts.surfDiameter = surfDiameter

    condSpecies, condDiameter = [], []
    condDeltaM, condDeltaO = [], []
    condPhase, condLnPsat, condMolarVolume = [], [], []
    for name in particles.condensationSpecies:
        composition = gas.species(name).composition
        dM = int(composition.get(metal, 0))
        dO = int(composition.get('O', 0))
        if set(composition) - {metal, 'O'} or dM == 0:
            raise ValueError(
                "Particles.condensationSpecies: '%s' must contain the"
                " particle metal '%s' and otherwise only O; found %r." %
                (name, metal, composition))
        if bimodal and abs(dO / dM - phases[0][0]) > 1e-6:
            raise ValueError(
                "Particles.condensationSpecies: '%s' (O/%s = %g) is not of"
                " the bimodal particle material (O/%s = %g)."
                % (name, metal, dO / dM, metal, phases[0][0]))
        if dO != 0 and particles.nMoments < 3 and not bimodal:
            raise ValueError(
                "Particles.condensationSpecies: '%s' contains oxygen,"
                " which requires nMoments = 3." % name)
        k, d, _ = _speciesCollisionProperties(gas, name)
        condSpecies.append(k)
        condDiameter.append(d)
        condDeltaM.append(dM)
        condDeltaO.append(dO)

        # Evaporation: saturation pressure of the molecule over the bulk
        # phase with its O/metal ratio, dM (metal)_phase <-> k(g)
        phase = -1
        if evaporation:
            for i, ratio in enumerate(opts.phaseRatio):
                if abs(dO / dM - ratio) < 1e-6:
                    phase = i
        condPhase.append(phase)
        if phase < 0:
            condMolarVolume.append(0.0)
            if evaporation:
                condLnPsat.append(np.zeros(len(Tgrid)))
                print("Warning: condensation species '%s' (O/%s = %g) has no"
                      " matching particle phase; it does not evaporate." %
                      (name, metal, dO / dM))
            continue
        thermo = gas.species(name).thermo
        gGas = np.array([thermo.h(T) - T * thermo.s(T) for T in Tgrid])
        condLnPsat.append(np.log(gas.reference_pressure) +
                          (dM * gibbs[phase] - gGas) / (cantera.gas_constant * Tgrid))
        condMolarVolume.append(gas.molecular_weights[k] /
                               (opts.phaseDensity[phase] * cantera.avogadro))
    opts.condSpecies = condSpecies
    opts.condDiameter = condDiameter
    opts.condDeltaM = condDeltaM
    opts.condDeltaO = condDeltaO
    opts.evaporation = evaporation
    opts.condPhase = condPhase
    opts.condLnPsat = list(np.ravel(condLnPsat)) if evaporation else []
    opts.condMolarVolume = condMolarVolume
    sigmaA, sigmaB = particles.surfaceTension
    opts.surfaceTensionA = sigmaA
    opts.surfaceTensionB = sigmaB
    opts.tolmanLength = particles.tolmanLength

    nucleation = particles.nucleation
    opts.nucEfficiency = 1.0
    opts.nucKelvinLimit = kelvinLimit
    if nucleation is not None:
        nucleation.validate(gas, metal)

        nucSpeciesA, nucSpeciesB = [], []
        nucStoichA, nucStoichB = [], []
        nucMassPerEvent, nucOxygenMassPerEvent = [], []
        nucCollisionPrefactor = []
        nucAtomsPerEvent = []
        stoichA = nucleation.stoichA.value
        stoichB = nucleation.stoichB.value
        for nameA, nameB in zip(nucleation.collisionSpeciesA.value,
                                nucleation.collisionSpeciesB.value):
            kA, dA, mA = _speciesCollisionProperties(gas, nameA)
            kB, dB, mB = _speciesCollisionProperties(gas, nameB)
            WA = gas.molecular_weights[kA]
            WB = gas.molecular_weights[kB]

            dAB = 0.5 * (dA + dB)
            muAB = mA * mB / (mA + mB)
            # Convert kmol/m^3 concentrations to molecule/m^3 and the
            # resulting event rate back to kmol/m^3/s.
            prefactor = (np.pi * dAB**2 *
                         np.sqrt(8.0 * cantera.boltzmann / (np.pi * muAB)) *
                         cantera.avogadro)

            nucSpeciesA.append(kA)
            nucSpeciesB.append(kB)
            nucStoichA.append(stoichA)
            nucStoichB.append(stoichB)
            nucCollisionPrefactor.append(prefactor)
            # Always derived, never user-specified: this is what preserves
            # the exact invariant sum(Y) + mM + mO == 1.
            nucMassPerEvent.append(stoichA * WA + stoichB * WB)
            nucOxygenMassPerEvent.append(
                (stoichA * gas.n_atoms(kA, 'O') + stoichB * gas.n_atoms(kB, 'O')) *
                opts.oxygenWeight)
            nucAtomsPerEvent.append(int(round(
                stoichA * gas.n_atoms(kA, metal) +
                stoichB * gas.n_atoms(kB, metal))))

        if kelvinLimit:
            # Equilibrium pressure of the metal monomer over a nucleus:
            # p_sat over the pure-metal phase (metal(g) <-> metal_phase0),
            # Kelvin factor applied in sourceSystem.cpp
            monomers = [k for k, s in enumerate(gas.species())
                        if s.composition == {metal: 1.0}]
            if not monomers:
                raise ValueError("Particles.nucleation.kelvinLimit: the"
                                 " mechanism has no '%s' monomer species."
                                 % metal)
            kMon = monomers[0]
            thermo = gas.species(kMon).thermo
            gMon = np.array([thermo.h(T) - T * thermo.s(T) for T in Tgrid])
            opts.nucMonomerSpecies = kMon
            opts.nucLnPsatMonomer = list(
                np.log(gas.reference_pressure) +
                (gibbs[0] - gMon) / (cantera.gas_constant * Tgrid))
            opts.nucMonomerVolume = (gas.molecular_weights[kMon] /
                                     (opts.phaseDensity[0] * cantera.avogadro))

        opts.nucAtomsPerEvent = nucAtomsPerEvent
        opts.nucSpeciesA = nucSpeciesA
        opts.nucSpeciesB = nucSpeciesB
        opts.nucStoichA = nucStoichA
        opts.nucStoichB = nucStoichB
        opts.nucMassPerEvent = nucMassPerEvent
        opts.nucOxygenMassPerEvent = nucOxygenMassPerEvent

        convSpecies, convOxygenMass = [], []
        for name in nucleation.conversionSpecies.value:
            k = gas.species_index(name)
            convSpecies.append(k)
            convOxygenMass.append(gas.n_atoms(k, 'O') * opts.oxygenWeight)
        opts.convSpecies = convSpecies
        opts.convOxygenMass = convOxygenMass
        opts.convRate = nucleation.conversionRate.value or 0.0
        if bimodal:
            # One material: every nucleus has the same composition and mass
            # (the mode-1 particle); its diameter follows from the density
            for k in (nucSpeciesA + nucSpeciesB + convSpecies):
                ratio = gas.n_atoms(k, 'O') / gas.n_atoms(k, metal)
                if abs(ratio - phases[0][0]) > 1e-6:
                    raise ValueError(
                        "Particles.nucleation: '%s' (O/%s = %g) is not of the"
                        " bimodal particle material (O/%s = %g)."
                        % (gas.species_name(k), metal, ratio, metal, phases[0][0]))
            masses = nucMassPerEvent + [gas.molecular_weights[k] for k in convSpecies]
            if max(masses) - min(masses) > 1e-9 * max(masses):
                raise ValueError("Particles(model='bimodal'): all nucleation"
                                 " channels must form nuclei of the same mass"
                                 " (the mode-1 particle); got %r kg/kmol." % masses)
            opts.monomerMass = masses[0] / cantera.avogadro
            opts.monomerDiameter = (6.0 * opts.monomerMass /
                                    (np.pi * phases[0][1])) ** (1.0 / 3.0)
        elif (any(nucOxygenMassPerEvent) or any(convOxygenMass)) and particles.nMoments < 3:
            raise ValueError("Particles.nucleation: nucleating species"
                             " containing O require nMoments = 3.")
        opts.nucCollisionPrefactor = nucCollisionPrefactor
        opts.nucEfficiency = nucleation.efficiency.value

        nucPrecursorSpecies = []
        nucPrecursorAtomCount = []
        nucMonomerIndex = -1
        for name in nucleation.precursorSpecies.value:
            k = gas.species_index(name)
            atomCount = int(next(iter(gas.species(k).composition.values())))
            if atomCount == 1:
                nucMonomerIndex = len(nucPrecursorSpecies)
            nucPrecursorSpecies.append(k)
            nucPrecursorAtomCount.append(atomCount)

        opts.nucPrecursorSpecies = nucPrecursorSpecies
        opts.nucPrecursorAtomCount = nucPrecursorAtomCount
        opts.nucMonomerIndex = nucMonomerIndex

        A, B, C = nucleation.antoineCoeffs.value
        opts.nucAntoineA, opts.nucAntoineB, opts.nucAntoineC = A, B, C
        sA, sB = nucleation.surfaceTensionCoeffs.value
        opts.nucSurfaceTensionA, opts.nucSurfaceTensionB = sA, sB
    return 0


cdef class ConfigOptions:
    def __cinit__(self, *args, **kwargs):
        self.opts = new CxxConfigOptions()

    def __dealloc__(self):
        del self.opts

    def apply_options(self):
        cdef CxxConfigOptions* opts = self.opts

        def get(option, default):
            if option is None:
                return default, False
            else:
                return option, True

        # Paths
        opts.outputDir = stringify(self.paths.outputDir)
        if self.paths.logFile is not None:
            CxxSingletonLogfile.open(stringify(self.paths.logFile))

        # General
        G = self.general
        opts.fixedBurnedVal = G.fixedBurnedVal
        opts.fixedLeftLoc = G.fixedLeftLocation
        opts.unburnedLeft = G.unburnedLeft
        opts.fuelLeft = G.fuelLeft
        opts.nThreads = G.nThreads
        opts.cylindricalFlame = G.flameGeometry == 'cylindrical'
        opts.discFlame = G.flameGeometry == 'disc'
        opts.twinFlame = G.twinFlame
        opts.chemistryIntegrator = stringify(G.chemistryIntegrator)
        opts.splittingMethod = stringify(G.splittingMethod)
        opts.setContinuityBC(stringify(G.continuityBC))
        opts.errorStopCount = G.errorStopCount
        opts.stopIfError = G.errorStopCount > 0

        # Chemistry
        opts.gasMechanismFile = stringify(self.chemistry.mechanismFile)
        opts.gasPhaseID = stringify(self.chemistry.phaseID)
        opts.transportModel = stringify(self.chemistry.transportModel)
        opts.kineticsModel = stringify(self.chemistry.kineticsModel)
        opts.transportThreshold = self.chemistry.threshold
        opts.conductivityModel = stringify(self.chemistry.conductivityModel)
        if self.chemistry.conductivityModel == 'sutherland':
            As, Ts = _sutherlandCoefficients(self.gas,
                                             self.chemistry.sutherlandCoefficients)
            opts.sutherlandAs = As
            opts.sutherlandTs = Ts
        if self.chemistry.rateMultiplierFunction is not None:
            opts.rateMultiplierFunctionType = stringify('chebyshev')

        # Initial condition
        IC = self.initialCondition
        cdef np.ndarray[np.double_t, ndim=1] data
        cdef np.ndarray[np.double_t, ndim=2] Y

        data = np.ascontiguousarray(IC.x)
        opts.x_initial = map_vector(&data[0], len(data), 1)

        data = np.ascontiguousarray(IC.T)
        opts.T_initial = map_vector(&data[0], len(data), 1)

        data = np.ascontiguousarray(IC.U)
        opts.U_initial = map_vector(&data[0], len(data), 1)

        data = np.ascontiguousarray(IC.V)
        opts.V_initial = map_vector(&data[0], len(data), 1)

        # Numpy defaults to row major; Eigen is column major
        Y = np.ascontiguousarray(IC.Y.T)
        w, h = Y.shape[0], Y.shape[1]
        opts.Y_initial = map_matrix(&Y[0,0], h, w, h, 1)

        opts.flameType = stringify(IC.flameType)
        opts.pressure = IC.pressure
        opts.quasi2d = IC.flameType == 'quasi2d'

        # Wall flux boundary condition
        if self.wallFlux:
            opts.wallFlux = True
            opts.Tinf = self.wallFlux.Tinf
            opts.Kwall = self.wallFlux.Kwall
        else:
            opts.wallFlux = 0
            opts.Tinf = IC.Tu
            opts.Kwall = 0

        # ignition parameters
        opts.ignition_tStart = self.ignition.tStart
        opts.ignition_duration = self.ignition.duration
        opts.ignition_energy = self.ignition.energy
        opts.ignition_center = self.ignition.center
        opts.ignition_stddev = self.ignition.stddev

        # external heat flux
        opts.alwaysUpdateHeatFlux = self.externalHeatFlux.alwaysUpdate

        # strain rate parameters
        if self.strainParameters.function is not None:
            opts.strainFunctionType = stringify('chebyshev')
        else:
            opts.strainFunctionType = stringify('linear')
            opts.strainRateInitial = self.strainParameters.initial
            opts.strainRateFinal = self.strainParameters.final
            opts.strainRateT0 = self.strainParameters.tStart
            opts.strainRateDt = self.strainParameters.dt

        # Flame position control
        if self.positionControl is not None:
            PC = self.positionControl
            opts.xStagControl = True
            opts.xFlameControl = True
            opts.xFlameInitial = PC.xInitial
            opts.xFlameFinal = PC.xFinal
            opts.xFlameT0 = PC.tStart
            opts.xFlameDt = PC.dt
            opts.xFlameIntegralGain = PC.integralGain
            opts.xFlameProportionalGain = PC.proportionalGain
        else:
            opts.xStagControl = False
            opts.xFlameControl = False

        # Impinging jet: inlet at x = 0, wall at the right end of a fixed domain
        if self.impingingJet is not None:
            IJ = self.impingingJet
            opts.impingingJet = True
            opts.wallTemperature = IJ.wallTemperature
            opts.fixedLeftLoc = True
            opts.setContinuityBC(stringify('wall'))
            opts.massFluxControl = IJ.massFlux is not None
            opts.massFluxTarget = IJ.massFlux or 0.0
            opts.massFluxProportionalGain = IJ.proportionalGain
            opts.massFluxIntegralGain = IJ.integralGain
            Tprofile = IJ.temperatureProfile
            Uprofile = IJ.strainProfile
        else:
            opts.impingingJet = False
            opts.massFluxControl = False
            Tprofile = Uprofile = None

        # Prescribed T / U profiles (ImpingingJet or PrescribedProfiles)
        if self.prescribedProfiles is not None:
            Tprofile = self.prescribedProfiles.temperature
            Uprofile = self.prescribedProfiles.strain
        opts.fixedTemperature = Tprofile is not None
        if opts.fixedTemperature:
            data = np.ascontiguousarray(Tprofile[0], dtype=float)
            opts.Tfixed_x = map_vector(&data[0], len(data), 1)
            data = np.ascontiguousarray(Tprofile[1], dtype=float)
            opts.Tfixed_T = map_vector(&data[0], len(data), 1)
        opts.fixedStrain = Uprofile is not None
        if opts.fixedStrain:
            data = np.ascontiguousarray(Uprofile[0], dtype=float)
            opts.Ufixed_x = map_vector(&data[0], len(data), 1)
            data = np.ascontiguousarray(Uprofile[1], dtype=float)
            opts.Ufixed_U = map_vector(&data[0], len(data), 1)

        # Grid
        opts.centerGridMin = self.grid.centerGridMin
        opts.vtol = self.grid.vtol
        opts.dvtol = self.grid.dvtol
        opts.rmTol = self.grid.rmTol
        opts.dampConst = self.grid.dampConst
        opts.gridMax = self.grid.gridMax
        opts.gridMin = self.grid.gridMin
        opts.uniformityTol = self.grid.uniformityTol
        opts.absvtol = self.grid.absvtol
        opts.boundaryTol = self.grid.boundaryTol
        opts.boundaryTolRm = self.grid.boundaryTolRm
        opts.addPointCount = self.grid.addPointCount
        opts.unstrainedDownstreamWidth = self.grid.unstrainedDownstreamWidth

        # Particles: one block of moment rows per population, in order
        cdef CxxParticleOptions pop
        opts.particles.clear()
        momentAbsTolScale, momentEnforceMin = [], []
        offset = 0
        for particles in self.particleSets:
            pop = CxxParticleOptions()
            _setParticleOptions(&pop, particles, self.gas, self.general, offset)
            opts.particles.push_back(pop)
            for m in range(pop.nMoments):
                # The particle enthalpy (row kH) is signed and in J/kg; the
                # bimodal area A2 [m^2/kg] scales as the mass times the
                # monomer area/mass, 6/(rho_p d1)
                isH = particles.energy and m == 3
                scale = particleEnthalpyTolScale if isH else 1.0
                if pop.bimodal and m == 3:
                    scale = 6.0 / (pop.phaseDensity[0] * pop.monomerDiameter)
                momentAbsTolScale.append(scale)
                momentEnforceMin.append(0 if isH else 1)
            offset += pop.nMoments
        opts.nMoments = offset
        opts.momentAbsTolScale = momentAbsTolScale
        opts.momentEnforceMin = momentEnforceMin

        # Times
        opts.tStart, opts.haveTStart = get(self.times.tStart, 0.0)
        opts.regridTimeInterval = self.times.regridTimeInterval
        opts.regridStepInterval = self.times.regridStepInterval
        opts.outputTimeInterval = self.times.outputTimeInterval
        opts.outputStepInterval = self.times.outputStepInterval
        opts.profileTimeInterval = self.times.profileTimeInterval
        opts.profileStepInterval = self.times.profileStepInterval
        opts.currentStateStepInterval = self.times.currentStateStepInterval
        opts.terminateStepInterval = self.times.terminateStepInterval
        opts.globalTimestep = self.times.globalTimestep
        opts.diffusionTimestepMultiplier = self.times.diffusionTimestepMultiplier

        # Debugging options
        CxxSetDebugParameters(self.debug.adaptation,
                              self.debug.regridding,
                              self.debug.timesteps,
                              self.debug.flameRadiusControl,
                              self.debug.veryVerbose)

        opts.debugSourcePoint = self.debug.sourcePoint
        opts.debugSourceTime = self.debug.sourceTime
        opts.debugStartTime = self.debug.startTime
        opts.debugStopTime = self.debug.stopTime

        # CVODE options
        CVODE = self.cvodeTolerances
        opts.integratorRelTol = CVODE.relativeTolerance
        opts.integratorMomentumAbsTol = CVODE.momentumAbsTol
        opts.integratorEnergyAbsTol = CVODE.energyAbsTol
        opts.integratorSpeciesAbsTol = CVODE.speciesAbsTol
        opts.integratorMinTimestep = CVODE.minimumTimestep

        # QSS integrator options
        QSS = self.qssTolerances
        opts.qss_epsmax = QSS.epsmax
        opts.qss_epsmin = QSS.epsmin
        opts.qss_dtmin = QSS.dtmin
        opts.qss_dtmax = QSS.dtmax
        opts.qss_iterationCount = QSS.iterationCount
        opts.qss_abstol = QSS.abstol
        opts.qss_minval = QSS.minval
        opts.qss_stabilityCheck = QSS.stabilityCheck

        # Output files
        opts.outputProfiles = self.outputFiles.saveProfiles
        opts.outputDebugIntegratorStages = self.outputFiles.debugIntegratorStages

        # Termination Conditions
        TC = self.terminationCondition
        opts.tEnd = TC.tEnd
        opts.tEndMin = TC.tMin
        opts.terminationMeasurement = stringify(TC.measurement if TC.measurement is not None else '')
        if TC.measurement:
            opts.terminationPeriod = TC.steadyPeriod
            opts.terminationTolerance = TC.tolerance
            opts.terminationAbsTol = TC.abstol
            opts.termination_dTdtTol = TC.dTdtTol
            opts.termination_momentsTol = TC.momentsTol
            opts.termination_momentsFloor = TC.momentsFloor


def _phaseEnthalpyTable(thermoFile, phaseSpecies, phaseRatio, metal, Tgrid):
    """
    Enthalpy and Gibbs energy [J per kmol of metal] of each particle phase on
    the temperature grid *Tgrid*, from the condensed species *phaseSpecies*
    (one list per phase) in *thermoFile*, returned as two arrays (nPhases x
    nT). At each temperature the species with the lowest Gibbs energy among
    those whose data range covers it is used (polymorphs, melting); outside
    all ranges, h is extrapolated linearly with cp (g with -s) from the
    nearest range end.
    """
    allSpecies = {s.name: s for s in cantera.Species.list_from_file(thermoFile)}
    table = np.zeros((len(phaseSpecies), len(Tgrid)))
    gibbs = np.zeros((len(phaseSpecies), len(Tgrid)))
    for i, (names, ratio) in enumerate(zip(phaseSpecies, phaseRatio)):
        candidates = []
        for name in names:
            if name not in allSpecies:
                raise ValueError("particles.phases: species '%s' not found in"
                                 " '%s'." % (name, thermoFile))
            sp = allSpecies[name]
            comp = sp.composition
            nM = comp.get(metal, 0.0)
            if (set(comp) - {metal, 'O'} or nM == 0 or
                    abs(comp.get('O', 0.0) / nM - ratio) > 1e-6):
                raise ValueError("particles.phases: species '%s' (%r) does not"
                                 " match the phase's O/%s ratio %g." %
                                 (name, comp, metal, ratio))
            candidates.append((sp.thermo, nM))
        for n, T in enumerate(Tgrid):
            valid = [c for c in candidates if c[0].min_temp <= T <= c[0].max_temp]
            if valid:
                th, nM = min(valid, key=lambda c: (c[0].h(T) - T * c[0].s(T)) / c[1])
                table[i, n] = th.h(T) / nM
                gibbs[i, n] = (th.h(T) - T * th.s(T)) / nM
            else:
                th, nM = min(candidates, key=lambda c: min(abs(T - c[0].min_temp),
                                                           abs(T - c[0].max_temp)))
                Tb = min(max(T, th.min_temp), th.max_temp)
                table[i, n] = (th.h(Tb) + th.cp(Tb) * (T - Tb)) / nM
                gibbs[i, n] = (th.h(Tb) - Tb * th.s(Tb) - th.s(Tb) * (T - Tb)) / nM
        if np.any(np.diff(table[i]) <= 0):
            raise ValueError("particles.phases: enthalpy of phase %d (%r) is not"
                             " increasing with temperature." % (i, names))
    return table, gibbs


cdef np.ndarray[np.double_t, ndim=1] chebyshev1(double x, int N):
    """
    Return the values of the Chebyshev polynomials of the first kind
    evaluated at *x* up to order *N*.
    """
    cdef np.ndarray[np.double_t, ndim=1] T = np.empty(N+1)
    T[0] = 1
    if N == 1:
        return T

    T[1] = x
    if N == 2:
        return T

    cdef int i
    for i in range(1, N-1):
        T[i+1] = 2 * x * T[i] - T[i-1]

    return T


cdef np.ndarray[np.double_t, ndim=1] getChebyshevCoeffs(f, int N, double t0, double t1):
    cdef np.ndarray[np.double_t, ndim=1] a = np.zeros(N)
    cdef np.ndarray[np.double_t, ndim=1] T = np.zeros(N)
    cdef int k, n
    cdef np.ndarray[np.double_t, ndim=1] X = np.array([np.cos(np.pi * (k + 0.5) / N) for k in range(N)])
    cdef double fx, t
    for k in range(N):
        T = chebyshev1(X[k], N)
        t = 0.5 * (X[k] * (t1-t0) + t1 + t0)
        fx = f(t)
        a[0] += 1.0 / N * T[0] * fx
        for n in range(1, N):
            a[n] += 2.0 / N * T[n] * fx
    return a


cdef class FlameSolver:
    def __cinit__(self, *args, **kwargs):
        self.solver = new CxxFlameSolver()

    def __init__(self, options):
        if not isinstance(options, ConfigOptions):
            options = options.evaluate()
        self.options = <ConfigOptions?>options # keep to prevent garbage collection
        self.solver.setOptions(deref(self.options.opts))

        self.strainFunction = options.strainParameters.function
        self.rateMultiplierFunction = options.chemistry.rateMultiplierFunction
        self._updateStrainFunction()

        self.heatLossFunction = options.externalHeatFlux.heatLoss

        self.timeseriesWriter = options.outputFiles.timeSeriesWriter
        self.stateWriter = options.outputFiles.stateWriter

        if self.options.general.interpFile is not None:
            self._setup_interp_data(self.options.initialCondition.interpData)

    def __dealloc__(self):
        del self.solver

    def initialize(self):
        self.solver.initialize()

    def finalize(self):
        self.solver.finalize()

    def step(self):
        if self.strainFunction is not None:
            self._updateStrainFunction()
        if self.rateMultiplierFunction is not None:
            self._updateRateMultiplierFunction()

        try:
            with nogil:
                done = self.solver.step()
        except Exception as e:
            writelog(str(e))
            raise

        return done

    def _setup_interp_data(self, data):
        cdef np.ndarray[np.double_t, ndim=1] r = np.ascontiguousarray(data.r)
        cdef np.ndarray[np.double_t, ndim=1] z = np.ascontiguousarray(data.z)

        cdef np.ndarray[np.double_t, ndim=2] T = np.ascontiguousarray(data.T)
        cdef np.ndarray[np.double_t, ndim=2] vr = np.ascontiguousarray(data.vr)
        cdef np.ndarray[np.double_t, ndim=2] vz = np.ascontiguousarray(data.vz)

        nz, nr = vz.shape[0], vz.shape[1]
        assert T.shape[0] == vr.shape[0] == vz.shape[0] == len(z)
        assert T.shape[1] == vr.shape[1] == vz.shape[1] == len(r)

        self.solver.vzInterp.setup(map_matrix(&vz[0,0], nr, nz, nr, 1),
                                   map_vector(&r[0], nr, 1),
                                   map_vector(&z[0], nz, 1))
        self.solver.vrInterp.setup(map_matrix(&vr[0,0], nr, nz, nr, 1),
                                   map_vector(&r[0], nr, 1),
                                   map_vector(&z[0], nz, 1))
        self.solver.TInterp.setup(map_matrix(&T[0,0], nr, nz, nr, 1),
                                  map_vector(&r[0], nr, 1),
                                  map_vector(&z[0], nz, 1))

    property heatLossFunction:
        def __set__(self, func):
            if func is not None:
                self._heatLossFunction = IntegratorCallback(func)
                self.solver.heatLossFunction = self._heatLossFunction.callback
            else:
                self._heatLossFunction = None
                self.solver.heatLossFunction = NULL
        def __get__(self):
            return self._heatLossFunction.func

    property timeseriesWriter:
        def __set__(self, writer):
            if writer is not None:
                self._timeseriesWriter = LoggerCallback(writer(self, self.options))
                self.solver.timeseriesWriter = self._timeseriesWriter.callback
            else:
                self._timeseriesWriter = None
                self.solver.timeseriesWriter = NULL
        def __get__(self):
            return self._timeseriesWriter.func

    property stateWriter:
        def __set__(self, writer):
            if writer is not None:
                self._stateWriter = LoggerCallback(writer(self, self.options))
                self.solver.stateWriter = self._stateWriter.callback
            else:
                self._stateWriter = None
                self.solver.stateWriter = NULL
        def __get__(self):
            return self._stateWriter.func

    def writeStateFile(self, filename):
        """
        Create an HDF5 output file named *filename* containing the spatial
        profiles of flame at the current time.
        """
        self.stateWriter(filename)

    def writeTimeseriesFile(self, filename):
        """
        Create an HDF5 output file named *filename* containing integral flame
        properties (flame speed, total heat release, flame position, etc.) as
        a function of time, from the start of the simulation up to the current
        time.
        """
        self.timeseriesWriter(filename)

    def _updateStrainFunction(self):
        if self.solver.strainfunc == NULL:
            return
        cdef int N = self.options.general.chebyshevOrder
        cdef np.ndarray[np.double_t, ndim=1] coeffs = np.empty(N+2)
        cdef double t0 = self.solver.tNow
        cdef double t1 = self.solver.tNow + self.solver.dt
        coeffs[0] = t0
        coeffs[1] = t1
        coeffs[2:] = getChebyshevCoeffs(self.strainFunction, N, t0, t1)
        self.solver.strainfunc.setCoefficients(N+2, &coeffs[0])

    def _updateRateMultiplierFunction(self):
        if self.solver.rateMultiplierFunction == NULL:
            return
        cdef int N = self.options.general.chebyshevOrder
        cdef np.ndarray[np.double_t, ndim=1] coeffs = np.empty(N+2)
        cdef double t0 = self.solver.tNow
        cdef double t1 = self.solver.tNow + self.solver.dt
        coeffs[0] = t0
        coeffs[1] = t1
        coeffs[2:] = getChebyshevCoeffs(self.rateMultiplierFunction, N, t0, t1)
        self.solver.rateMultiplierFunction.setCoefficients(N+2, &coeffs[0])

    property tNow:
        def __get__(self):
            return self.solver.tNow

    property dt:
        def __get__(self):
            return self.solver.dt

    property heatReleaseRate:
        def __get__(self):
            return self.solver.getHeatReleaseRate()

    property consumptionSpeed:
        def __get__(self):
            return self.solver.getConsumptionSpeed()

    property flamePosition:
        def __get__(self):
            return self.solver.getFlamePosition()

    property x:
        def __get__(self):
            return getArray_Vec(self.solver.grid.x)

    property gridAlpha:
        def __get__(self):
            return self.solver.grid.alpha

    property gridBeta:
        def __get__(self):
            return self.solver.grid.beta

    property T:
        def __get__(self):
            return getArray_VecMap(self.solver.T)

    property U:
        def __get__(self):
            return getArray_VecMap(self.solver.U)

    property Y:
        def __get__(self):
            return getArray_MatrixMap(self.solver.Y)

    property moments:
        def __get__(self):
            return getArray_MatrixMap(self.solver.moments)

    property nPopulations:
        """Number of particle populations (:class:`Particles` objects)."""
        def __get__(self):
            return self.options.opts.particles.size()

    def populationMoments(self, int i=0):
        """
        Moment rows of particle population *i* (in the order of the
        :class:`Particles` objects in the Config): N, mM[, mO[, H]].
        """
        cdef int offset = self.options.opts.particles.at(i).offset
        cdef int n = self.options.opts.particles.at(i).nMoments
        return self.moments[offset:offset+n]

    def numberDensity(self, int i=0):
        """
        Particle number density [particles/m^3] of population *i*, derived
        from its N moment (transported internally as kmol of particles per
        kg of gas -- consistent with the kmol convention used for gas
        species) and the local gas density. This is purely a unit conversion
        of already-computed state; the underlying transport/source terms are
        unchanged.
        """
        moments = self.populationMoments(i)
        if len(moments) == 0:
            raise AttributeError(
                "numberDensity is unavailable: particle population %d has"
                " no moments" % i)
        return moments[0, :] * self.rho * cantera.avogadro

    property nSpec:
        def __get__(self):
            return self.solver.nSpec

    property nMoments:
        def __get__(self):
            return self.solver.nMoments

    property V:
        def __get__(self):
            return getArray_Vec(self.solver.convectionSystem.V)

    property a:
        def __get__(self):
            return self.solver.strainfunc.a(self.solver.tNow)

    property dadt:
        def __get__(self):
            return self.solver.strainfunc.dadt(self.solver.tNow)

    property terminationCondition:
        def __get__(self):
            return self.solver.terminationCondition

    property qDot:
        def __get__(self):
            return getArray_Vec(self.solver.qDot)

    property rho:
        def __get__(self):
            return getArray_Vec(self.solver.rho)

    def particleDiameter(self, int i=0):
        """
        Mean single-particle diameter [m] of population *i*, implied by its
        N, mM, mO moments.
        """
        return getArray_Matrix(self.solver.particleDiameter)[i]

    def particleOxygenRatio(self, int i=0):
        """
        Particle-phase O/metal atomic ratio of population *i*, from its mM
        and mO moments. 0 where no metal is present, or for pure-metal
        particles (``nMoments`` < 3).
        """
        moments = self.populationMoments(i)
        if len(moments) < 2:
            raise AttributeError(
                "particleOxygenRatio is unavailable: particle population %d"
                " has nMoments < 2" % i)
        mM = moments[1, :]
        if len(moments) < 3:
            return np.zeros_like(mM)
        nM = mM / self.options.opts.particles.at(i).metalWeight
        nO = moments[2, :] / self.options.opts.particles.at(i).oxygenWeight
        return np.where(mM > 0, nO / np.where(mM > 0, nM, 1.0), 0.0)

    def particleTemperature(self, int i=0):
        """
        Particle temperature [K] of population *i* from its enthalpy moment;
        equal to the gas temperature without it (``Particles.energy`` off) or
        where no particles are present.
        """
        return getArray_Matrix(self.solver.particleTemperature)[i]

    def particleDiffusivity(self, int i=0, int m=0):
        """
        Particle Brownian diffusivity [m^2/s] (Stokes-Einstein-Cunningham) of
        moment *m* of population *i* (the same for all moments of a
        single-mode population; bimodal: m = 0 mode 1, m > 0 mode 2).
        """
        return getArray_Matrix(self.solver.particleDiffusivity)[
            self.options.opts.particles.at(i).offset + m]

    def bimodalGeometry(self, int i=0):
        """
        Derived quantities of bimodal particle population *i* (as in
        ``src/particleUtils.cpp::aggregateGeometry``), as a dict of arrays:
        ``numberDensity1``, ``numberDensity2`` [1/m^3] of the modes; of the
        mode-2 aggregates ``primaryDiameter`` d_pp = 6 v/a [m],
        ``primaryCount`` n_p = a^3/(36 pi v^2), ``collisionDiameter`` d_pp
        n_p^(1/Df) [m] and ``volumeDiameter2`` (6 v/pi)^(1/3) [m]; and
        ``massMeanDiameter`` [m], the mass-weighted mean of the mode-1
        diameter and the mode-2 volume-equivalent diameter. 0 where a mode
        is empty.
        """
        N1, N2, M2, A2 = self.populationMoments(i)
        rhoP = self.options.opts.particles.at(i).phaseDensity[0]
        m1 = self.options.opts.particles.at(i).monomerMass
        d1 = self.options.opts.particles.at(i).monomerDiameter
        Df = self.options.opts.particles.at(i).fractalDimension
        NA = cantera.avogadro
        # as src/particleUtils.cpp::bimodalAggregate: at least one aggregate
        # per m^3, two monomers per aggregate, area between those of the
        # volume-equivalent sphere and of the unsintered monomers
        have = (N2 * self.rho * NA >= 1.0) & (M2 > 0)
        nPerKg = np.where(have, N2 * NA, 1.0)
        mp = np.where(have, np.maximum(M2 / nPerKg, 2.0 * m1), 0.0)
        v = mp / rhoP
        aSphere = np.pi**(1.0/3.0) * (6.0 * v)**(2.0/3.0)
        aMax = mp / m1 * np.pi * d1**2
        a = np.maximum(np.minimum(np.maximum(A2, 0.0) / nPerKg, aMax), aSphere)
        aSafe = np.where(have, a, 1.0)
        vSafe = np.where(have, v, 1.0)
        dpp = np.where(have, 6.0 * v / aSafe, 0.0)
        npri = np.where(have, np.maximum(aSafe**3 / (36.0 * np.pi * vSafe**2), 1.0), 0.0)
        dv2 = (6.0 * v / np.pi)**(1.0/3.0)
        M1 = np.maximum(N1, 0.0) * NA * m1
        Mtot = M1 + np.maximum(M2, 0.0)
        dMass = np.where(Mtot > 0, (M1 * d1 + np.maximum(M2, 0.0) * dv2) /
                         np.where(Mtot > 0, Mtot, 1.0), 0.0)
        return {'numberDensity1': N1 * self.rho * NA,
                'numberDensity2': N2 * self.rho * NA,
                'primaryDiameter': dpp,
                'primaryCount': npri,
                'collisionDiameter': dpp * npri**(1.0 / Df),
                'volumeDiameter2': dv2,
                'massMeanDiameter': dMass}

    property splitConstConv:
        def __get__(self):
            return getArray_Matrix(self.solver.splitConstConv)

    property splitConstDiff:
        def __get__(self):
            return getArray_Matrix(self.solver.splitConstDiff)

    property splitConstProd:
        def __get__(self):
            return getArray_Matrix(self.solver.splitConstProd)

    property dUdtDiff:
        def __get__(self):
            return getArray_MatrixRow(self.solver.ddtDiff, 0)

    property dUdtConv:
        def __get__(self):
            return getArray_MatrixRow(self.solver.ddtConv, 0)

    property dUdtProd:
        def __get__(self):
            return getArray_MatrixRow(self.solver.ddtProd, 0)

    property dTdtDiff:
        def __get__(self):
            return getArray_MatrixRow(self.solver.ddtDiff, 1)

    property dTdtConv:
        def __get__(self):
            return getArray_MatrixRow(self.solver.ddtConv, 1)

    property dTdtProd:
        def __get__(self):
            return getArray_MatrixRow(self.solver.ddtProd, 1)

    property dTdtCross:
        def __get__(self):
            return getArray_MatrixRow(self.solver.ddtCross, 1)

    property dYdtDiff:
        def __get__(self):
            return getArray_Matrix(self.solver.ddtDiff)[2:2+self.solver.nSpec]

    property dYdtConv:
        def __get__(self):
            return getArray_Matrix(self.solver.ddtConv)[2:2+self.solver.nSpec]

    property dYdtProd:
        def __get__(self):
            return getArray_Matrix(self.solver.ddtProd)[2:2+self.solver.nSpec]

    property dYdtCross:
        def __get__(self):
            return getArray_Matrix(self.solver.ddtCross)[2:2+self.solver.nSpec]

    property dWdt:
        def __get__(self):
            return getArray_Vec(self.solver.convectionSystem.dWdt)

    property drhodt:
        def __get__(self):
            return getArray_Vec(self.solver.drhodt)

    property sumcpj:
        def __get__(self):
            return getArray_Vec(self.solver.sumcpj)

    property Tleft:
        def __get__(self):
            return self.solver.Tleft

    property Yleft:
        def __get__(self):
            return getArray_Vec(self.solver.Yleft)

    property dWdx:
        def __get__(self):
            return getArray_Vec(self.solver.convectionSystem.utwSystem.dWdx)

    property dTdx:
        def __get__(self):
            return getArray_Vec(self.solver.convectionSystem.utwSystem.dTdx)

    property wdot:
        def __get__(self):
            return getArray_Matrix(self.solver.wDot)

    property rhoD:
        def __get__(self):
            return getArray_Matrix(self.solver.rhoD)

    property cp:
        def __get__(self):
            return getArray_Vec(self.solver.cp)

    property mu:
        def __get__(self):
            return getArray_Vec(self.solver.mu)

    property k:
        def __get__(self):
            return getArray_Vec(self.solver.k)

    property W:
        def __get__(self):
            return getArray_Vec(self.solver.W)

    property Wmx:
        def __get__(self):
            return getArray_Vec(self.solver.Wmx)

    property cfp:
        def __get__(self):
            return getArray_Vec(self.solver.grid.cfp)

    property cf:
        def __get__(self):
            return getArray_Vec(self.solver.grid.cf)

    property cfm:
        def __get__(self):
            return getArray_Vec(self.solver.grid.cfm)

    property hh:
        def __get__(self):
            return getArray_Vec(self.solver.grid.hh)

    property rphalf:
        def __get__(self):
            return getArray_Vec(self.solver.grid.rphalf)

    property jFick:
        def __get__(self):
            return getArray_Matrix(self.solver.jFick)

    property jSoret:
        def __get__(self):
            return getArray_Matrix(self.solver.jSoret)

    property jCorr:
        def __get__(self):
            return getArray_Vec(self.solver.jCorr)
