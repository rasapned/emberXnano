#cython: embedsignature=True, language_level=3

from libcpp.vector cimport vector
from libcpp.string cimport string
from libcpp cimport bool as cbool
from cpython import bool as pybool

import numpy as np
cimport numpy as np

cdef extern from "eigen_utils.h":
    cdef cppclass CxxEigenVecMap "VecMap":
        double& item "operator()" (int)
        int size()
        void resize(int)

    cdef cppclass CxxEigenVec "dvec":
        double& item "operator()" (int)
        int size()
        void resize(int)

    cdef cppclass CxxEigenMatrix "dmatrix":
        double& item "operator()" (int, int)
        int rows()
        int cols()
        void resize(int, int)

    cdef cppclass CxxEigenMatrixMap "MatrixMap":
        double& item "operator()" (int, int)
        int rows()
        int cols()
        void resize(int, int)


    # Technically, these functions return Map<...> objects, but it's better
    # if Cython doesn't know about that.
    cdef CxxEigenVec map_vector(double*, int, int)
    cdef CxxEigenMatrix map_matrix(double*, int, int, int, int)


cdef extern from "chemistry0d.h":
    cdef void CxxAddCanteraDirectory "Cantera::addDirectory" (string&)

cdef extern from "readConfig.h":
    const double particleEnthalpyTolScale

    cdef cppclass CxxParticleOptions "ParticleOptions":
        CxxParticleOptions()
        size_t offset, nMoments
        cbool bimodal
        double monomerMass, monomerDiameter
        double fractalDimension
        cbool sintering
        double sinterA, sinterTa
        double primaryDiameter
        double momentDiffusivity, momentBCLeft, momentBCRight

        vector[double] phaseRatio, phaseDensity
        double metalWeight, oxygenWeight
        cbool coagulation
        double minParticleDiameter
        vector[int] nucSpeciesA, nucSpeciesB
        vector[int] nucStoichA, nucStoichB
        vector[double] nucMassPerEvent, nucOxygenMassPerEvent
        vector[double] nucCollisionPrefactor
        vector[int] convSpecies
        vector[double] convOxygenMass
        double convRate

        vector[int] surfReactant, surfProduct
        vector[double] surfA, surfTa
        vector[int] surfDeltaM, surfDeltaO
        cbool surfCollisionLimit
        vector[double] surfDiameter

        vector[int] condSpecies
        vector[double] condDiameter
        vector[int] condDeltaM, condDeltaO
        cbool evaporation
        vector[int] condPhase
        vector[double] condLnPsat, condMolarVolume
        double surfaceTensionA, surfaceTensionB
        double tolmanLength
        double coagulationEnhancement
        double nucEfficiency
        cbool nucKelvinLimit
        int nucMonomerSpecies
        vector[int] nucAtomsPerEvent
        vector[double] nucLnPsatMonomer
        double nucMonomerVolume

        vector[double] particleThermoT, phaseEnthalpy
        double thermalAccommodation, radiationAbsorption, radiationTsurr
        vector[double] surfDeltaH
        cbool surfPrescribedHeat

        vector[int] nucPrecursorSpecies
        vector[int] nucPrecursorAtomCount
        int nucMonomerIndex
        double nucAntoineA, nucAntoineB, nucAntoineC
        double nucSurfaceTensionA, nucSurfaceTensionB

    cdef cppclass CxxConfigOptions "ConfigOptions":
        void setContinuityBC(string&)
        void setLogFile(string&)

        string outputDir
        cbool fixedBurnedVal, fixedLeftLoc, twinFlame
        int continuityBC
        cbool cylindricalFlame, discFlame, unburnedLeft, fuelLeft
        string flameType, flameGeometry
        int regridStepInterval, outputStepInterval, profileStepInterval
        int currentStateStepInterval, terminateStepInterval
        double regridTimeInterval, outputTimeInterval, profileTimeInterval
        double globalTimestep, diffusionTimestepMultiplier

        string splittingMethod, chemistryIntegrator, rateMultiplierFunctionType
        double integratorRelTol, integratorMomentumAbsTol, integratorEnergyAbsTol
        double integratorSpeciesAbsTol, integratorMinTimestep

        double qss_epsmax, qss_epsmin, qss_dtmin, qss_dtmax
        int qss_iterationCount
        double qss_abstol, qss_minval
        cbool qss_stabilityCheck

        string gasMechanismFile, gasPhaseID, transportModel, kineticsModel
        double transportThreshold
        string conductivityModel
        vector[double] sutherlandAs, sutherlandTs

        double pressure

        string strainFunctionType
        double strainRateInitial, strainRateFinal, strainRateDt, strainRateT0

        CxxEigenVec x_initial, T_initial, U_initial, V_initial
        CxxEigenMatrix Y_initial

        cbool quasi2d
        string interpFile

        cbool wallFlux
        double Tinf, Kwall

        double ignition_tStart, ignition_duration, ignition_energy
        double ignition_center, ignition_stddev
        cbool alwaysUpdateHeatFlux

        double vtol, dvtol, rmTol, dampConst, gridMin, gridMax
        double uniformityTol, absvtol
        double boundaryTol, boundaryTolRm, unstrainedDownstreamWidth
        int addPointCount

        double tStart, tEnd, tEndMin
        cbool haveTStart

        int gridAlpha
        int gridBeta

        cbool outputProfiles

        int debugSourcePoint
        double debugSourceTime, debugStartTime, debugStopTime
        cbool outputDebugIntegratorStages

        string terminationMeasurement
        double terminationTolerance, terminationAbsTol, terminationPeriod
        double termination_dTdtTol
        double termination_momentsTol
        double termination_momentsFloor

        int errorStopCount
        cbool stopIfError
        int nThreads

        int outputFileNumber
        cbool fileNumberOverride

        double centerGridMin

        vector[CxxParticleOptions] particles
        int nMoments
        vector[double] momentAbsTolScale
        vector[int] momentEnforceMin

        cbool xFlameControl
        double xFlameInitial, xFlameFinal, xFlameDt, xFlameT0
        double xFlameIntegralGain, xFlameProportionalGain

        cbool xStagControl
        double xStag

        cbool impingingJet
        double wallTemperature
        cbool fixedTemperature
        CxxEigenVec Tfixed_x, Tfixed_T
        cbool fixedStrain
        CxxEigenVec Ufixed_x, Ufixed_U
        cbool massFluxControl
        double massFluxTarget, massFluxProportionalGain, massFluxIntegralGain


cdef extern from "debugUtils.h":
    cdef cbool CxxSetDebugParameters "debugParameters::setParameters" (cbool, cbool, cbool, cbool, cbool)
    cdef cppclass CxxLogFile "LogFile":
        void open(string)
        void write(string&)
    cdef CxxLogFile CxxSingletonLogfile "logFile"


cdef extern from "grid.h":
    cdef cppclass CxxOneDimGrid "OneDimGrid":
        CxxEigenVec x
        int alpha
        int beta
        CxxEigenVec cfp, cf, cfm, hh, rphalf


cdef extern from "quasi2d.h":
    cdef cppclass CxxBilinearInterpolator "BilinearInterpolator":
        void setup(CxxEigenMatrix data, CxxEigenVec, CxxEigenVec)


cdef extern from "scalarFunction.h":
    cdef cppclass CxxScalarFunction "ScalarFunction":
        void setCoefficients(int, double*)
        double a(double)
        double dadt(double)


cdef extern from "callback.h":
    ctypedef void (*logger_callback_wrapper)(string&, int, void*, void**)
    ctypedef double (*integrator_callback_wrapper)(double, double, double, double, CxxEigenVec&, void*, void**)
    cdef int translate_callback_exception()

    cdef cppclass CxxLoggerCallback "LoggerCallback":
        CxxLoggerCallback(logger_callback_wrapper, void*)
        void eval(string&) except +translate_callback_exception with gil

    cdef cppclass CxxIntegratorCallback "IntegratorCallback":
        CxxIntegratorCallback(integrator_callback_wrapper, void*)
        double eval(double, double, double, double, CxxEigenVec&) except +translate_callback_exception with gil

cdef extern from "convectionSystem.h":
    cdef cppclass CxxConvectionSystemUTW "ConvectionSystemUTW":
        CxxEigenVec dWdx
        CxxEigenVec dTdx

    cdef cppclass CxxConvectionSystem "ConvectionSystemSplit":
        CxxEigenVec V
        CxxEigenVec dWdt
        CxxConvectionSystemUTW utwSystem


cdef extern from "flameSolver.h":
    cdef cppclass CxxFlameSolver "FlameSolver":
        void setOptions(CxxConfigOptions&) except +
        void initialize() except +
        void finalize() except +
        int step() except +translate_callback_exception nogil

        double getHeatReleaseRate() except +
        double getConsumptionSpeed() except +
        double getFlamePosition() except +

        CxxScalarFunction* strainfunc
        CxxScalarFunction* rateMultiplierFunction

        CxxLoggerCallback* stateWriter
        CxxLoggerCallback* timeseriesWriter
        CxxIntegratorCallback* heatLossFunction

        CxxBilinearInterpolator* vzInterp
        CxxBilinearInterpolator* vrInterp
        CxxBilinearInterpolator* TInterp

        double tNow, dt
        double terminationCondition

        CxxOneDimGrid grid
        CxxConvectionSystem convectionSystem

        CxxEigenVecMap T
        CxxEigenVecMap U
        CxxEigenMatrixMap Y
        CxxEigenMatrixMap moments

        size_t nSpec
        size_t nMoments

        double Tleft
        CxxEigenVec Yleft

        CxxEigenMatrix splitConstConv
        CxxEigenMatrix splitConstDiff
        CxxEigenMatrix splitConstProd

        CxxEigenMatrix ddtDiff
        CxxEigenMatrix ddtConv
        CxxEigenMatrix ddtProd
        CxxEigenMatrix ddtCross
        CxxEigenVec drhodt
        CxxEigenVec rho
        CxxEigenVec jCorr
        CxxEigenVec sumcpj
        CxxEigenVec qDot
        CxxEigenMatrix wDot
        CxxEigenVec Wmx
        CxxEigenVec W
        CxxEigenVec mu
        CxxEigenVec k "lambda"
        CxxEigenVec cp
        CxxEigenMatrix cpSpec
        CxxEigenMatrix rhoD
        CxxEigenMatrix Dkt
        CxxEigenMatrix particleDiameter
        CxxEigenMatrix particleTemperature
        CxxEigenMatrix particleDiffusivity
        CxxEigenMatrix hk
        CxxEigenMatrix jFick
        CxxEigenMatrix jSoret


cdef class LoggerCallback:
    cdef CxxLoggerCallback* callback
    cdef object exception
    cdef object solver
    cdef object func

cdef class IntegratorCallback:
    cdef CxxIntegratorCallback* callback
    cdef object exception
    cdef object solver
    cdef object func

cdef class ConfigOptions:
    cdef CxxConfigOptions* opts

cdef class FlameSolver:
    cdef ConfigOptions options
    cdef CxxFlameSolver* solver
    cdef object strainFunction
    cdef object rateMultiplierFunction
    cdef object strainInterpPoints
    cdef LoggerCallback _stateWriter
    cdef LoggerCallback _timeseriesWriter
    cdef IntegratorCallback _heatLossFunction


    # usedby the GUI
    cdef public object lock
    cdef public object progress
