# Core sources, shared by the AZURE2 executable and the _azure2 Python module.
set(AZURE2_CORE_SOURCES AChannel.cpp CoulFunc.cpp CoulombWavesAt.cpp ChannelTable.cpp InputFiles.cpp GenMatrixFunc.cpp
ALevel.cpp LevelInputs.cpp LevelState.cpp LevelStateFill.cpp ObservedLevelTable.cpp PathwayTable.cpp CompoundSystem.cpp CompoundSystemSetUp.cpp CaptureAyRequests.cpp AngCoeff.cpp
AMatrixFunc.cpp AMatrixFuncTBar.cpp AMatrixFuncAdjoint.cpp  DoubleFactorial.cpp EigenFunc.cpp  NFIntegral.cpp
ECIntegral.cpp ECTable.cpp ECAmplitudeCache.cpp MatrixInv.cpp Profile.cpp ChannelSpace.cpp
PPair.cpp AZURECalc.cpp AZURECalcGradient.cpp AZURECalcJacobian.cpp AZURECalcNuisance.cpp AZURECalcPool.cpp AZURECalcOutput.cpp AZURECalcDiagnostics.cpp AZURECalcXErrors.cpp EffectiveVariance.cpp Objective.cpp
ReactionRate.cpp AZUREMain.cpp RunSetUp.cpp ProgramFit.cpp RunOutputs.cpp
Fitters.cpp FitEvaluations.cpp FitMigrad.cpp MigradSeed.cpp FitLeastSquares.cpp FitNLopt.cpp FitErrors.cpp
WorkingCopy.cpp WorkingCopyFill.cpp DataCovariance.cpp ShftFunc.cpp ScatteringLength.cpp ModelData.cpp LevelTransforms.cpp LevelParameterVector.cpp GammaDecayMap.cpp IsospinTies.cpp IsospinFormal.cpp GradFreeMask.cpp
RMatrixFunc.cpp AZUREOutput.cpp    TargetEffect.cpp
AZUREParams.cpp ParameterFileLevels.cpp PosteriorSupport.cpp Unit.cpp SiteObservables.cpp GammaProfileSetup.cpp CompoundSystemBuild.cpp AbundanceSamples.cpp Equation.cpp
JGroup.cpp Config.cpp ProjectOptions.cpp Segment.cpp SegmentLeaves.cpp ModelPass.cpp SampleScatter.cpp CoulombReference.cpp ReferenceTableLeaf.cpp Predictions.cpp CalculationPlan.cpp EnergyPass.cpp IntegratedFermiFunc.cpp
EffectiveCharge.cpp  GSLException.cpp ParameterLimitsManager.cpp
AdaptiveIntegrationGrid.cpp LevelPoles.cpp AdaptiveExtrapolation.cpp AZUREGrad.cpp AZUREGradThm.cpp GradEnergyTasks.cpp ThmFunc.cpp
DataOutputFiles.cpp CommandLineValues.cpp
DataCheckFiles.cpp
DataCovarianceGroups.cpp
TargetSetup.cpp
TargetStopping.cpp
StoppingScale.cpp
ApparatusParameters.cpp AngleScales.cpp SampleSpreads.cpp
MeshPlanner.cpp
MeshSlots.cpp
ExternalCaptureSetup.cpp ECSignatureHash.cpp CaptureColumns.cpp
DataParameters.cpp
HandOver.cpp DiagonalPriors.cpp
TaskScratch.cpp
RunScratch.cpp
RunDiagnostics.cpp
WorkingCopyUnits.cpp NodeTable.cpp DataSet.cpp
PointPass.cpp
PointFold.cpp
TermGridFold.cpp
TargetLayer.cpp
ChannelTables.cpp ChannelRowFill.cpp BreitWigner.cpp BoundaryConditions.cpp NucleusModes.cpp
UnitLegendre.cpp
UnitExternalCapture.cpp
SegmentParameters.cpp
ShiftFrames.cpp
ShiftedFold.cpp
THMMatrixFunc.cpp ThmCotangents.cpp ThmVertexBoundary.cpp ThmNumerics.cpp ThmNorm.cpp ConfigThm.cpp ThmBlockEdits.cpp ThmExperiment.cpp ThmKeys.cpp ThmLineshape.cpp ThmDistortion.cpp ThmDwVertex.cpp ThmFormFactor.cpp ThmAngular.cpp CovarianceBand.cpp PriorCovarianceFile.cpp ParameterLabel.cpp PolarizationFunc.cpp ChannelFunc.cpp CoulombTable.cpp SpinObservableChecks.cpp
ThmReports.cpp
SystemOfCompound.cpp EngineChannelFunctions.cpp ExternalCaptureAmplitudes.cpp ExternalCaptureFinalStates.cpp LineWindow.cpp UposChecks.cpp LevelReport.cpp CompoundSystemChecks.cpp InteriorTermsRow.cpp LevelsOnPotential.cpp LevelsOutOfReach.cpp
LevelInputMessages.cpp ProjectSetup.cpp
RunRequest.cpp)

# Add MCMC sources when MCMC is enabled
if(USE_MCMC)
    list(APPEND AZURE2_CORE_SOURCES AZURECalcMCMC.cpp AZURECalcMCMCPriors.cpp AZURECalcMCMCRun.cpp AZURECalcMCMCChain.cpp
         AZURECalcMCMCPool.cpp SamplerSupport.cpp SamplerRun.cpp)
endif()

include_directories(${AZURE2_SOURCE_DIR}/include)

# The engine as a library, so both the CLI binary and the _azure2 Python
# module link the same compiled code.  POSITION_INDEPENDENT_CODE lets the
# static objects be pulled into the Python extension.
add_library(AZURE2Core STATIC ${AZURE2_CORE_SOURCES})
target_include_directories(AZURE2Core PUBLIC ${AZURE2_SOURCE_DIR}/include)
set_target_properties(AZURE2Core PROPERTIES POSITION_INDEPENDENT_CODE ON)
# The engine's value of a model datum (LevelValue) is a switch on experiment::ModelQuantity: a value of the enum without
# its case must not compile (docs/upgrade/data_model.md section 11).
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set_source_files_properties(ModelData.cpp PROPERTIES COMPILE_OPTIONS "-Werror=switch")
endif()

# ProjectCommands.cpp: --convert, --convert-params, --validate, --describe, --schema, --print-predictions (the first
# two use convert/, linked below); RunPreparation.cpp: a run request into the Config.  RunRequest.cpp (the commands
# and the options of a run, the command line's reader) is the engine library's: a session reads the answers of its
# sampler run through it (api/src/AZUREAPISampler.cpp), so that no range of an option is typed twice.
# ProgramMain.cpp: the run of one command (RunProgram), main's after the process's start-up.  The three files are the
# library AZURE2Program, which the program and the front ends' facade (api/front/, azure2::front::Run) both link, so
# that a run from a front end is the program's run (docs/upgrade/qt_gui.md).
set(AZURE2_PROGRAM_SOURCES ProjectCommands.cpp RunPreparation.cpp ProgramMain.cpp)
add_library(AZURE2Program STATIC ${AZURE2_PROGRAM_SOURCES})
target_link_libraries(AZURE2Program PUBLIC AZURE2Core azure2_convert)
set_target_properties(AZURE2Program PROPERTIES POSITION_INDEPENDENT_CODE ON)
set(AZURE2_EXEC_SOURCES AZURE2.cpp)

if (${CMAKE_SYSTEM_NAME} MATCHES "Windows")
    set(AZURE2_EXEC_SOURCES ${AZURE2_EXEC_SOURCES} AZURE2.rc)
    # Note: For console applications, use -subsystem,console or remove subsystem flag entirely
    # We'll let the static linking flags from main CMakeLists.txt handle the linker configuration
endif (${CMAKE_SYSTEM_NAME} MATCHES "Windows")

if (BUILD_LIBRARY) 
add_library(AZURE2 STATIC ${AZURE2_CORE_SOURCES} ${AZURE2_EXEC_SOURCES})
else (BUILD_LIBRARY)
add_executable (AZURE2 ${AZURE2_EXEC_SOURCES})
endif (BUILD_LIBRARY)

# The engine's own dependencies, declared on the engine and PUBLIC so that
# everything linking it -- the executable and the Python module -- gets
# them placed *after* it automatically.
#
# This has to be derived rather than hand-written.  A static archive only
# supplies the symbols already demanded when the linker reaches it, so listing
# Minuit2 or GSL before AZURE2Core leaves the engine's references to them
# unresolved on GNU ld (Linux and MinGW).  macOS's linker rescans archives and
# hides the mistake, which is why the hand-written order looked fine.
# azure2_physics (physics/) is below the engine: the engine may use it, never the reverse.  Only the
# CompoundSystem -> System adapter (SystemOfCompound.cpp) uses it so far.  azure2_physics_transfer (physics/transfer: distorted waves,
# bound states, the zero-range THM weight, the global optical sets) is what the THM distortions call.
# azure2_experiment (experiment/: model expressions, lab -> c.m. frames, the format-3 table of AZURE2 --schema
# and the binding's schema()) uses physics/ and io/'s Record.h only and is below the engine likewise.
# azure2_experiment_reader (the reading path of a format-3 project, ProjectReader.h, and the <levels> tables) links io/.
# azure2_inference (inference/: the parameter vector as plain data, docs/upgrade/inference.md) uses nothing and is
# below the engine likewise; include/InferenceTypes.h names its types for the engine.
target_link_libraries(AZURE2Core PUBLIC
    azure2_support
    azure2_physics
    azure2_physics_transfer
    azure2_stopping
    azure2_io
    azure2_experiment
    azure2_experiment_reader
    azure2_inference
    Minuit2::Minuit2
    ${GSL_LIBRARIES}
    ${BLAS_LIBRARIES}
    ${EXTRA_LIBS})

# Builds, validates and describes the universal Coulomb tables (CoulombTable);
# see docs/source/developer/coulomb_table.rst.
add_executable(azure2-coulomb-table coulomb_table_main.cpp)
target_link_libraries(azure2-coulomb-table PRIVATE AZURE2Core)
if(USE_NLOPT)
    target_link_libraries(AZURE2Core PUBLIC nlopt)
endif()

# AZUREAPI pulls AZURE2Core in as a PUBLIC dependency of its own.  Everything
# else follows from the graph above.
target_link_libraries(AZURE2 AZURE2Program ${AZUREAPI_LIBRARIES} AZURE2Core)
# convert/: the converter of old projects, AZURE2 --convert and --convert-params (src/ProjectCommands.cpp); the engine
# library (AZURE2Core) reads format 3 only and links none of convert/
target_link_libraries(AZURE2 azure2_convert)

# Windows DLL bundling for libraries that can't be statically linked
if(CROSS_COMPILE_WINDOWS)
    set(MINGW_DLL_PATH "/usr/x86_64-w64-mingw32/sys-root/mingw/bin")
    
    # Add application manifest for better DLL loading (MinGW approach)
    if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/AZURE2.manifest")
        # Copy manifest to output directory
        add_custom_command(TARGET AZURE2 POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/AZURE2.manifest"
            "$<TARGET_FILE_DIR:AZURE2>/AZURE2.exe.manifest"
            COMMENT "Copying application manifest")
    endif()
    
    # Copy essential MinGW runtime DLLs (fallback in case static linking doesn't work)
    copy_dll_if_exists(AZURE2 "libgcc_s_seh-1.dll" "${MINGW_DLL_PATH}/libgcc_s_seh-1.dll")
    copy_dll_if_exists(AZURE2 "libstdc++-6.dll" "${MINGW_DLL_PATH}/libstdc++-6.dll")
    copy_dll_if_exists(AZURE2 "libwinpthread-1.dll" "${MINGW_DLL_PATH}/libwinpthread-1.dll")
    
    # Copy DLLs for libraries that must be dynamically linked
    # GSL DLL (if static libraries not found)
    copy_dll_if_exists(AZURE2 "libgsl-0.dll" "${MINGW_DLL_PATH}/libgsl-0.dll")
    copy_dll_if_exists(AZURE2 "libgslcblas-0.dll" "${MINGW_DLL_PATH}/libgslcblas-0.dll")
    
    
    add_custom_command(TARGET AZURE2 POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E echo "=== WINDOWS BUILD SUMMARY ==="
        COMMAND ${CMAKE_COMMAND} -E echo "TARGET_FILE_DIR for AZURE2: $<TARGET_FILE_DIR:AZURE2>"
        COMMAND ${CMAKE_COMMAND} -E echo "Contents of target directory:"
        COMMAND ${CMAKE_COMMAND} -E echo "Listing files in $<TARGET_FILE_DIR:AZURE2>:"
        COMMAND ls -la "$<TARGET_FILE_DIR:AZURE2>/" || echo "Could not list target directory"
        COMMAND ${CMAKE_COMMAND} -E echo "=== END BUILD SUMMARY ==="
        COMMENT "Windows executable with DLLs built")
endif()

# A wheel build (scikit-build-core) puts the program inside the package, pyazr/bin/AZURE2, and the console script
# AZURE2 (pyproject.toml, pyazr/program.py) runs it.  Not the wheel's scripts: pip moves a script, and the libraries
# the wheel carries are found relative to the program's own file (seen on macOS, 2026-11-16: the installed program
# could not load libgsl).
if(SKBUILD)
    install(TARGETS AZURE2 RUNTIME DESTINATION pyazr/bin COMPONENT python)
else()
    install(TARGETS AZURE2 DESTINATION ${CMAKE_INSTALL_DIR})
endif()
