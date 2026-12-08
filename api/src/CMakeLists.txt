include_directories(../include ${AZURE2_SOURCE_DIR}/include)

set (AZUREAPI_SOURCES AZUREAPI.cpp AZUREAPIReports.cpp AZUREAPIChi2.cpp AZUREAPIGradient.cpp AZUREAPIDiagnostics.cpp
     AZUREAPIChannelFunctions.cpp AZUREAPIBlockMatrices.cpp AZUREAPISecondary.cpp AZUREAPIFit.cpp AZUREAPIModelData.cpp AZUREAPIObjective.cpp
     AZUREAPISaveFit.cpp)
# The engine's sampler on a session (AZUREAPISampler.h): with the sampler only, as src/SamplerRun.cpp.
if(USE_MCMC)
    list(APPEND AZUREAPI_SOURCES AZUREAPISampler.cpp)
endif()

set (AZUREAPI_HEADERS ../include/AZUREAPI.h)

add_library(AZUREAPI ${AZUREAPI_SOURCES} ${AZUREAPI_HEADERS_MOC})

# AZUREAPI implements the engine-facing API (AZUREAPI.cpp); the core engine
# itself lives in AZURE2Core, so the two link together in both the executable
# and the Python module below.
target_link_libraries(AZUREAPI PUBLIC AZURE2Core)

set (TEMP_VAR AZUREAPI )
set (AZUREAPI_LIBRARIES ${TEMP_VAR} PARENT_SCOPE)

# ---------------------------------------------------------------------------
# In-process Python bindings (_azure2).
#
# This replaces the old TCP/IP socket server.  The module is built against
# pybind11 and links the same AZUREAPI + AZURE2Core objects as the executable,
# so a ``pyazr.azure2`` session is a real AZUREAPI object in the interpreter.
# The module is placed in the repository's ``pyazr/`` package directory so
# ``import pyazr`` picks it up (and pip install -e . packages it).
# ---------------------------------------------------------------------------
find_package(pybind11 CONFIG QUIET)
if(NOT pybind11_FOUND)
    # pyazr cannot run without the module, but the CLI still can; build
    # those and tell the user what is missing rather than failing outright.
    message(WARNING "pybind11 not found -- skipping the _azure2 Python module. "
                    "Install pybind11 (e.g. pip install pybind11) and reconfigure "
                    "so `pyazr` can drive AZURE2 in-process.")
else()
    pybind11_add_module(_azure2 pybind_api.cpp pybind_describe.cpp pybind_notices.cpp pybind_convert.cpp pybind_model_data.cpp pybind_nuclear_part.cpp pybind_physics.cpp pybind_level_doors.cpp pybind_collision_matrix.cpp pybind_optical.cpp pybind_elastic_amplitudes.cpp pybind_stopping.cpp pybind_potentials.cpp pybind_project.cpp pybind_schema.cpp
                      pybind_records.cpp pybind_thm.cpp pybind_evaluation.cpp pybind_fit.cpp pybind_sampler.cpp pybind_data_rows.cpp pybind_precision.cpp pybind_thm_reports.cpp pybind_jpi_block.cpp)
    # AZUREAPI carries AZURE2Core, which carries the engine's own dependencies
    # (Minuit2, GSL, BLAS, OpenMP) in the right link order -- see
    # src/CMakeLists.txt.  Repeating them here would only risk contradicting it.
    target_link_libraries(_azure2 PRIVATE AZUREAPI)
    # convert/: format-3 validation and the converter (pybind_convert.cpp)
    target_link_libraries(_azure2 PRIVATE azure2_convert)
    # the physics table's rows (pybind_physics.cpp; plain C++, read by the facade api/front too)
    target_link_libraries(_azure2 PRIVATE azure2_physics_table)

    # Build directly into the pyazr package so ``import pyazr._azure2`` resolves
    # without any path fiddling.
    # PYAZR_OUTPUT_DIR redirects it (a build that must not replace the module
    # a running session has loaded); the default is the package directory.
    # A wheel build (scikit-build-core sets SKBUILD) writes nothing into the source: the module is built in the build
    # directory and installed into the wheel's package directory.
    if(SKBUILD)
        set(_pyazr_output_default "${CMAKE_BINARY_DIR}/pyazr-out")
    else()
        set(_pyazr_output_default "${CMAKE_SOURCE_DIR}/pyazr")
    endif()
    set(PYAZR_OUTPUT_DIR "${_pyazr_output_default}" CACHE PATH
        "Directory the _azure2 Python module is written to")
    set_target_properties(_azure2 PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY ${PYAZR_OUTPUT_DIR})
    if(SKBUILD)
        install(TARGETS _azure2 LIBRARY DESTINATION pyazr COMPONENT python)
        # The wheel copies pyazr/ as it is, so a module an in-tree build wrote there would go into the wheel beside
        # this one (wheel.exclude cannot drop it without dropping the installed one too).
        file(GLOB _pyazr_stale_modules "${CMAKE_SOURCE_DIR}/pyazr/_azure2*")
        if(_pyazr_stale_modules)
            message(FATAL_ERROR "pyazr/ holds an engine module of an in-tree build (${_pyazr_stale_modules}); a wheel "
                                "would carry it.  Remove it (the in-tree build can write to -DPYAZR_OUTPUT_DIR "
                                "instead) and build the wheel again.")
        endif()
    endif()
endif()
