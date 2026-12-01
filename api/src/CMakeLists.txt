include_directories(../include ${AZURE2_SOURCE_DIR}/include)

set (AZUREAPI_SOURCES AZUREAPI.cpp)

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
# A pip-installed pybind11 keeps its CMake package inside site-packages, where
# find_package does not look, so "pip install pybind11" alone left the module
# skipped.  Ask the python3 on the PATH where it is, and have pybind11 build
# against that same interpreter (Python_EXECUTABLE), so the module's ABI
# matches the python that has pybind11.  -DPython_EXECUTABLE=/path/to/python3
# selects another interpreter; -Dpybind11_DIR overrides the lookup.
# (find_program, not find_package(Python3): a Python3 found here without its
# Development component makes pybind11_add_module fail.)
if(Python_EXECUTABLE)
    set(_azure2_python "${Python_EXECUTABLE}")
elseif(Python3_EXECUTABLE)
    set(_azure2_python "${Python3_EXECUTABLE}")
else()
    find_program(_azure2_python NAMES python3 python)
endif()
# pybind11's own package stops the configure step when the interpreter has no
# development headers (Python.h; e.g. Debian without python3-dev).  Look first,
# so that case also ends in the warning below and the executable still builds.
set(_azure2_no_headers FALSE)
if(_azure2_python)
    execute_process(COMMAND ${_azure2_python} -c
        "import os, sysconfig; print(os.path.join(sysconfig.get_paths()['include'], 'Python.h'))"
                    OUTPUT_VARIABLE _azure2_python_h
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET RESULT_VARIABLE _azure2_python_rc)
    if(_azure2_python_rc EQUAL 0 AND NOT EXISTS "${_azure2_python_h}")
        set(_azure2_no_headers TRUE)
    endif()
endif()
if(_azure2_python AND NOT pybind11_DIR AND NOT _azure2_no_headers)
    execute_process(COMMAND ${_azure2_python} -m pybind11 --cmakedir
                    OUTPUT_VARIABLE _pybind11_cmakedir
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET RESULT_VARIABLE _pybind11_rc)
    if(_pybind11_rc EQUAL 0 AND EXISTS "${_pybind11_cmakedir}")
        set(pybind11_DIR "${_pybind11_cmakedir}" CACHE PATH "pybind11 CMake package")
        if(NOT Python_EXECUTABLE)
            set(Python_EXECUTABLE "${_azure2_python}" CACHE FILEPATH "Python that pyazr is built for")
        endif()
    endif()
endif()
if(_azure2_no_headers)
    message(WARNING "${_azure2_python} has no development headers "
                    "(${_azure2_python_h} is missing) -- skipping the _azure2 Python "
                    "module, so `import pyazr` will fail.  Install them (Debian/Ubuntu: "
                    "python3-dev) or choose another Python with "
                    "-DPython_EXECUTABLE=/path/to/python3, and reconfigure.")
else()
    find_package(pybind11 CONFIG QUIET)
endif()
if(_azure2_no_headers)
    # reported above
elseif(NOT pybind11_FOUND)
    # pyazr cannot run without the module, but the CLI/GUI still can; build
    # those and tell the user what is missing rather than failing outright.
    if(_azure2_python)
        set(_pybind11_hint "${_azure2_python} -m pip install pybind11")
    else()
        set(_pybind11_hint "python3 -m pip install pybind11")
    endif()
    message(WARNING "pybind11 not found -- skipping the _azure2 Python module, so "
                    "`import pyazr` will fail.  Install it for the Python you will "
                    "use (${_pybind11_hint}) and reconfigure; "
                    "-DPython_EXECUTABLE=/path/to/python3 selects another Python.")
else()
    message(STATUS "pyazr: building _azure2 with pybind11 ${pybind11_VERSION} (${pybind11_DIR})")
    pybind11_add_module(_azure2 pybind_api.cpp)
    # AZUREAPI carries AZURE2Core, which carries the engine's own dependencies
    # (Minuit2, GSL, BLAS, coul, OpenMP) in the right link order -- see
    # src/CMakeLists.txt.  Repeating them here would only risk contradicting it.
    target_link_libraries(_azure2 PRIVATE AZUREAPI)

    # Build directly into the pyazr package so ``import pyazr._azure2`` resolves
    # without any path fiddling.
    set_target_properties(_azure2 PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/pyazr)
endif()
