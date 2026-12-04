# The Qt setup program, headless (docs/upgrade/qt_gui.md section 10): registered only in a build with -DBUILD_GUI=ON,
# label gui, QT_QPA_PLATFORM=offscreen.  AZURE2_QT_SHOTS: where the screenshots of every tab go.
add_executable(gui_window_test gui_window_test.cpp)
target_link_libraries(gui_window_test PRIVATE AZURESetupLib)
set(AZURE2_QT_SHOTS "${CMAKE_BINARY_DIR}/qt-shots" CACHE PATH "Where gui_window_test writes the tabs' screenshots")
add_test(NAME gui_window COMMAND gui_window_test ${CMAKE_SOURCE_DIR} $<TARGET_FILE:AZURE2> ${AZURE2_QT_SHOTS})
# The Tools menu's check runs python -m pyazr with this build's module (PYAZR_ENGINE_DIR) and this checkout's pyazr.
find_package(Python3 COMPONENTS Interpreter)
set_tests_properties(gui_window PROPERTIES LABELS gui TIMEOUT 1500
                     ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2;AZURE2_TEST_PYTHON=${Python3_EXECUTABLE};PYTHONPATH=${CMAKE_SOURCE_DIR};PYAZR_ENGINE_DIR=${PYAZR_OUTPUT_DIR}")
# The window's shell (docs/upgrade/qt_gui.md section 11): the look, the start page, the tool and status bars, the
# Diagnostics dock, the Calculate tab's editors and summary, the plot's zoom, pan and CSV.  Its own work directory
# (gui_shell_work) and settings; its screenshots shell_*.png beside gui_window's.
add_executable(gui_shell_test gui_shell_test.cpp)
target_link_libraries(gui_shell_test PRIVATE AZURESetupLib)
add_test(NAME gui_shell COMMAND gui_shell_test ${CMAKE_SOURCE_DIR} $<TARGET_FILE:AZURE2> ${AZURE2_QT_SHOTS})
set_tests_properties(gui_shell PROPERTIES LABELS gui TIMEOUT 900 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")


# The Levels and Particle Pairs tabs on the go (docs/upgrade/qt_gui.md section 11): keys typed into the widgets
# (QTest's key events), the project text read back.  Needs Qt 6's Test module.
find_package(Qt6 COMPONENTS Test QUIET)
if(Qt6Test_FOUND)
  add_executable(gui_levels_test gui_levels_test.cpp)
  target_link_libraries(gui_levels_test PRIVATE AZURESetupLib Qt6::Test)
  add_test(NAME gui_levels COMMAND gui_levels_test ${CMAKE_SOURCE_DIR})
  set_tests_properties(gui_levels PROPERTIES LABELS gui TIMEOUT 600
                       ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")
else()
  message(STATUS "Qt 6 Test not found: gui_levels is not built")
endif()

# The forms of the record tabs (docs/upgrade/qt_gui.md section 11): every record through its widgets byte for byte,
# values set through the widgets, the table, the engine's words as the user types.  AZURE2_QT_SHOTS/u7-forms: grabs.
add_executable(gui_forms_test gui_forms_test.cpp)
target_link_libraries(gui_forms_test PRIVATE AZURESetupLib)
add_test(NAME gui_forms COMMAND gui_forms_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/forms)
set_tests_properties(gui_forms PROPERTIES LABELS gui TIMEOUT 600 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# The Physics tab (docs/upgrade/qt_gui.md section 15): each page through its widgets, the plotted arrays against the
# facade's calls, the pole map's cells and read-out, the pole table; screenshots AZURE2_QT_SHOTS/u8-physqt.
add_executable(gui_physqt_test gui_physqt_test.cpp)
target_link_libraries(gui_physqt_test PRIVATE AZURESetupLib)
add_test(NAME gui_physqt COMMAND gui_physqt_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/u8-physqt)
set_tests_properties(gui_physqt PROPERTIES LABELS gui TIMEOUT 900 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# Round 8's polish (docs/upgrade/qt_gui.md section 15): the fields a quantity decides, the kernels drawn, defaults,
# sums of reactions, the pair dialog, the channel rule from the facade.  AZURE2_QT_SHOTS/u8-polish: grabs.
add_executable(gui_polish_test gui_polish_test.cpp)
target_link_libraries(gui_polish_test PRIVATE AZURESetupLib)
add_test(NAME gui_polish COMMAND gui_polish_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/u8-polish)
set_tests_properties(gui_polish PROPERTIES LABELS gui TIMEOUT 600 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# The Overview page (docs/upgrade/qt_gui.md section 15): its cards against the facade, a calculation through the
# window, the stale mark, the row that opens the plot; screenshots in AZURE2_QT_SHOTS/u8-overview.
add_executable(gui_overview_test gui_overview_test.cpp)
target_link_libraries(gui_overview_test PRIVATE AZURESetupLib)
add_test(NAME gui_overview COMMAND gui_overview_test ${CMAKE_SOURCE_DIR} $<TARGET_FILE:AZURE2> ${AZURE2_QT_SHOTS}/u8-overview)
set_tests_properties(gui_overview PROPERTIES LABELS gui TIMEOUT 1200 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# The window for an occasional user (docs/upgrade/qt_gui.md section 19): every example opened with no modal dialog,
# the notes bar, the record tabs' tables usable at 1280x720, the expert switch (hides, shows, never changes the file),
# the converter's repair of an old line.  Screenshots in AZURE2_QT_SHOTS/casual.
add_executable(gui_casual_test gui_casual_test.cpp)
target_link_libraries(gui_casual_test PRIVATE AZURESetupLib)
add_test(NAME gui_casual COMMAND gui_casual_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/casual)
# gui_casual passes in 630-850 s on the macOS CI runners (5 runs, 2026-12), close to a 900 s limit: two runs (PRs #37,
# #44) failed on the limit alone.  macOS gets 1800 s; elsewhere it stays 900 s.
set(GUI_CASUAL_TIMEOUT 900)
if(APPLE)
  set(GUI_CASUAL_TIMEOUT 1800)
endif()
set_tests_properties(gui_casual PROPERTIES LABELS gui TIMEOUT ${GUI_CASUAL_TIMEOUT} ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# The Coulomb table in the window (docs/upgrade/qt_gui.md section 19.12): with an empty HOME of the build tree and
# AZURE2_COULOMB_TABLE unset (as on CI; the test sets both itself, before the engine reads the environment) the start
# page and the Overview show the quiet line and its Build... button; Run > Build / Check the Coulomb Table...; a build
# through the facade advances, is cancelled leaving no file, and a small table built from the dialog is taken by the
# engine's loader and the line goes.  Never the full 88 MB table.  Screenshots in AZURE2_QT_SHOTS/coulomb.
add_executable(gui_coulomb_test gui_coulomb_test.cpp)
target_link_libraries(gui_coulomb_test PRIVATE AZURESetupLib)
add_test(NAME gui_coulomb COMMAND gui_coulomb_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/coulomb)
set_tests_properties(gui_coulomb PROPERTIES LABELS gui TIMEOUT 600 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# The Potential panel of the Pairs tab and the Levels tab's check of the partial waves (docs/upgrade/qt_gui.md section
# 20): each mode, off/on byte for byte, the poles against the facade, the tuning against scipy, the check's two
# remedies; screenshots AZURE2_QT_SHOTS/u9-potential.
add_executable(gui_potential_test gui_potential_test.cpp)
target_link_libraries(gui_potential_test PRIVATE AZURESetupLib)
add_test(NAME gui_potential COMMAND gui_potential_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/u9-potential)
set_tests_properties(gui_potential PROPERTIES LABELS gui TIMEOUT 900 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# The window's review of 2026-11-28 (docs/upgrade/qt_gui.md section 21): the documentation of each tab, a project
# saved into another folder, a pair without a radius, the Fitting tab after a fit, the rate in the Plot tab, the
# Potential panel in standard view, short texts.  Needs Qt 6's Test module (keys typed into the levels' add bar).
if(Qt6Test_FOUND)
  add_executable(gui_parity_test gui_parity_test.cpp)
  target_link_libraries(gui_parity_test PRIVATE AZURESetupLib Qt6::Test)
  add_test(NAME gui_parity COMMAND gui_parity_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/parity)
  set_tests_properties(gui_parity PROPERTIES LABELS gui TIMEOUT 900 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")
endif()

# The x error of a data set (docs/upgrade/qt_gui.md section 11, field energy_error): the Segments tab's drop-down none /
# file column / constant / percent and the columns it gives, constant 3 keV on T1's cap_g0 saved and reopened, the
# calculation, the Plot tab's horizontal bars (cap_g0 only), back to none byte for byte; screenshots AZURE2_QT_SHOTS/xerr.
add_executable(gui_xerr_test gui_xerr_test.cpp)
target_link_libraries(gui_xerr_test PRIVATE AZURESetupLib)
add_test(NAME gui_xerr COMMAND gui_xerr_test ${CMAKE_SOURCE_DIR} ${AZURE2_QT_SHOTS}/xerr)
set_tests_properties(gui_xerr PROPERTIES LABELS gui TIMEOUT 900 ENVIRONMENT "QT_QPA_PLATFORM=offscreen;OMP_NUM_THREADS=2")

# Not run by the CI (the owner, 2026-11-29: the CI already takes long): the workflows leave out the label `local`.
# `ctest -LE slow` on a workstation runs them.
foreach(local_test gui_parity gui_xerr)
  if(TEST ${local_test})
    set_property(TEST ${local_test} APPEND PROPERTY LABELS local)
  endif()
endforeach()
