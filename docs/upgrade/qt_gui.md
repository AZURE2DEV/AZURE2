# The Qt setup program on the upgrade engine: one boundary

The Qt setup program (`gui/`, AZURESetup) edits a project, runs the program's commands on it and shows what the run
wrote. On `dev` it met the engine in four places: its own reader and writer of the `.azr` text, a shared `Config`
filled by the tabs, the engine's `main` started in a thread with a plain `bool` as its stop flag, and the output files
read back by name. This note puts one narrow boundary there instead: a facade of the engine, `azure2::front`
(`api/front/include/azure2/front/Engine.h`), plain C++, the one engine header `gui/` includes. It states what the
facade does, what it calls, what it never does, and the test that holds it to the program.

## 1. The rule

1. `gui/` includes Qt and `azure2/front/Engine.h`, nothing else of the engine (no `Config.h`, no `AZUREMain.h`, no
   `io/` or `experiment/` header). The engine includes no Qt header. `Engine.h` holds no engine type: strings,
   vectors, numbers.
2. The facade calls the functions the command line and pyazr call, never a copy of them: the lossless document
   `io::Document` and the grammars of `<config>` (`io::ConfigEdits`), of `<levels>` (`io::LevelRow`,
   `io::EditLevelRow`) and of the record sections (`io::ReadRecords`, `io::WriteRecords`), which pyazr's `Project`
   edits through the binding; `ValidateProjectBytes` (what `AZURE2 --validate` prints); `convert::ConvertToFormat3`
   (`--convert`); the schema's JSON (`--schema`); and `RunProgram`, the program's run.
3. No state outside the objects a caller owns: a `front::Project` per open project, a `RunRequest`, an observer and a
   `std::atomic<bool>` stop request per run. No engine global is added, no `mutable`, no `const_cast`.

## 2. The project

`front::Project` is the file's `io::Document`. `Open` reads a format-3 file and refuses any other with the engine's
refusal (`io::NotFormat3Message`, which names the conversion); `ConvertProject` is `--convert` (the same converter,
nothing overwritten). Edits replace only the lines they change: `SetConfig` the entry's line, `SetLevels` the rows that
differ (an edited row keeps its layout, `io::EditLevelRow`), `SetRecord` the field lines whose value changed, or the
record written by `io::WriteRecords` when keys were added or removed. Every row is read back by the engine's own
`io::LevelRow` before it is accepted. A project opened and saved without an edit is written back byte for byte;
`Save` writes a temporary file and renames it. `Validate` returns `--validate`'s diagnostics as data (severity,
code, line, record, field, message): the program's text is not parsed.

The tabs keep their layout and names. The Pairs and Levels tabs read and write `<levels>` rows through `Levels` and
`SetLevels`; the tabs of records (Segments From Data, Segments Without Data, Experimental Effects, and the format-3
sections the upgrade added: model data, gamma decays, channel radii, isospin, potentials) build their forms from the
schema (`SchemaJson`: kinds, fields, titles, closed choices, units), as the web page does; `<config>` from
`ConfigTableJson` (the positional entries and keys of `io::ConfigKeys()` with the old program's titles); the sections
read by their own grammar (`<thm>`, `<parameterSettings>`, `<mcmc>`) are edited as text and checked by `Validate`.

## 3. A run

`front::Run(request, observer, stop)` is the program's run of one command, `AZURE2 <command> [options] FILE`, in the
calling thread: the CLI's `main` and the facade both call `RunProgram` (`src/ProgramMain.cpp`, the part of `main`
after the process's start-up), with a `Config` whose stream is the caller's. The facade's stream hands each line to
`RunObserver::Message` (a line ending in `\r`, the console's progress line, is marked transient). The run reads the
saved file, as the program does: the GUI saves before it runs.

The engine learns of the caller through one pointer, `Config::observer` (`include/ProgramObserver.h`, null for the
command line): its `stop` request, read by the fit (`FitControl::stop`, the objective's `EvaluationObserver::stop`), by
the set-up's channel rows and external-capture integrals (`Config::StopRequested`) and by the sampler's step hook; and
three sinks, each called from the run's threads: every `FitProgress` record, the final evaluation's chi^2 per data set
and the total. A stopped fit ends at its best point (`status stopped` in `fitStatus.out`), runs neither HESSE, MINOS nor
the band, and writes its outputs there. `RunResult` returns the exit code, whether the stop was set, the chi^2 (total
and per data set, the numbers the program prints) and the files the run wrote in the output directory.

The GUI runs `front::Run` in a worker `QThread`. The observer posts lines and progress to the window with queued
signals; the window disables the run's controls until the thread ends; the stop button sets the atomic. Nothing else
is shared between the threads: the worker holds copies of the request's strings, the project is saved before the
thread starts and not edited by the run. One run at a time (the OpenMP thread count is the calling thread's, set by
`--threads` inside `Run`).

## 4. What is dropped, and why

The controls of what the PI removed do not come back: fold windows and `useAdaptiveGrid` (every fold is on the shared
mesh), `--gsl-coul` and libcoul (one Coulomb library), the GSL fitter and the `numcmc/` sampler (being removed on
another branch; the fit tab lists the fitters of `Fitters()`, the commands of `RunCommands()`, so a fitter or
command gone from the engine is gone from the GUI). dev's Plot tab drew with Qwt and read the output
files itself: it is replaced by a plot drawn with QPainter (section 6), and `USE_QWT` is gone.

## 5. The Plot tab: the run's output files as data

`front::ReadCurves(project)` returns the curves of the last run: for every active data set and extrapolation, the
file the engine wrote it to and its block there, found by the engine's own build of the project (each record's pair
keys and observable, `experiment::ReadFormat3Text`) and by the writer's rule (`src/DataOutputFiles.cpp`: one file per
pair keys, one block per segment in segment order, `.band` siblings with the same blocks); a data set the run left out
is skipped through chiSquared.out's keys, and a block whose rows differ in number from chiSquared.out's N is refused
with a note, as is a file with fewer blocks than the project's records (the file is older than the project). Each
point carries E, E_x, theta, the calculated value and S column, the data and errors, and the band's 1 sigma. `gui/`
parses nothing: `PlotTab` turns the curves into series and `PlotWidget` draws them with QPainter (linear or log axes,
error bars, a single point as a marker, the band shaded, a legend, the residuals (data - calc)/error in a lower
panel, zoom by a dragged rectangle) and writes PNG, SVG (QtSvg) or PDF (QPdfWriter). No plotting library.

## 6. Fit parameters, the parameter settings and the sampler's priors

`front::ReadParameters(file)` sets up a session of the saved project as pyazr's `Session` does (`Config` read from
the file, the matrix route resolved, `AZUREAPI::Initialize`; `api/front` links `AZUREAPI` privately) and returns the
parameter vector of `param.sav`: name, kind and unit (`ParamKindTable`), start value in fit units, fixed flag, the
fit's limits (`GetParameterBounds`, `<parameterSettings>` applied), level number and channel.  It writes only what a
session writes (an `intEC.dat` it computes).  `front::ReadParameterFile` reads a `param.sav`/`param.par` as the
engine does ("name value error", the `#parametrization` line skipped).  `front::ParameterSettings` and
`SetParameterSetting` read and write the rows of `<parameterSettings>` in the grammar of
`ParameterLimitsManager::ReadParameterSettings` (9 tokens, or the GUI's 12- and 14-token "Level N ..." forms; a
row is replaced by name, appended, or removed); `front::SamplerPriors` and `SetSamplerPriors` the `<parameters>`
block of `<mcmc>` in the grammar of `src/SamplerRun.cpp`.  "Take the fitted values as the new start" is the engine's
`--parameter-file`: the GUI copies `param.sav` beside the project and passes it to the next run; it does not rewrite
the project (pyazr's `save_fit` does that, in Python).

The sampler's progress: `ProgramObserver::samplerStep` (`include/ProgramObserver.h`), called from the program's step
hook (`src/ProgramMain.cpp`, null on the command line), reaches the observer as a `RunProgress` with stage `mcmc`
(step, steps asked, mean log-posterior and log-likelihood).  `front::HasCommand("mcmc")` decides whether the MCMC
tab exists: a command removed from the engine's table removes the tab, without an edit of `gui/`.

## 7. `<thm>` as forms

`front::ThmKinds()` gives the engine's tables of the keys of `<thm>` (`ThmOptionKeys`, `ThmExperimentKeys`: the
tables its parser reads) as two kinds in the schema's shape; a key that applies only when another is given says so
(`FieldInfo::appliesWhen`, e.g. the `ff*` keys need `vertexModel`).  `front::ThmEntries` lists the key=value
entries as the reader takes them (`ThmBlockEntries`); `SetThmOption` and `SetThmExperimentKey` are the engine's line
edits (`ThmOptionEdits`, `ThmExperimentEdits`, `ApplyThmLineEdits`), the ones pyazr's `Project` calls: a value the
reader would refuse is refused with its message.  The THM tab draws its forms from these and keeps a text view.

## 8. The Tools menu: pyazr as a child process

ENDF-6 export and import, EXFOR and ENSDF imports and the web page live in pyazr (Python); the GUI does not
re-implement them.  (The Coulomb table's entry opens the window's own dialog since section 19.12.)  `PythonTools` starts `<python> -m pyazr <command>` with `QProcess`, its output in
the log pane, the interpreter a setting of the computer (`QSettings`, Configure > Directories), every item disabled
with the reason when `import pyazr` fails.  The web page is `python -m pyazr ui FILE --json` (127.0.0.1; the URL
from its JSON line), stopped with the window.  The samplers (NUTS, emcee) and the band jobs are no commands of the
command line: a disabled item points to the web page and Python.

## 9. What stage 2 did not do

No Results page of the sampler (statistics of `samples.mcmc`); no per-curve style dialog, pan, tracker, print or
level markers in the plot; the parameter table edits limits and priors, not values or fixed flags; dev's EXFOR
search dialog, Coulomb-table builder dialog and THM diagnostics plots are not ported (Tools runs the pyazr commands).

## 10. Tests

- `api_front` (`api/front/tests/front_test.cpp`, no Qt, every build): T1, T2, T3 and 13N opened and saved byte for
  byte, also after every record, row and entry is set to what it holds; an edit changes one line and is undone; a
  broken field is named by its code; an old file refused and converted; `calculate` through the facade gives the same
  output files, byte for byte, as `AZURE2 calculate` on T1 and 13N, and the chi^2 the program prints; a fit stopped
  through the facade ends with `stopped` and its outputs.
- `gui_*` (label `gui`, registered only with `-DBUILD_GUI=ON`, `QT_QPA_PLATFORM=offscreen`): the window opens T1, T2,
  T3 and 13N and saves them byte for byte, runs `calculate` and `fit` through the worker thread, and grabs each tab
  into `AZURE2_QT_SHOTS`.  Stage 2 (2026-11-19) adds: the Plot tab after calculate on T1 (data points = rows of the
  output files, a grab not blank, zoom, PNG/SVG/PDF); extrapolate, fit and minos with the band, rate through the pair
  drop-downs and mcmc from its tab, each equal byte for byte to the program's run of the same command line; the
  parameter table, a `<parameterSettings>` row, the fitted start (= `--parameter-file`); the THM form; records added,
  duplicated, renamed and removed, a pair and levels edited, saved, reopened and valid; the Configure dialogs, the
  formalism, File > New, Open Recent and Convert through its dialogs; the Tools menu and the ENDF-6 export of T1.
- `api_front` also checks `ReadCurves` (points = rows of the files = chiSquared.out's N on T1 and 13N),
  `ReadParameters` and the `<parameterSettings>` and `<mcmc>` rows.

## 11. Stage 3, the shell: a modern, friendly window (agent shell, 2026-11-19)

The PI (2026-11-19): "the GUI could be much more modern. Make some CI for GUI compilation ... Try to get everything
green on CI."  This section is the window around the tabs: its look, its toolbar, status bar and start page, the
Calculate tab, the Plot tab and the CI job.  The tabs of records, Pairs and Levels belong to the agents "forms" and
"levels"; the look reaches their widgets through the application-wide style only.

**CI** (`.github/workflows/gui.yml`, a workflow of its own: the GUI needs a Qt the engine's legs do not install, and
its red or its time must not hide the engine's).  ubuntu-24.04 with Qt 6.4.2 from apt (`qt6-base-dev`,
`qt6-svg-dev`, `qt6-qpa-plugins` for the offscreen platform): configure with `-DBUILD_GUI=ON`, build everything (the
tests need `AZURE2` and pyazr's module), count the warnings of `gui/` and `api/front/` (a warning annotation, as
build.yml, which does not fail on a warning), run `api_front` and `ctest -L gui` offscreen, keep the screenshots as an
artifact.  A failure's first lines become `::error` annotations (`scripts/ci_first_errors.sh`).  macOS (Homebrew
`qt`) and Windows (MSYS2 `qt6-base`, `qt6-svg`) are written but untested, marked `continue-on-error`.  `gui/` keeps
to the API of Qt 6.4: a newer call (the colour scheme of Qt 6.5) is guarded with `QT_VERSION_CHECK`.

**Look** (`AzureTheme`).  Fusion on every platform with two palettes, light and dark, built from one table of
roles; the choice is a View menu item (System, Light, Dark) kept in `QSettings` ("System" follows the platform's
colour scheme where Qt >= 6.5 tells it, else the lightness of the platform's window colour).  One restrained style
sheet over the palette: spacing in em, no font size in pixels, readable table headers, alternating rows in every
table, a visible focus frame, the selection in the accent colour, primary buttons (Run, Save and Run) drawn in the
accent (`property primary=true`), dangerous ones (Stop) in red when enabled.  Icons for the main actions are SVGs drawn
for this program (`gui/images/actions/`, strokes only, one colour that reads on both palettes), scaled by Qt for any
device pixel ratio.

**Window** (`AZURESetup`).
- A tool bar: New, Open, Save, Validate, Calculate, Fit, Stop, Plot, each with its shortcut in the tool tip
  (Ctrl+N, Ctrl+O, Ctrl+S, F7, F5, F6, Esc, Ctrl+P).  Calculate and Fit set the Calculate tab's command and run it;
  Stop sets the run's stop request; Plot shows the Plot tab.  Disabled while they cannot act (no project, a run).
- A status bar: the project file and a modified mark; the validity ("valid", "2 errors, 1 warning"), which opens the
  Diagnostics when clicked; the running job (its command, a progress bar that is busy for a run without a known end
  and counts steps for the sampler, the last chi^2) and a Stop button.
- Diagnostics in a dock that is hidden while the project is valid with no warning and opens by itself when a
  validation finds a problem; a double click goes to the tab and record (`showRecord`).
- A start page while no project is open: New, Open, the recent projects, the example projects found beside the
  program or in a checkout (`tests/upgrade/T1`-`T3`, `13N`), and one line per tab saying what it is for.  Opening or
  creating a project shows the tabs; closing it (File > Close) the start page again.
- Unsaved changes are asked about before New, Open, Close and Quit; the window's geometry, its dock and tool bar,
  the last tab and the recent files are kept in `QSettings`; an `.azr` dropped on the window is opened; an old project
  offers the converter (`ConvertProject`) rather than refusing.

**Calculate** (`RunTab`).  Every option an editor of its kind, made from the facade's row (`front::Options`): a flag a
check box, a whole number or a number a spin box with the row's range, default and unit (`Option::unit`, new: the
unit the row's help names), a word a drop-down, a file a path with a chooser; under each its help in one line; an
option asked only with another (`Option::when`, new: "with --covariance-band") enabled only then.  Run and Stop as
the two primary buttons; while a fit runs a progress strip shows the evaluation, chi^2 and the best so far and a small
curve of the best chi^2 against the evaluation (from the observer's `RunProgress`).  The log highlights warnings and
errors (a line the program starts with "Warning", "WARNING", "Error", "ERROR" or "refused").  At the end a summary:
the total chi^2 and, per data set, its record's name, N, chi^2 and chi^2/N in a sortable table, with "Open Plot".

**Plot** (`PlotTab`, `PlotWidget`).  Wheel zoom about the cursor (Ctrl: x only, Shift: y only), drag a rectangle with
the left button, pan with the right or middle button (or Shift + left), double click or Reset to the whole range,
the cursor's coordinates in the corner, log/linear per axis, legend on/off, the residual panel; the data sets and
extrapolations as check-box lists with All and None; export PNG, SVG, PDF and CSV (the points drawn, one block per
series).  The plot is drawn in the window's palette on screen and on white in a file.

**Sampler results** (`MCMCTab`, a Results page): the chain of the last run read by the engine's one reader of
`samples.mcmc` (`ReadSampleFile`, moved out of an anonymous namespace of `api/src/AZUREAPISampler.cpp` and declared in
`AZUREAPISampler.h`, so that pyazr and the GUI read the file with the same code), through the facade's
`ReadSamplerChain`; the statistics (mean, standard deviation, 16/50/84 % quantiles) after a burn-in chosen there, the
acceptance fraction (moves that changed the position), and a trace, histogram or mean-log-posterior plot drawn by
`PlotWidget`.

**Facade additions** (`api/front/`, each with its case in `front_test.cpp`): `Option::unit`, `when`, `needs`,
`instead`, `lowOpen`; `SamplerChain` and `ReadSamplerChain`.

**Section 9's list, now**: the sampler's Results page, a per-curve colour and marker (the plot lists' context menu),
pan and the cursor's read-out are done.  Still not: print, level markers in the plot, a corner plot of two parameters,
the THM diagnostics plots, dev's EXFOR search and Coulomb-table dialogs; the macOS and Windows GUI jobs have not run.

**Tests** `tests/gui/gui_shell_test.cpp` (label `gui`): the theme's palettes and the View menu choice; the tool bar's
actions and their state; the status bar's file, modified mark and validity, the dock hidden on a valid project and
opened by an error, its double click; the start page and its recent and example entries; the options' editors made
from the facade's rows (a value set in an editor reaches the command line); the summary after a calculation of T1
(rows = data sets, total = the engine's); the plot's wheel zoom, pan, cursor read-out, check-box lists and the CSV
export (rows = points of the files); the logo of the project (below).

**The logo follows the project** (`AZURESetup::updateLogo`, `logoFor`; the button at the right of the tab bar, the
window icon and the About box). Four drawings in `gui/images/` (`make_icons.py` renders the 256 px files of the
resource): the plain logo; with the polarization arrow while a data set or an extrapolation is a polarization
observable; seen double (`azure2_logo_multi.svg`, 2026-11-26: the logo twice, the copy behind with protons and
neutrons exchanged and its (A) in a lighter blue) while the project holds several compound nuclei
(`PairsModel::nuclei()`); seen double with the arrow when both hold. Checked in `gui_shell` on T1 (one nucleus, an
analyzing power: the arrow) and on natural neon (three nuclei: seen double).


## 12. Forms of values: what is chosen is chosen, not typed (upgrade 7, 2026-11-19)

The record tabs of stage 2 showed a record as one line of text and its fields as text lines in which the grammar was
typed by hand (`2e+17 atoms/cm2 fit prior 2e+17 10% grid_max 3e+17`).  The PI's measure is dev's Segments tab:
everything that can be chosen is chosen.  This section is the design of the forms and the tables that replace them.

### 11.1 Where the choices come from

`gui/` spells no keyword, unit, kind, quantity or grid word.  The facade adds, from `experiment/`'s table:

- `FieldInfo::value`, a `ValueInfo`: the value type and, recursively, the schema's `FormSpec` (alternatives led by a
  keyword, positional and keyword parts, each with its own `ValueInfo`: type, dimension, its units, enum words, the
  kinds a reference may name, positive / minimum, epoch, profiled, none).
- `ParseFieldValue(kind, key, text, quantity)`: the value split into its pieces (`ValueParts`: a nuisance's number,
  unit, fit flag, prior centre and width (and whether in per cent), grid_max; a form's alternative and its parts by
  name; a formula's expression and parameters; a grid's kind, span, unit, frame, step or points; the column roles
  and their units ...), by the engine's own parsers (`experiment/Parsers.h`), the ones `--validate` reads the field
  with.  A text the parser refuses gives its message, without the "dataset 'x', field 'y':" head, for the form to
  show beside the field.
- `FieldValueText(kind, key, parts)` / `ValueText(info, parts)`: the text from the pieces, written as the record
  writer writes tokens (`io::WriteTokens`) and a nuisance as `experiment::NuisanceText` writes it.  The words of
  the grid grammar (`GridKinds()`, `Frames()`) and the column roles (`ColumnRoles()`, `experiment::AxisRoles` and
  `PlainRoles`) are lists of the facade; front_test writes every grid kind and reads it back with the engine.
- `Quantities(kind)` (name, title, doc, units), `Pairs(project)` and `ReactionLabel(project, in, out)` (the
  converter's `experiment::ReactionLabel`), `ReactionPairs(project, reaction)` (the pair keys a one-term reaction
  names, by the engine's `PairsNamed`).
- `KindInfo::summaryFields` (the columns of a table: the required fields first, then the references to other
  records, the windows and grids, and, for a kind with at most eight fields set often, all of these; never free text
  or the column roles), `KindInfo::includeField` (an optional yes/no word whose default is its first: a data set's and
  an extrapolation's `active`), `FieldInfo::group` (the field this one belongs with: the one its condition names,
  e.g. a stopping's `phase` with `stopping`, a profile's `truncation` with `profile`).
- `Project::MoveRecord` (a record and its comment lines change places with a neighbour; no other line moves).

### 11.2 Which widget for which value

| Value type | Widget | Choices from |
|---|---|---|
| enum | drop-down (empty item for an optional field) | `ValueInfo::values` |
| reference | drop-down of the names of the records of those kinds in the project, "(none)" when optional; epoch drop-down for a target with epochs | `ValueInfo::values` (kinds), `KindInfo::sections`, the records |
| number, integer | line with a numeric validator (> 0, minimum) | `positive`, `min` |
| unit | drop-down | `units`, or `QuantityUnits` of the record's quantity |
| number with unit, range | number field(s) and a unit drop-down | `units` |
| nuisance | number, unit drop-down, check box "Fit", an expandable "Prior" group (centre, width, "%" check box, grid_max); "(record)" drop-down when it may name a shared record; "profiled" check box where allowed | `refKinds`, `profiled` |
| structured (form) | drop-down of the alternatives (with their doc), then one row per part, each its own widget; an optional part has a check box | `alternatives` |
| formula | expression line and a small table of parameters | |
| path | line and "Browse..." (relative to the project) | |
| grid | drop-down of the grid kinds, then lo, hi, unit, frame, step or points (+ log), or the list, or the file | `GridKinds()`, `Frames()` |
| columns | a row of columns, each a role drop-down and a unit drop-down for an axis role; "+"/"-"; "from the file" check box | `ColumnRoles()` |
| a data set's x error (`energy_error`, `XErrorEditor`) | one row, shown although rare: drop-down none / file column / constant / percent, the number, an energy unit (for "file column" the unit of the `energy_error[<unit>]` role it adds to the columns); one tooltip; the Plot tab draws horizontal bars of the output's sigma_E | `alternatives`, `ColumnRoles()` |
| reaction | entrance and exit pair drop-downs (the pairs of `<levels>`; the exit pairs of the same compound nucleus, and total capture) | `Pairs`, `ReactionLabel`, `ReactionPairs` |
| quantity | drop-down of the quantities with their titles | `Quantities(kind)` |
| number list, composition, spin, nucleus, pair, text | a line | |

Each field has an "Edit as text" toggle: the text line with the grammar as placeholder.  A value the parser refuses or
the facade cannot split opens as text, with the parser's message under it.

### 11.3 The round-trip rule

A field's editor keeps the text it was given.  Until a widget of the field is changed, the editor returns that text
unchanged; after a change, the text is written from the pieces, and every piece not changed keeps its spelling (a
number keeps the text it was written with, `6.0e-20` stays `6.0e-20`).  Apply writes the record through
`Project::SetRecord`, which rewrites only the lines whose value changed.  So opening and applying an unedited record
leaves the project byte for byte the same; front_test checks that every field of every record of T1, T2, T3, 13N and
`section_examples.azr` splits and writes back to the same text, and gui_forms_test that Apply of every record
through the new forms moves no byte.

### 11.4 Checking as the user types

Each editor parses its text with `ParseFieldValue` on every change and shows the message under the field in plain
words (red).  Apply validates the project as it would be after the edit (`Validate` of a copy): an error of this
record is shown beside its field, and the user is asked before the record is written anyway (a '?' placeholder of a
new record is such an error until it is filled).

### 11.5 The tables

A section's records are a table (`RecordTableModel`): a check box column for the include field, the name, the kind
(when the section holds several), then the union of the summary fields of its kinds, each cell the field's short
text (`ShortValueText`: a nuisance "1 (fit)", a form its alternative and numbers), the whole record as the row's
tooltip.  Sortable, a filter line, multi-selection; Add (a dialog with the kind, the name and the required fields as
forms, pre-filled: the first reaction of the project's pairs, the first quantity and unit, norm 1 fixed), Remove,
Duplicate, Move up / down, include / exclude of the selected records; a context menu with the same, Ins, Del, Ctrl+D,
Ctrl+Up/Down.  A cell of an enum or reference field is a drop-down in place; a nuisance's "fit" a check box in place.
The Experimental Effects tab shows targets, beams and detectors as three tables, each with its form below; the form
groups a field with the fields of its `group` in a collapsible box, open when the record sets one of them, with the
field's doc as one line and its unit.  "Used by" lists the data sets that name the record, with "Assign to selected
data sets".

Code: `api/front/` (facade and test), `src/ProgramMain.cpp`, `include/ProgramObserver.h`, `gui/`.

## 13. The Levels and Channels tab and the Particle Pairs tab as easy as dev's, and quicker (U7, agent levels)

The PI (2026-11-19): "the level and channels tab should be easy as in the old version, with some QoL improvements
for easier navigations, removal, or addition on the go", and "too many things must be inserted by hand and are not
selectable". The measure is dev's program (`wt-devgui/gui`); the tabs below keep its layout (levels | channels |
configuration and details, the records of the level scheme below) and its every action (the parity table, 11.8), and
add what makes a level scheme of tens of levels quick to work through.  (Implemented on branch
`feature/upgrade-7-gui-levels`, 2026-11-19; parity in 11.8.)

### 11.1 What stays as it is

The tab holds the pairs, levels and channels in its three models (`PairsModel`, `LevelsModel`, `ChannelsModel`) and
writes them into `<levels>` only on a save or a run (`AZURESetup::commitTabs` -> `Project::SetLevels`: an unchanged
row keeps its bytes, an edited one its layout; section 2).  A project opened and saved without an edit is written
back byte for byte.  The channels of a level are never typed: they are the ones its J^pi, the pairs and the limits
(maximum l, maximum multipolarity, multipolarities per decay) give (`LevelsTab::calculateChannels`, the rule the
engine's `experiment::AllowedChannels` states as the Qt program's); a level whose J^pi changes gets the channels of
its new J^pi, the widths of the channels it keeps kept.

### 11.2 On the go: selection, editing in place, adding and removing

- **Selection.**  A project that opens selects its first level (in the order shown): its channels are on screen at
  once.  The selection is kept across every edit, a filter, a sort and an undo, by the level's identity (nucleus,
  J^pi, E), not by its row; a removed level hands the selection to its neighbour.
- **In place.**  Energy (MeV, a number; a level of the same J^pi and E is refused with its name), J^pi (an editor
  with J in a spin box of halves and the parity as a +/- toggle; a J^pi that gives the level no channel under the
  pairs and limits is refused, naming why), the include and fix boxes; in the channel table the value and its fix
  box.  The value column says what the number is and its unit, from the facade (11.4): Gamma (eV) of an open
  particle channel or a photon channel, ANC (fm^-1/2) of a closed one, the reduced-width amplitude (MeV^1/2) of a
  row with `gammaIsRWA`, mu (mu_N) and Q (b) of a static moment, B of a beta channel.  A refused value stays out
  of the model and the reason is shown at the cell (tool tip) and in the tab's status line.  Enter commits and moves
  down a row in the same column; Tab moves to the next editable column.
- **Adding.**  A bar under the levels: J (spin box of halves), parity (+/- toggle), E (MeV), the compound nucleus
  when there are several, and Add (Enter in any of its fields adds).  The J^pi offered start at the selected
  level's, so a series of levels of one J^pi is typed as energies only.  The Insert key puts the cursor in the bar's
  energy.  The dialog of dev (`AddLevelDialog`, "+") stays for those who prefer it.  Ctrl+D duplicates the selected
  levels: same J^pi, nucleus, fix flags, widths and channel fix flags, E + 10 keV (the engine joins two levels of one
  J^pi closer than 1 keV), the copy selected and its energy opened for editing.
- **Removing.**  Del (or "-", or the context menu) removes every selected level after one confirmation that names
  them (J^pi and E, and how many channels go with them).
- **Undo / redo.**  Ctrl+Z, Ctrl+Shift+Z (and Ctrl+Y) undo and redo every change of this tab and of the Particle Pairs
  tab: an add, a removal, a duplicate, an edit in place, a bulk fix, a change of the limits, a pair added, edited or
  removed, a level import.  An entry of the stack is the tab's state before and after (the three models and the
  limits, `LevelsUndo`); the project text is not touched until a save, as for any edit of the tab.  The stack is
  emptied when a project is opened.  Undone back to the opened state with no save in between, the project is
  saved byte for byte as opened; after a save, the rows the save rewrote come back with their content but not
  always their blanks (`SetLevels` writes a row over the line at its place).

### 11.3 Navigation

- **Filter bar** over the levels: a search line (matches J^pi as written, "3/2-", and the energy's digits), a J^pi
  drop-down that lists every J^pi of the levels with its count ("3/2- (4)"), "Only included", and the nucleus
  drop-down of a project with several compound nuclei.  The count of levels shown and in all stands beside them.
- **Sort**: by a click on a header (energy, J^pi); J^pi sorts by J, then parity, then energy, so the levels of one
  J^pi stand together.  The selected level's J^pi group is marked (its other levels' J^pi in bold).
- **Keyboard**: arrows move in the levels; Ctrl+Right (or Tab out of the last column) goes to the channels of the
  selected level, Ctrl+Left back; Space toggles the box under the cursor; F2 or typing edits.
- **Context menu** (levels): add a level of this J^pi, duplicate, remove, edit in the dialog, include / leave out,
  fix / free the energies, fix / free the widths (of every channel of the selected levels), show only this J^pi, add
  a background pole of this J^pi.  Channels: fix / free, set to 0, copy the value.  The buttons Fix All Widths and
  Fix All Energies of dev stay, and act on the selected levels when more than one is selected.
- **Background poles and missing J^pi.**  The red text of stage 2 named the J^pi without a level and said nothing
  of what to do.  It now says: "No active level carries these J^pi, and 'Hard-sphere scattering in every J^pi' is
  off, so they are left out of the calculation (no hard-sphere phase): switch the option on, or add a level of that
  J^pi (a click on one fills the add bar)."  Each J^pi is a link that fills the add bar.  A background pole is an
  ordinary level far from the data, usually with its energy fixed; "Add background pole of this J^pi" puts one 10 MeV
  above the highest level of the J^pi, energy fixed, widths 0, its energy opened for editing (the 10 MeV is a starting
  value to be edited, not a rule).

### 11.4 The channels and the details pane

The channel table: fix box, pair in nuclear notation (`p + 15N`, `γ + 16O(6.13)`), s, l (or the multipole, E1, M1,
GT, F), the value with its meaning and unit (11.2), and, for a particle channel, the reduced width as a fraction of
the Wigner limit, theta^2 = gamma^2 / gamma_W^2.  The details pane: the pair's particles, threshold and channel
radius (the channel's own radius from `<channelRadii>` when a record names it, "own; pair a" beside it, as dev did
with its radii table), E_c = E_x - S - E_x(heavy) - E_x(light), and at the level energy the penetrability P (or the
bound-state factor below threshold), the shift function S and dS/dE, the Wigner limit gamma_W^2 = 3 hbar^2 / (2 mu
a^2), the single-particle width Gamma_sp = 2 P gamma_W^2, the observed reduced width gamma^2 = Gamma / (2 P) (or C^2
/ (2 P) for an ANC) and theta^2.  Every number is the facade's (11.5), from the engine's own functions; the GUI only
shows them.  gamma^2 = Gamma / (2 P) is the observed reduced width (the thin-level value); Brune's gamma~^2 differs
from it by the factor 1 + sum gamma^2 dS/dE (level_parameters.md section 2), which needs all the level's widths and
is the engine's report (`parameters.out`), not this pane's.

### 11.5 Facade additions (`api/front/`, file `src/FrontLevels.cpp`, cases in `front_test.cpp`)

- `LevelColumnNames()`, `LevelColumnIndex(name)`: the columns of a `<levels>` row (`io::LevelColumnNames`), so that
  `gui/` names a column by its name and types no position.
- `ChannelAtLevel(row)`: what the value of a `<levels>` row is (kind, symbol, unit, in words) and the channel's
  quantities at the row's level energy: E_c, P, S, dS/dE (the engine's `ParticleChannelValues` on the pair the
  engine builds from the row, `PPair(LevelRow)`, as the binding's level doors do), gamma_W^2
  (`physics::wigner_limit`), Gamma_sp (`physics::single_particle_width`), gamma^2 and theta^2.
- `ChannelRadius(project, key, l, 2s, 2J, pairRadius)`: the channel's radius from the project's `<channelRadii>`
  (`experiment::ChannelRadiusFor` on the engine's build of the records), with the record that gives it.
- `PairUses(project, key)`: the data sets and extrapolations whose reaction names the pair (the engine's build:
  entrance and exit keys), for the confirmation of a pair's removal.

### 11.6 The Particle Pairs tab

Columns with their units in the header (J^pi of each particle in one column, masses in u, energies in MeV, radius
in fm), the pair in nuclear notation and its type as words (particle, gamma, beta).  Edit in place: separation
energy, excitation energies, channel radius (numbers, refused in the cell with the reason).  Duplicate (Ctrl+D: the
dialog opens on a copy, as a new pair must differ), remove with a confirmation that names what goes with it: the
levels' channels of the pair (the tab's own channels), the data sets and extrapolations that name the pair
(`PairUses`; the engine refuses them at validation once the pair is gone, so the confirmation says so).  Reordering
is not offered: the pair key is the row, and records name pairs by key.  The add/edit dialog: each particle by
element (drop-down of symbols) and mass number (spin box), Z, mass and spin filled from the mass table, J by a spin
box of halves, parity by a drop-down, the pair type by a drop-down.

### 11.7 Tests (`tests/gui/gui_levels_test.cpp`, label gui)

Each action driven through the widgets (the add bar's fields and Enter, the Del key, Ctrl+D, Ctrl+Z, a cell's
editor), then the project text read back: open T1, 13N and T3 and save without an edit (byte for byte); the first
level selected on open and its channels shown; a level added from the bar (its rows in the saved file); a J^pi and an
energy edited in place (rows read back; an invalid energy refused with the model unchanged); a width edited in place;
two levels removed with Del after one confirmation; duplicate; undo of each back to the opened text byte for byte and
redo; the filter, the search and "only included" (rows shown); bulk fix of the selection; the details pane's numbers
equal to the facade's; the channel value's unit by kind; a pair's cell edited in place; a pair's removal message
naming its data sets.

### 11.8 Parity with dev's two tabs, item by item

"dev" is `wt-devgui/gui` (the PI's measure); "stage 2" the program before this section; "now" after it.  Open rows
are marked **open**.

| dev's action or display | Stage 2 | Now |
|---|---|---|
| Pairs: table of light/heavy particle, spins, excitation, separation energy, radius, light excitation | same columns | same; header units (11.6) |
| Pairs: "+" add dialog (light and heavy particle by isotope text "12C", J, parity, Z, M, excitation energies, separation energy, radius, pair type, E1/E2 external capture) | same dialog | same dialog; the isotope fields complete from the mass table (p, d, t, a and every AME2020 nuclide: chosen, not typed). **Open**: J by a spin box of halves and the isotope as element drop-down + A spin box (11.6) are not done; J is still a validated text field (0, 0.5, 1, ...) |
| Pairs: duplicate a pair (11.6) | none | **open** (not done) |
| Pairs: "-" remove; first pair must be a particle pair; no photon entrance | same | same, plus a confirmation naming the channels and the data sets that use the pair (`PairUses`) |
| Pairs: double click edits the pair in the dialog | same | same; simple cells also in place |
| Pairs: "Masses from AME2020..." (compare and fill every pair, MassCheckDialog) | same | same |
| Pairs: "Fill masses and S" in the dialog from the mass table by Z and A | same | same |
| Pairs: compound-nucleus column when several nuclei | same | same |
| Pairs: per-channel radii table (every particle channel of the active levels, own radius bold, "Clear own radius") | the generic records panel of `<channelRadii>` (forms agent's `RecordsPanel`) | records panel unchanged; the channel's own radius shown in the Levels tab's details ("own; pair a"), from `ChannelRadius` |
| Pairs: isotopic abundances of samples (natural targets) | moved to the target records' `isotope` field (Experimental Effects tab) | unchanged (not this tab in format 3) |
| Levels: table Include?/Fix?/J^pi/Energy, compound nucleus column, nucleus filter | same | same, plus search, J^pi filter with counts, only included, count, J^pi group in bold |
| Levels: "+" dialog (J^pi from a list of those with channels, energy, nucleus) | same | same, plus the add bar, Insert, Ctrl+D, background pole |
| Levels: "-" remove one level | same | Del / "-" / menu for several, one confirmation |
| Levels: double click edits J^pi and E in the dialog | same | in place (J spin box + parity toggle, E); the dialog in the context menu |
| Levels: "NDS" import of ENSDF levels from the IAEA (IAEALevelDialog: J^pi choices for ambiguous assignments) | same | same (an undo entry) |
| Levels: Fix All Widths, Fix All Energies | same | same; on the selection when several are selected; fix/free both ways in the menu |
| Levels: Export LaTeX (clipboard or file) | same | same |
| Levels: header click on Include?/Fix? does not sort (LevelsHeaderView) | same | same |
| Channels: Fix?, pair, s, l (E1/M1/GT/F) of the selected level, bold when the width is not 0 | same; empty until a level is clicked | the first level selected on opening; value, meaning and unit, theta^2 columns; value in place |
| Configuration: maximum l, multipolarity, multipolarities per decay | same, plus hard-sphere option and missing-J^pi text | the text says what to do, links fill the add bar |
| Details: level, pair, particles' spins, Z, M, g, excitation, separation energy, channel radius (own from the radii table) | same, pair radius only | same, own radius from `<channelRadii>`; E_c, P, S, dS/dE, gamma_W^2, Gamma_sp, gamma^2, theta^2 from the facade |
| Details: reduced width / ANC / mu / Q / B box with its unit | same (kind decided in `gui/`) | same box; the kind from the facade (`ChannelAtLevel`) |
| Details: "Wigner Limit" button (Gamma_sp of the channel, eV) | same, `SingleParticleWidth` | shown at once (the facade's Gamma_sp at the level energy) |
| Undo | none | Ctrl+Z / Ctrl+Shift+Z over both tabs |
| Pairs: the pair type as a column | hidden | shown in words |
| Levels: the Insert/Del/Ctrl+D keys, the context menus | none | as 11.2, 11.3 |
## 14. The Physics tab's facade (2026-11-19)

The calls a Physics tab needs are in `Engine.h`, section "Physics": the rows of the physics table and one evaluated
(`PhysicsFunctions`, `EvaluatePhysics`: the rows `pyazr.physics` reads, now plain C++ in `api/physics_table/`), and a
`PhysicsSession` of a saved project (pairs, J^pi groups, the levels' physical energies and widths, the session's
channel functions, one J^pi group's U, T, phase shifts, |A| and det A^-1 on an E_x grid, the THM vertex, line shape
and distortion), each answer a `PhysicsCurves` of series over one axis.  The design, the engine function behind
every curve, the shapes and units, and which calls are slow: `docs/upgrade/physics_tab.md` (section 7 is the
interface).  Test: `api_front`, section (f).

## 15. The Physics tab in the Qt program (U8, agent physqt, 2026-11-20)

The PI (2026-11-19): "It would be nice also to have a tab about physics, where the different R-matrix parts can be
plotted, or THM parts, or collision matrix poles finding with a heatmap etc."; the six pages below were approved the
same day.  The engine side and its interface are `docs/upgrade/physics_tab.md` (section 7 exact); this section is
the window.  Code: `gui/src/PhysicsTab.cpp` (the tab and its pages), `PhysicsWorker.cpp` (the worker threads),
`PhysicsForms.cpp` (an argument form made from a facade row), `HeatmapWidget.cpp`, `gui/include/PlotAxis.h` (the
ticks shared by the two plot widgets).

### 15.1 Layout and one pattern

A list of pages on the left, the page on the right.  Every page: what to draw from drop-downs, the swept argument and
its range (from, to, points, log spacing), Draw (replace) and Add curve (overlay), Clear; the curves with a legend;
the cursor's read-out; log/linear per axis; Reset zoom; Export (PNG, SVG, PDF, CSV: `PlotWidget::exportTo`, the
Plot tab's).  A status line under the plot says what was left out (points outside a domain, the engine's notes).

| Page | Facade | Needs a project |
|---|---|---|
| Functions | `PhysicsFunctions`, `EvaluatePhysics`, `PhysicsStatusText` | no |
| Channels of the project | `PhysicsSession::Pairs`, `ChannelFunctions` | yes |
| R-matrix of the project | `Groups`, `Block`, `Poles` | yes |
| Pole map | `Groups`, `Block` (one call per J group for det A^-1), `Poles` | yes |
| THM | `ThmExperiments`, `ThmVertex`, `ThmLineshape`, `ThmDistortion` | yes, with `<thm>` |
| Stopping | `StoppingFunctions`, `EvaluateStopping`, `StoppingCitation` | no |

Kernel shapes and the level/interference decomposition have no facade call (physics_tab.md 6.1, 6.2): no page.

### 15.2 Nothing typed in `gui/`

The drop-downs come from the facade: a function's arguments (kind, unit, domain, default or example, sweep range and
spacing), its returns (name, unit, doc); the session's pairs (labelled by `Pairs(project)`), J groups, poles, THM
experiments; and what can be drawn from each per-session call.  The last needs words the facade did not have, so
the facade gains (plain C++, `api/front/src/FrontPhysicsPlots.cpp`):

- `PhysicsCalls()`: one row per per-session call (`ChannelFunctions`, `Block`, `ThmVertex`, `ThmLineshape`,
  `ThmDistortion`): title, doc, whether it is slow (a DWBA per energy, a chi^2 evaluation first).
- `PhysicsPlots(call)`: what a page can draw from that call's answer: a title, the series on the vertical axis, the
  series on the horizontal one when it is not the call's axis (the Argand plot: `U_im` against `U_re`, energy the
  curve's parameter), whether only the diagonal (c = c') is meant, whether a log axis suits it, and for a map how its
  rows are made (the series of one answer, or one answer per J group).
- `Block`'s series `T_abs` (|T_cc'|, from the same T as `T_re`, `T_im`), so that the GUI computes no modulus.
- `LastParameterFile(project)`: the `param.sav` the program writes in the project's output directory, when it is
  there ("" otherwise), so that the R-matrix pages can start from the last fit without the GUI naming the file.

### 15.3 Threads

A `PhysicsSession` is opened in a worker thread (0.2-6 s) and every call on it runs in that same thread, one at a
time (the facade's rule).  The session-free pages have a worker of their own, so a slow `coulomb_waves` never waits
for a session's set-up.  A job is a function run in the worker; its result is handed back to the GUI thread by a
queued call; the page shows a busy bar and Cancel.  Cancel sets a flag the job reads between chunks of the energy
grid (a call per chunk of 50 energies for the slow THM distortion, per J group for the map); a set-up that cannot be
stopped mid-way is abandoned: its result is dropped when it arrives.  A newer request supersedes an older one (ticket
numbers).  The window never waits on a worker.

The session reads the saved project (`PhysicsSession::Open` on the file): the tab re-opens it when the project is
opened or saved, or when the parameters choice changes (start values; the last fit's `param.sav` when the facade
finds one; a file chosen).  Without a project the project pages say what they need ("open or save a project");
without `<thm>` the THM page says so.

### 15.4 The R-matrix page

J^pi group, E_x range, quantity (from `PhysicsPlots("Block")`), the channels or channel pairs or level pairs as a
check list (the series' labels).  Vertical dashed markers at the group's poles (`Poles()`: the physical E_x), and a
table of the group's poles beside the plot: J^pi, level, E_x, Gamma (the sum of the observed widths), then one column
per channel of the group with its observed width W (MeV) or its ANC (fm^-1/2).  A click on a pole zooms the plot to
E_x +- max(3 Gamma, 2 % of the range).  The Argand plot draws Im U against Re U per diagonal element with the
excitation energy as the curve's parameter and a marker at the energy of each pole.

### 15.5 The pole map

`HeatmapWidget`: energy on x, one row per J group (log10 |det A^-1|), per pair of open particle channels (|U_cc'|) or
per pair of levels (|A_lm|) of one group, colour the value with a colour bar with numbers.  The colour map is a table
of our own (nine anchors of a viridis-like ramp, dark blue to yellow, lightness increasing monotonically, interpolated
in RGB), readable on the light and the dark paper (the cells are drawn on their own, the frame and text in the
palette's ink).  Zoom with the wheel or a dragged rectangle, pan with the right button, double click resets; the cursor
read-out is (x, row, value).  The poles are drawn on the map: white-ringed points at (E_x, its group's row) on the
det map, vertical ticks at the group's poles on the per-group maps.  A click on a row draws its 1-D cut below the map
(`PlotWidget`) with the same pole markers.  The page's text says what the map is: a real-energy map; a minimum of
|det A^-1| (a dark valley in log10) is where the level matrix is nearly singular on the real axis, the resonance
energy of a narrow level; the complex-energy plane (the poles of U as zeros of det A^-1 continued in E) is not
available because the engine's Coulomb functions and level matrix take real energies only (physics_tab.md 5.3).

### 15.6 Tests (`tests/gui/gui_physqt_test.cpp`, label gui)

Each page driven through its widgets, the drawn arrays compared with a direct facade call: Functions (a row, an
argument changed, a curve added, a point outside the domain left as a gap and counted in the status line);
Channels (T1's pair 1, l = 1: P against `ChannelFunctions`); R-matrix (T1's 1/2+ group: delta against `Block`, the
pole table against `Poles()`, the click on a pole zooms to it; the Argand plot's x and y); Pole map (the map's cells
against `Block`'s `log10_abs_det` per group, the cursor read-out of a cell, a click on a row gives its cut); THM (T2's
LC09 vertex against `ThmVertex`); Stopping (protons in a material against `EvaluateStopping`, the citation shown); the
tab without a project (pages 1 and 6 draw, the project pages say what is needed).  Screenshots light and dark:
`work/qt-shots/u8-physqt/`.

## 16. Round 8, polish: what the quantity decides, kernels drawn, sums of reactions, the pair dialog (agent polish, 2026-11-20)

The PI (2026-11-19): "too many things must be inserted by hand and are not selectable", "the Doppler window and
beam-profile reading must be easy and intuitive", "the level and channels tab should be easy as in the old version,
with some QoL improvements".  Sections 12 and 13 did most of it; this section is what their lists left open, in the
order of the brief, and what a look at the merged program's screenshots (`work/b-u6c-gui/qt-shots/`) found.

### 16.1 What the screenshots show (before)

- A data set's form shows `J`, `l`, `s`, `operator`, `expansion`, `orders`, `shape`, `reference`, ... for every
  quantity: the fields the record's quantity decides (`ByQ` in the schema) are all shown, typed lines that mean
  nothing for a cross section.
- "T" beside every field: an unexplained letter (it switches the field to its text).
- An optional yes/no word (`active`, `detailed_balance`) shows "(none)" where the default ("yes") applies.
- The Segments tab opens with a three-line sentence over the table; an empty section (Per-channel radii, Gamma
  Decays, Isospin) shows a large empty grey frame under its empty table.
- Headers spell "J^pi" where the Levels tab writes J with a superscript pi.
- No Doppler, beam-spread or energy-resolution curve: only a beam profile is drawn, without its width in numbers.
- A sum or a ratio of reactions is a text line.
- The pair dialog: J a validated text line, the nuclei text lines with a completer; no "duplicate a pair"; every
  field shown for every pair type.

### 16.2 Fields decided by the quantity

Facade: `QuantityFieldRules(quantity, rules)`: the rows of the quantity's `Quantity::fields`
(`experiment/src/Quantities.cpp`): field, required, and the condition in words when the rule holds only under one
(`Describe(Condition)`, "every reaction term has a photon exit").  False for a quantity the table has not.

Form (`RecordsPanel`): a field with `FieldInfo::byQuantity` is shown only when the record's quantity lists it; its
label carries " *" when the quantity requires it, and its tool tip the condition.  A change of the quantity shows and
hides the rows at once; a field that disappears keeps its editor and its text (the user may change the quantity
back).  On Apply a hidden field is not written; when it held a value, the status line says which values were dropped
and why ("dropped J, l: quantity 'sigma' does not use them").  An unknown quantity (being typed) hides nothing.

Add dialog: the quantity's required fields are added to the dialog's rows; when the quantity changes, the rows are
made again with the values of the fields both quantities have kept, and the unit and the columns prefilled anew for
the new quantity (`DefaultColumns`, `QuantityUnits`).

### 16.3 Kernels drawn: Doppler, beam spread, energy resolution, beam profile

Facade (`api/front/src/FrontPolish.cpp`): `KernelPreviewOf(project, section, record, user, E_lab, points, preview,
why)`, the set-up call physics_tab.md section 6.2 asked for, for the kernels a record of `<targets>` selects:

1. The record (as the form holds it, applied or not) is put into a copy of the project, which is built by the
   engine's reader (`experiment::ReadFormat3Text`, as `PairUses`): the data set or extrapolation `user` (default:
   the first that names the record) gives its entrance pair (masses, charges: `experiment::BeamCMFactor`) and its
   `TargetEffectSpec` (the target, beam and detector it names, as the engine builds them).
2. One reduced spec per kernel of the effect (the Doppler block alone, the beam spread alone, the table kernel alone,
   the profile alone) makes an engine `TargetEffect(spec, Config)` (`src/TargetEffect.cpp`, the constructor a run
   uses), whose `Kernels()` and `KernelParametersFor(config)` are the run's: the Doppler layout temperatures, a
   sigma formula through the engine's `Equation`, a table kernel's values in engine units.
3. The shape at E_0: the kernel's own weights on a uniform mesh of nodes over its support (`EffectSupport`), a
   resolution kernel's by its `LinearForm` fold (the weights the gradient reads), the Doppler broadening's by its
   `broadeningWeights` at E_0; the density is weight / node spacing, in the lab frame of the beam (x = E_c.m. / f,
   y per lab MeV); the FWHM by linear interpolation at half the maximum, in keV lab (and c.m.).  The beam profile is
   a lab distribution by itself: `BeamProfileWeight` over `BeamProfileSupport`, independent of E_0.
4. E_0 (lab MeV): given, or the middle of the user's data (its data file's energy column through the engine's
   `RowToEngine`, inside its energy window), or of an extrapolation's grid.

Cases (`front_test.cpp`, `PolishChecks`): the closed forms the kernels' own tests use (`experiment/tests/
kernels_test.cpp`, E_0 = 1 MeV c.m., f = 1/1.2): rectangular of width w = 20 keV lab: FWHM 20 keV, area 1;
triangular of base 20 keV: FWHM 10 keV; Gaussian sigma 1 keV lab: FWHM 2 sqrt(2 ln 2) keV; free-gas Doppler at T:
FWHM = 2 sqrt(2 ln 2) sqrt(2 E kT m/M) (lab-equivalent energy, E >> kT; the kernel is a Gaussian in velocity of
standard deviation u/sqrt 2, u^2 = kT m/M), and its area 1.

Form: beside the Doppler, beam spread, energy resolution and profile boxes, one preview panel: the curves (one per
kernel the record selects), "FWHM 1.23 keV (lab)" under each, the data set drop-down (the records that use it) and
the energy E_lab; redrawn as the form is edited.  A record no data set uses is drawn for the first particle pair at
the energy typed (1 MeV to start), and says so.

### 16.4 Sums and ratios of reactions

Facade: `ParseReactionExpression(project, text, expr, why)` / `ReactionExpressionText(expr)`: the engine's parser
(`experiment::ParseReaction`) gives the operation (one reaction, sum, ratio) and per term its scale (as written), the
reaction as written, its entrance and exit pair keys (`PairsNamed`, as `ReactionPairs`) and its fixed angle (number,
unit, frame).  The text is written term by term as the grammar has it (`0.5*20Ne(n,a)17O + 15N(p,a)12C`,
`15N(p,a)12C @ 90 deg cm / 15N(p,p)15N @ 90 deg cm`).  Editor: the operation as a drop-down; one row per term: weight,
entrance and exit pair drop-downs, an optional fixed angle; "+" and "-" rows.  A term whose pairs the project has not
(another compound nucleus) keeps its reaction text in a line.  The round-trip rule of section 12 holds: unedited, the
text is the text read.

### 16.5 Defaults shown

An optional word field (enum) offers its default as the empty item, written "yes (default)" in grey; an optional
number or word line shows "default: <value>" as its placeholder.  Nothing is written for the default.

### 16.6 The pair dialog and the Pairs tab

Each particle: element by symbol (a drop-down of the mass table's elements, or Z typed) and A by a spin box, mass,
spin and parity filled from the table (dev's `AddPairDialog`), still editable; J by a spin box of halves and the
parity by a +/- toggle; the pair type by a drop-down that hides what that type does not use (a photon pair: no light
particle, no channel radius; a beta pair: no external capture).  Pairs tab: Duplicate (Ctrl+D) opens the dialog on a
copy.

### 16.7 Levels: the channel rule behind the facade

Facade: `AllowedChannels(pairRows, 2J, parity, limits, pairKeys, channels, why)`: the engine's
`experiment::AllowedChannels` on a document whose `<levels>` holds one pair row per unsaved pair (the tab's pairs,
made by the tab's own row writer), so that the tab and pyazr offer one rule.  Two rules the GUI's copy had and the
engine's function lacks are applied after it, each naming the engine's refusal it avoids: identical particles take
l + s even only (`CNuc::CheckIdenticalChannels`), and a photon channel needs J and J_f both integer or both
half-integer.  Test: for every J^pi up to the pairs' largest J of T1, T2, T3 and 13N, the facade's list equals the
tab's old `calculateChannels` (then the copy is deleted).  The tab's edits per action through
`experiment::LevelEdits` stay open: the tab holds its three models and the undo stack on them, and writes
`<levels>` on save; moving every action to the document's edits is a rewrite of the tab, not a contained change.

### 16.8 Small things

The "T" toggle becomes a tool button with a text-cursor icon and the tool tip "Edit this field as text (its
grammar: ...)"; the Segments help is one short line; an empty section shows its hint and no empty form frame; a
schema title "J^pi" is shown as J with a superscript pi.  A spin (`J`, `s`, a datum's J^pi) is a spin box of halves,
with a +/- toggle for a spin with parity; a pair (a channel radius's, a potential's, a gamma decay's final state) a
drop-down of the project's pairs, still editable.  The sections not looked at in round 7 (`<modelData>`,
`<potentials>`, `<channelRadii>`, `<gammaDecays>`, `<isospin>`) are grabbed and read one by one.

### 16.10 The record pop-up (added by the director's message of 2026-11-20)

The PI (2026-11-20): "James's just told me that a pop-up for adding the segments and extrapolations could be nice."
dev's `AddSegDataDialog` and `AddSegTestDialog` held a whole segment.  `RecordDialog` (`gui/src/RecordDialog.cpp`) is
that pop-up for any record kind, from the schema: the kind's required fields, its summary fields (for a data set:
reaction, quantity, unit, data file, columns, energy and angle windows, normalization with Fit and the shared
records, target, beam, detector; for an extrapolation: reaction, quantity, unit, the energy and angle grids, target,
beam, detector), the fields its quantity requires (remade when the quantity changes, as the Add dialog of 15.2), and
in edit mode every field the record gives.  The data file's first lines are shown under it, with the number of rows
and columns of numbers; the columns are made as many as the file has (`front::ColumnsForFile`: the quantity's
`DefaultColumns`, then the role the engine skips).  OK checks the record with the engine (a copy of the project,
`Validate`): each refusal under its field, the dialog stays; OK again writes it as it is.  "Add another" writes it
and keeps the dialog with the same choices and the next name.  A double click on a row (or Edit...) opens the record
in it (a cell is then edited in place by F2 or a click on the selected cell); unedited, OK moves no byte.  The form
below the table stays.

### 16.9 Tests

`tests/gui/gui_polish_test.cpp` (label gui): each behaviour through the widgets, the project text read back; the
round-trip check of section 12 (`gui_forms`) covers the new widgets.  `api_front` (`PolishChecks`).

## 17. The Overview page: the evaluation and its fit at a glance (U8, agent overview, 2026-11-20)

The PI (2026-11-20): "a first 'welcome' page with a brief overview of the current fit/status of the evaluation could
be nice to have."  The start page (section 11) is shown while no project is open; this page is the first tab of an
open project, selected when a project opens.  It answers, without typing, "what is this evaluation and where does
the fit stand?".  It reads; it never edits the project and never runs the engine on the GUI thread.

**What it shows** (cards in a scroll area; three columns from about 1300 px of width, two from 850, else one):

1. *What to look at next* (the first card, the whole width): plain sentences made from the other cards' numbers
   only, no physics judgement: the project does not validate (errors, warnings), there is no run yet, the outputs
   are older than the project file, the fit ended with a status other than `converged` (the engine's word), N data
   sets have chi^2/N above 3, N normalizations are more than 2 sigma from their prior, N parameters ended at a limit,
   N free parameters have no error after a fit, N active data sets were left out by the run (no point in their
   window).  Each is a link to the tab and record concerned (Diagnostics, Calculate, Segments and the record,
   Fitting Settings).  Quick actions: Validate, Calculate, Fit, Open Plot (the window's own actions).
2. *The project*: the file; the compound nuclei; the pairs in nuclear notation with their thresholds (E_x of the
   compound nucleus, MeV); the levels per J^pi (a row of bars); data sets active / all and extrapolations active /
   all; the records of the experimental effects (`<targets>`: targets, beams, detectors) and how many of them the
   active data sets name; the free parameters by kind (energy, width, norm, shift, apparatus, ...); the basis
   (Brune, formal (Lane-Thomas), Park) and A- or R-matrix; external capture on (which pairs) or off; every option of
   the calculation (`io::ConfigKeys()`' option rows) the project sets away from its default; the fitter chosen in
   Fitting Settings; the validity (a click opens the Diagnostics).
3. *The last run*: the command (fit or calculate, inferred from the files, below), when, a stale mark when the project
   file is newer than the run's outputs ("the project changed since this run"), the fit's status in the engine's
   words (`fitStatus.out`: status, minimizer, calls), and four numbers: total chi^2 of the data (`chiSquared.out`'s
   `Total-Chi-Squared`), the number of points, the free parameters, chi^2 per degree of freedom chi^2/(N - p); the
   objective's other totals of the file (norms, priors, ...) in one line.  A sortable table per data set: name,
   reaction, N, chi^2, chi^2/N with a horizontal bar (the bar's length chi^2/N over the largest), the norm the run used
   and its pull when the norm has a prior; the three worst rows and every row above 3 highlighted.  A click on a row
   opens the data set in the Plot tab (`PlotTab::selectRecords`).  Parameters at a limit or with no error, by name.
   Without a run: "No run yet" and the two buttons Calculate and Fit.
4. *Charts*: chi^2/N per data set as bars (a line at 1), and, after a fit run from this window, the best chi^2
   against the evaluation (the run's progress records, `RunProgress`, drawn by the Calculate tab's `ChiSquaredTrace`):
   the engine writes no file of a fit's progress, so a fit of an earlier session has no curve (the card says so).

**The facade** (`api/front/src/FrontOverview.cpp`, declared in `Engine.h` under "The Overview page"; plain C++):

- `ProjectSummary SummarizeProject(const Project &)`: from the text as it stands and the engine's build of it
  (`experiment::ReadFormat3Text`, the reader `--validate` and `ReadCurves` use; no set-up of the levels): the pairs
  (`Pairs`), the compound nuclei and the levels per J^pi group (`experiment::LevelTablesOfRows`: the engine's own
  grouping), the data sets and extrapolations (active from the build's specs), the effect records by kind and how many
  of them an active data set names (a field whose value is the record's name), the basis and the matrix from `<config>`
  (`use_brune`, `use_park`, the positional `amatrix`), the pairs with external capture on an active row
  (`LevelTables::externalCapturePairs`), and the option rows (`io::ConfigKeys()`) with the value the project gives or
  the default.  Milliseconds: called on the GUI thread.
- `RunSummary ReadLastRun(const Project &)`: the files of the project's output directory as they stand.
  `chiSquared.out` (the engine's writer, `WorkingCopy::WriteChiSquaredFile`: one line per data set the run used with
  key, chi^2, N, the norm used and the norm's prior chi^2, then the total line of `label: value` fields, every field
  kept in its order), matched to the records by key through the build (as `ReadCurves`); `fitStatus.out` (key / value
  lines, `WriteFitStatus`); the modification times of the output files and of the project file, in seconds since 1970.
  The pull of a norm with a prior is sign(norm - centre) sqrt(norm chi^2), the centre being the build's `normCentre`
  (or the start value): the number the file gives, signed.  Milliseconds.
- `bool ReadRunParameters(projectFile, outputDirectory, RunParameters &, why)`: the parameters of the saved project
  as the engine sets them up (`ReadParameters`: kinds, fixed flags, limits), the free ones counted by kind, and,
  read against the run's parameter file (`param.sav` after a fit, else `param.par`, `ReadParameterFile`), those that
  ended at a limit (|value - limit| <= 1e-6 max(1, |limit|), in the fit's units) or, after a fit, with error 0.
  It sets up a session: up to seconds for a project with external capture.  The page runs it in a worker thread
  (`QThread::create`), not while a run is in progress, the newest request only.  The set-up writes its
  external-capture integrals into its output directory: `ReadParameters` has an overload with a scratch directory
  (`FrontParameters.cpp`, five lines), a temporary directory that `ReadRunParameters` fills with the output
  directory's `intEC.dat` (reused when its signature fits) and removes after: the project's outputs are read, never
  written (a first version wrote `intEC.dat` there and `gui_window`'s byte-for-byte comparison of a run from the
  window with the program's caught it).
- `double ChiSquaredPerDegreeOfFreedom(const RunSummary &, const RunParameters &)`: chi^2/(N - p), NaN when N <= p.
- `std::vector<InputFile> InputFiles(const Project &)`: the files the active records read (a data set's data and
  covariance files, an extrapolation's grid file), resolved as the engine opens them; `ReadLastRun` names the
  records whose file is newer than the run (`changedInputs`, stale too; `projectNewer` for the project file).

**Which command made the files.**  The program does not write its command into the output directory, and the
facade's run must keep writing the program's files byte for byte (`api_front` (d)).  The rule, from the order in
which a run writes: a fit removes `fitStatus.out` at its start and writes it after the fitter ends, before the final
evaluation writes `chiSquared.out`; every run without `--parameter-file` writes `param.par` at its set-up, first.
So the files are a fit's when `fitStatus.out` is there, not newer than `chiSquared.out`, and not older than
`param.par` (or there is no `param.par`); else a calculation's; with only `AZUREOut_*.extrap` files, an
extrapolation's.  A calculation with `--parameter-file` after a fit writes no `param.par` and is taken for the fit
(stated on the page as "inferred from the files").

**Stale.**  The outputs are stale when the project file's modification time is later than `chiSquared.out`'s (or,
for an extrapolation, the newest `.extrap`'s).  An edit that is not saved does not make them stale: the run reads the
saved file, and the page says "modified, not saved" beside it.

**When it refreshes** (the one block of `AZURESetup.cpp` that adds the tab): a project opened (and the tab selected),
the end of a run, a save (the Save and Save As actions), an edit of a section (`ProjectHolder::sectionEdited`, after
0.2 s of quiet), a validation (`DiagnosticsPanel::validated`), and the page shown (after `commitTabs`, so that an edit
of the Levels tab is counted).  A refresh reads files only; the parameters' worker starts when the page is shown.

**Not done**: the points of an inactive data set (the data file would have to be read through the set-up); a
fit's convergence curve from an earlier session (no file); a per-data-set chi^2 of an extrapolation-only run (none
exists).

**Tests** `tests/gui/gui_overview_test.cpp` (label `gui`): T1 and T2 opened: the cards' numbers equal the facade's
(pairs, levels per J^pi, data sets, options); a calculation run through the window: the page shows its total chi^2 and
one row per data set with the chi^2 of the run's `RunResult`; an edit and a save: the stale mark appears; a project
with no outputs: "No run yet" and the two buttons.  `api_front`: `OverviewChecks` (a calculation and a fit run in the
test, and the program's own files of a run of `AZURE2`).

## 18. Changes on disk: the window follows its files (U8, agent overview, 2026-11-20)

The PI (2026-11-20, passed on by the director): "I just want the GUI to auto update if something in the files
changes."  A project is edited by more than this window: a text editor, pyazr, a script, the command line's runs.
The window follows its files; it never overwrites either side without a click.

**What is watched** (`ProjectWatcher`, `gui/src/ProjectWatcher.cpp`, a `QFileSystemWatcher`): the project file and its
directory, the input files of the active records (the facade's `InputFiles`), the parameter file of the last run
started (`--parameter-file=`), the output directory and in it the files the window shows: `chiSquared.out`,
`fitStatus.out`, `AZUREOut_*`, `param.sav`, `samples.mcmc`.  A file written to a temporary name and renamed (as
`Project::Save` and pyazr write) loses its watch: every path is added again after each report.  A change is reported
once every watched file has kept its size and time for a quiet time (0.4 s), so a file being written is never read
half-way; an output file the facade still cannot match (a block count against `chiSquared.out`) only gives a note,
never an error, and is read again at the next change.

**The project file** is compared by content (SHA-1), not by time: bytes equal to the window's own text (its own save,
detected at the notification, before another edit can come) or to the bytes last seen are no change.  A real change:
- no unsaved edit in the window: the project is read again at once; the tab shown and the record selected in each
  records panel are kept where the record still exists; the status bar says "Project reloaded: changed on disk";
- unsaved edits: neither side is overwritten.  A bar under the tool bar, not modal: "The project changed on disk,
  and this window has unsaved changes", with **Reload (discard mine)**, **Keep mine** (the bytes on disk are taken as
  seen: not asked again until they change again; the next Save writes the window's version) and **Show differences**
  (a plain line diff, `ProjectWatcher::lineDiff`, of the disk's text against the window's, in a dialog that is not
  modal either).

**Outputs** of a run outside the window: the Overview, the Plot tab (its check boxes kept, and its zoom when the user
had zoomed: the view is restored after the new curves are read) and the Calculate tab's list of data set names read
again; the status bar says so.  While the window's own run is in progress nothing is reported (its files are being
written); its end refreshes the window as before, and the watcher takes the outputs as they then stand as seen.
**A data file** rewritten: the Overview's stale mark names the data set (`changedInputs`) and its step links to the
record; the plot reads its files again (the data drawn are the last run's copy until the next run).

**View > Follow Changes on Disk**: on by default, kept in `QSettings` (`view/followDisk`); off, nothing is watched.

**Hooks**: the same block of `AZURESetup.cpp` as the Overview's (the watcher follows the project on open, edit and
save; the run's start and end).  `ProjectHolder` is not changed.

**Not done**: the Levels tab's selected level and the scroll positions of tables are not restored after a reload (the
records panels' selections are); the Calculate tab's chi^2 summary is that of the window's last run (the Overview
shows an outside run's); a change of a file the records name but the engine's build does not list (a stopping table, a
beam profile file) is not watched.

**Tests** (`tests/gui/gui_overview_test.cpp`, part (f)): the window's own Save causes no reload; the project edited
outside with no unsaved edit is re-read (the Segments tab still shown, the new norm in its table, no click); with
unsaved edits the bar appears, the window keeps its value and the disk its own, Show differences lists both lines,
Keep mine hides the bar and changes nothing, a Save then writes the window's version without a reload; a run of the
program outside changes the Overview's chi^2 without a click; a data file rewritten makes the stale mark name its data
set; following off, an outside edit is not read and the choice is kept.

## 19. For an occasional user: no boxes on opening, tables that fit, an expert switch, old lines repaired, less prose (agent gui-casual, 2026-11-24)

The PI (2026-11-24): "it is still full of options that people might not need if they are not experts ... the data
[tab] does not work very well because the bottom part covers everything ... errors when opening the examples ... like
20 pop ups ... the conversion not always works due to some differences in the segment lines or target effect lines
... some parts of the GUI are too verbose".  The audit (work/gui-casual/AUDIT.md, scratch: every example and test
project of the start page opened through `AZURESetup::open` by a harness that records and closes each modal dialog,
grabs each tab and sub-tab at 1280x720, 1280x800 and 1440x900, lists visible labels above 140 characters and each
table's visible rows) gave the list this section answers.

### 19.1 The pop-ups on opening (root cause)

`examples/c12c12_tumino2018` raised 26 modal "Duplicate Pair" boxes, one per `<levels>` row of pair key 6.  The
project names 12C+12C under key 1 (the THM data's widths) and key 6 (the direct data's widths) on purpose.  The
Levels tab's reader (`LevelsTab::readLevels`) sent each new key through `PairsTab::addPair`, whose duplicate check is
for a pair the user types: it refused key 6 with a box per row and never added it, so the channels of key 6 showed
"n+?" and a save after a Levels edit would have written them with an empty pair.  Now a pair read from the file goes
to its own key (`PairsModel::pairAt`, `addPair(..., fromFile)`); the check of a typed pair is unchanged.  The other
16 projects opened with no box.

### 19.2 The notes bar

What there is to know about a project just opened is one bar under the tool bar (`NotesBar`): the engine's check
("The engine's check: Valid, 50 warning(s)"), a `<levels>` the Levels tab could not read (was a modal box), the
converter's report and the lines repaired (was a modal "Converted" box).  The bar shows the count and the first note;
"Details" opens a window that is not modal (all notes; "Show Diagnostics" for the check); "Dismiss" hides it until
the next project.  The Diagnostics dock opens by itself only for errors or after Validate; warnings no longer open
it on every open (13N: 150 of 720 px).

### 19.3 Tables that fit

Every records panel (`RecordsPanel`: data sets, extrapolations, model data, targets, beams, detectors, potentials,
channel radii, gamma decays, isospin) is a vertical splitter: the table keeps at least five rows (minimum height), its
first height is its rows up to ten (at most 60 % of the panel), the form below can be closed (the "Form" button or
dragging the handle to the bottom; a double click on a row opens the record's own window as before), and the
splitter's state is kept per panel in QSettings (`layout/split_<section>`).  Before: stretch 2:5 and sizes {220, 550},
so 13N's 16 data sets showed 2 rows at 1280x720; now 11 (12 at 800 px, 16 at 900 px).  The Pairs tab's per-channel
radii and the Levels tab's gamma decays and isospin sit in a splitter below the tab's content (`RecordExtras`), a
quarter of the height at most at first; their sub-tabs carry the record count.  The Levels list shows 11-12 rows at
720 px (7-9 before).

### 19.4 Standard and expert view

One switch: View > Show Expert Options, the start page's box "Show expert options" and the status bar's "Standard
view / Expert view"; off by default, kept in QSettings `view/expertOptions` (`ExpertMode.h`).  The window calls each
tab's `setExpertMode(bool)`.  The rule: an expert item is hidden in standard view only while it is at its default
(no record, no line other than comments, no value set); otherwise it is shown in either view and its tool tip says
"An expert option, shown because the project sets it", so nothing hidden is in effect.  Project files and the
engine's behaviour do not change with the switch (gui_casual (e) saves before and after and compares the bytes).

| Where | Hidden in standard view (unless in use) |
|---|---|
| Tabs | Nuclear Potential (no potential record), THM (no `<thm>` line), MCMC (no `<mcmc>` line) |
| Particle Pairs | Per-channel radii; in the Potential panel the matching radius and step (at 15 fm, 0.0275 fm), the waves' own radius, diffuseness or width, B_bg, Subtract, Capture and q E1/E2 columns no wave uses, the engine's codes (section 20.5) |
| Levels and Channels | Gamma Decays, Isospin; the two gamma multipolarity limits (no photon pair); Export LaTeX |
| Segments | Model Data |
| Every records table | the Kind column when all rows are of one kind; columns empty in every row |
| Fitting Settings | call limit, covariance refreeze passes (0), the Priors box (no prior covariance file), the text pages Parameter Settings and Sampler (MCMC) |
| Calculate | the commands minos and mcmc in the list (the MCMC tab runs mcmc); every option but --parameter-file, --covariance-band, --rate-entrance/exit, --temperature-*, --delta-chi2, --walkers, --steps; each option's help line (its tool tip stays) |
| Physics | the pole map page; the THM page without `<thm>` |
| Menus | Tools (pyazr's child processes) |

Not classified as expert (kept): Experimental Effects (targets, beams, detectors are needed for most data), the
record forms' "Every field" (the forms already hide rare fields), the Configure menu, the Plot tab, Physics'
Functions, Channels, R-matrix and Stopping pages.

### 19.5 Old lines the converter could not read

The repository's 182 old projects and the public 12C(p,g) project converted already; the failures came from lines
written by hand or by other versions.  Constructed variants of the old 13N fixture (27, scratch `conv/variants.py`)
gave: refused although unambiguous (BOM; a `#` comment line; a quoted segment list with a blank; an unquoted file
name with a blank when the file exists; a target line ending after its empty stopping equation), a crash (a data line
without a file: an uncaught exception), a silent misreading (a decimal-comma shift taken for the data file's name)
and refusals without the file line or a way out (a data line short of a field, a test line short of isDiff, a decimal
comma).  `convert/` now reads the unambiguous variants with a note each, refuses the no-file and decimal-comma lines,
and attaches to a line refusal a `LineProblem` (`LineRepair.h`): the file line number (the format-2 step does not move
these sections), the text, the fields expected and the readings proposed, each checked to read with the old
grammar (`OldLineReads`); none is applied by the converter.  The refusal text ends with the same diagnosis, so
`AZURE2 --convert` and `pyazr.convert_azr` print it.  The facade passes it as `ConvertLineProblem`; the window's
`ConvertRepairDialog` shows the line editable, the readings as buttons and "Convert again", which converts a copy
`<name>.repaired.azr` (`WriteRepairedCopy`; the old file is never written).  Tests: `convert_line_repair`, gui_casual
(d).

### 19.6 Less prose

Explanations moved to tool tips or a "?" button; numbers and states stay: the records panels' help sentence (a "?"
beside the buttons), the text panels' paragraph, the Fitting tab's prior paragraph, the Calculate options' help lines
(standard view), the Levels tab's missing-J^pi paragraph (one red line, the explanation in its tip), the Overview's
"No run yet" paragraph, project path, pair thresholds and chart note, the Physics function's formula and source and
the pole map's paragraph (one line each, the rest in the tip), the start page's eleven lines about the tabs (now the
tabs' tool tips), the R-matrix page's list of every level energy (the pole table lists them), the Physics session line.
The plot's pole labels are no longer drawn over each other.  GUI tests whose expectations changed on purpose:
gui_window's File > Convert no longer answers a report box (a note now); gui_levels reads "switch the option on" from
the missing-J^pi label's tool tip; gui_polish finds the pairs table by its name `pairsView` (the radii table shares the
Pairs tab's splitter now).

### 19.7 Tests

`tests/gui/gui_casual_test.cpp` (label gui): (a) every example and test project opens with no modal dialog, the pairs
at their keys; (b) the notes bar; (c) the data-set table at 1280x720 shows at least eight rows, Form closes the form,
the choice is kept, the Levels list at least ten rows, empty extras hidden; (d) the converter's repair path, byte for
byte against the unmodified old file's conversion; (e) the expert switch hides and shows, an in-use item is shown in
standard view, the file is unchanged.  `convert/tests/line_repair_test.cpp` (ctest `convert_line_repair`).

### 19.8 Second review: a reviewer's pass and a casual user's (2026-11-24)

The PI: "Review it again, both for a casual user and for bugs and fix them."  A review of the diff `43ac5acd..991118ca`
and a pass through every tab, sub-tab and Physics page of the 14 projects of the start page, New Project and the start
page (harness `work/gui-casual/audit/`, now also START, NEW and a run: `AUDIT_RUN=calculate|fit`), at 1280x720 and
1440x900, standard and expert view, before and after a Calculate and a short Fit.

**Holes in the rule "hidden only at its default".**  (1) The gamma multipolarity limits were hidden without a photon
pair and re-checked only on opening and on the switch: a photon pair added in standard view generated its channels
with a limit the user could not see (1, read from a file without photon channels).  They follow the pairs now
(`LevelsTab::updateChannelsPairAddedEdited`, `...PairRemoved`).  (2) The Fitting tab's Parameter Settings and
Sampler pages were re-checked only on opening and on the switch, while a row of the Parameters table writes
`<parameterSettings>`: the page now follows `sectionEdited`.  (3) The THM tab's keys are classified (open item of the
first pass): in standard view an experiment shows beam, target, spectator, Ebeam, ps and background, and every other
key (psNodes, distortion, opticalAA/SF, the vertex model and its ff keys, spectator angles, cbackground, ...) only
when the experiment gives it; a `<thm>` option only when the section gives it.

**Forms and tables.**  A field the schema requires only for some records of its kind (`RequiredWhen`: a target's
active nucleus and areal density for kinds layer, infinite and sample; its stopping and straggling for layer and
infinite) was marked required on every record: natural_neon's valid target of kind `none` showed red "Required:"
lines.  `RecordsPanel::applyConditions` reads the field's condition (the words of `experiment::Describe` for the two
simple kinds, "<field> is <word> or ..." and "<field> is given"; any other condition is taken to hold) with the
validator's rule against the form's values; a field that does not apply is not marked (`FieldEditor::setApplies`)
and its row or box is hidden while empty (shown with "Every field").  A table's columns are fitted to its width when it
is shown and when its width changes (`fitColumns`: the widest narrowed to one width, no narrower than 12 characters;
the whole text is in the row's tip; a column the user drags keeps its width until the next reload): natural_neon's data sets no longer scroll sideways at 1280 px.  A number written with more than 12
significant digits is shown with 12 in a table cell ("list 1.5 ... 5.5 MeV lab" for Tumino's grid
`... 5.49999999999997`); the field, the form, the row's tip and the file keep the text as written (the shortest
round-trip form of that double is itself 15 digits, so only a rounding of the display helps).  The Levels tab's
middle column is wider (stretch 4:5:3, then 4:6:2 in the third pass below): the channel table's Value column is 93 px at 1280x720 instead of about 25
("2...").  The kernel preview of a record says "Not drawn: <reason>" only when the reason names the record (13N's
detector showed an engine message about a data set's quadrature field).

**Notes and the Overview.**  A `<levels>` the Levels tab could not read is a warning of the notes bar (first, warning
icon, "do not save edits of the levels before fixing it"), not an ordinary note.  New Project's first step is "No
particle pair yet" (then levels, then a data set or extrapolation), not "calculate or fit"; Calculate and Fit appear
once on the page before a run (in "The last run"), in "What to look at next" once there is one.

**After a run.**  The Plot tab showed empty axes ("calculated column (engine units)") after the first Calculate: no
data set was ticked.  When the list of curves changes (the first run, another project) and nothing was ticked, the
first data set (or extrapolation) is ticked; with nothing ticked the axis says "tick a data set on the left".  The
Overview's run card listed the extra totals of `chiSquared.out` under their file labels, zeros included
("Total-Norm-Chi-Squared 0"): now only non-zero ones, in words ("Norm chi² 3.2"), the labels in the tip.

**Physics.**  The Functions page kept an eight-line scroll area for the function's text after the text was moved to
its tip: a blank band under the title.  The R-matrix page draws a phase shift continuous (`UnwrappedPhaseDegrees`):
the engine gives arg(U_cc)/2 in [0, 180) for identical particles, and Tumino's channel 2 (12C+12C, key 6, l = 4) lies
just below 0 between its narrow levels, so it was drawn as a comb between 0 and 180.  A display wrap, not physics:
the engine's numbers are unchanged; a step of more than 90 degrees between a point near 0 (within 45 degrees) and its
neighbour near 180 is taken as the wrap of [0, 180) and removed.  A jump at +-90 degrees (a resonance through 90 in
the range (-90, 90]) and the first value are drawn as the engine gives them, so gui_physqt's check that the drawn
curve is Block's own values holds unchanged.

**Start page.**  The list comes from `StartPage::findExamples` (the checkout the program was built from,
`AZURE2_SOURCE_DIR`, or `AZURE2_EXAMPLES`): `examples/*/`, `tests/upgrade/T1-T3` and `tests/13N`.  The test suite's
projects are listed in expert view only, marked "[test project]"; an example is listed by its name, its folder when
that differs, and the first heading of its folder's README.md when there is one (natural_neon only today).  No
description is invented.

**Tests.**  gui_casual (f) checks each item above; gui_window's File > Convert now checks that the converter's report
is a note of the bar (the box it replaced was answered without being checked).  No expectation of an existing test
changed in this pass.

**Third pass (the coordinator, on the final screenshots).**  (1) The sweep fields of the Physics pages (E_x from/to
of the R-matrix page, E_c of Channels, the Functions and THM sweeps) are wide enough for a value such as 14.769448
(they showed "769448"); the sweep takes two rows (range and unit; points and log) so that the form column still fits.
(2) `PlotWidget` places its legend in the first corner of the panel (top right, top left, bottom right, bottom left)
that covers no point of a curve or of the data, and below the axes, in as many columns as fit, when every corner
covers some (Tumino's 4+ phases: below); the pole labels are placed in x order in the lowest of four rows where they
overlap no other label, on a translucent background; a label with no room is left out, its dashed line kept (the
energies are in the pole table).  (3) The repair window shows the refused line exactly as in the file (runs of blanks
and tabs, also inside quotes); "Convert again" without an edit writes the copy byte for byte as the old file.
gui_casual (d) read the collapsed text before ("0.005 data/meyer_84.dat"): changed with the dialog, on purpose.
(4) A structured value's alternative doc beside its choice is shown only when there is a choice and the alternative
has a keyword: natural_neon's isotopes no longer repeat "abundance weight of a target nucleus" on every entry, and a
beam's spread no longer shows "a constant Gaussian sigma" twice.  (5) A look at every standard-view screenshot at
1280x720 found, and fixed: the Levels tab's J^pi filter cut ("All Jπ (34"), its search and energy hints cut, θ² and
Value cut again by the wider controls; the hard-sphere box now takes two lines and the columns stretch 4:6:2.  Left as
they are: T2's data-set table (19 columns) still scrolls sideways at 1280 px (its narrowest width is 12 characters per
column; T2 is a test project, listed in expert view only); a function's name and summary in the Physics drop-downs
is elided (the whole text is in its tip); with six long legend entries the legend below the axes takes six rows.

### 19.9 Third round: the PI's look at the screenshots; the examples (2026-11-25)

The PI: "Chi2 small bar overflow in the overview page, the small ones in the column, there are some sparse "<" like
the <thm> and in other places, some small buttons are not aligned. Review again for bugs, whenever possible
approximate to not have 9999999 numbers. Reduce the number of examples, or at least do not replicate the reactions
and structure them nicely renaming them, and only the ones that checks out. Add also other examples ..."

**Display.**  (1) The Overview table's chi²/N bars sit left of their numbers, never under them, and both the column
and the chart use `BarChart::ScaleTop`: the largest value, or ten times the median when one value exceeds ten times
the median (a cut bar is drawn full with a break; the header's and the chart's tips say which).  Names at most 18
characters, elided.  (2) No file tag or grammar in the standard view: tips and notes say "the data sets", "the
parameter settings", "THM options"; a field's placeholder is a plain hint (`PlainHint`: "e.g. 20Ne" for
"<A><Symbol>", one "<word>" as the word, nothing for a grammar with alternatives); a missing required field says
"Required"; the file key and the grammar remain in the expert view's tips and in a field's text mode, and the text
pages keep the section's own name.  The engine's messages (Diagnostics, a refused value) are the engine's and keep
its words.  (3) The forms' text buttons have one size and stand in one column at the right edge (the basic form lost
its extra margin; a repeatable entry's remove button moved to its left); "?" and "Form" have the buttons' height.
(4) Numbers written with more than 12 significant digits are shown with 12 (`RoundedNumbers`, one implementation for
the record tables and the forms); a form's number line keeps the exact text and gives it back while it shows what it
was given, so a field the user did not touch writes the file's text.  gui_casual (g) saves every manifest project on
opening and again after every tab, sub-tab and record form was shown: the two files are identical byte for byte.

**Review.**  Driven in the harness (`AUDIT_SCENARIO=1`, `shots/review3/scenario/`): Calculate, Fit, Stop after 4 s
(Tumino: stopped after 1,411 calls, status "stopped" on the Overview, the step "The fit ended with status stopped"),
the expert switch after the run, Save As and reopening the copy: no dialog, no note, the run's outputs shown.  The
condition parser of 19.8 reads only the two forms `experiment::Describe` writes and takes any other as holding (the
field stays marked); the phase unwrapping touches only steps across 0/180; the first data set is ticked only when
the list of curves changed and nothing was ticked; File > Open and the start page are disabled while a run goes on.

**Examples.**  The start page lists `examples/index.json` (format 1): groups, one entry per reaction (`reaction`,
`source`, `what`, `project`, `variants`), paths relative to the folder holding `examples/`.  `StartPage::readManifest`
reads the first place that has one ($AZURE2_EXAMPLES, a `share/azure2` or checkout above the program, the checkout the
program was built from); without a manifest the projects of `examples/*/` are listed as before.  Installed: the
program (component `gui`), the manifest, `examples/` and the manifest's other folders under `share/azure2`
(component `examples`; tested with `cmake --install . --component examples`: 1.6 MB, every entry present).

Every candidate was checked in this build (`work/gui-casual/examples_check/`: `AZURE2 --validate`, `AZURE2
calculate`, two threads; then the window: gui_casual (a)):

| project | reaction | validate | χ² total (data) / N | time | listed |
|---|---|---|---|---|---|
| examples/c12c12_tumino2018 | 12C+12C → 20Ne+α, 23Na+p | clean | 117.516 / 247 | 1.4 s | entry |
| examples/f19_pag_thm | 19F(p,αγ)16O | clean | 77.635 / 59 | 0.2 s | entry |
| examples/o18_lacognata2010 | 18O(p,α)15N | clean | 330.065 (329.703) / 161 | 3.4 s | entry |
| examples/o18_lacognata2008 | 18O(p,α)15N, THM only | clean | 35.876 / 30 | 0.1 s | variant |
| examples/o17_guardo2017_fit | 17O(n,α)14C | clean | 12.996 / 23 | 0.1 s | entry |
| examples/o17_guardo | 17O(n,α)14C, first input | clean | 67.597 / 23 | 0.1 s | variant |
| examples/n15_lacognata2007 | 15N(p,α0)12C | clean | 224.425 (223.414) / 208 | 0.1 s | entry |
| examples/li7_tumino2006 | 7Li(p,α)4He | clean | 448.620 (439.149) / 294 | 0.3 s | entry |
| examples/li6_pizzone2011 | 6Li(d,α)4He | clean | 158.967 (157.040) / 132 | 0.1 s | entry |
| examples/natural_neon | n + 20,21,22Ne | clean | 36347.4 / 6328 | 5.3 s | entry |
| tests/upgrade/T1, T1_start | p + 12C → 13N (synthetic) | clean | 482.275 / 442; 15387.2 | 2.1 s | entry, variant |
| tests/upgrade/T2, T2_true | p + 15N → 16O (synthetic) | clean | 10910.1 (10905.2) / 330; 330.835 | 0.2 s | entry, variant |
| tests/upgrade/T3, T3_start | 8Be (synthetic) | clean | 518.713 (509.684) / 494; 15550.3 | 0.1 s | entry, variant |
| tests/13N | 12C(p,γ), 12C(p,p) | 50 warnings | 336480 / 593 | 5.7 s | no: a warning note on opening, χ²/N 567 |
| tests/18O_p_a_thm | 18O(p,α)15N | 2 warnings (zero and negative errors) | 2228.79 / 118 | 0.1 s | no: warnings; reaction listed |
| tests/15N_p_a | 15N(p,α)12C | clean | 4601.32 / 157 | 0.1 s | no: reaction listed, χ²/N 29 |
| tests/17O | 17O(n,α)14C | clean | 96.906 / 23 | 0.1 s | no: reaction listed (a regression pin) |
| tests/6Li_d, tests/7Li_p_a | 6Li(d,α), 7Li(p,α) | clean | 682.148 / 62; 2138.46 / 66 | 0.2 s | no: reactions listed; "a regression pin, not a physics benchmark" (README) |
| tests/natural_neon | n + Ne | clean | 3342.70 / 1308 | 0.8 s | no: a reduced copy of the example |
| tests/7Li_p_ay | 7Li(p,p) A_y | clean | 3955.41 / 72 | 0.1 s | no: χ²/N 55 (a code-path test) |
| tests/13N_capture_ay, identical_pp_res, spin_observables_* | code-path tests | clean | finite | 0.1-1.2 s | no: tests of one code path |
| tests/screening_6li (bare, scr, fit) | 6Li(p,α)3He screening | clean | scr 23.707 / 23 (the README's 23.70) | 0.1 s | no: the PI's decision (built on the PI's 7Be evaluation) |

Every regression project of `tests/` reproduces its `expected/` values (`tests/run_tests.sh`, 185 passed).  The
examples' totals differ from the numbers of `docs/source/getting_started/examples.rst` for c12c12_tumino2018 (117.516
against 112.086), f19_pag_thm (77.635 against 79.408), o18_lacognata2010 (330.065 against 330.054) and o17_guardo
(67.597 against 67.594); the per-data-set predictions of `tests/upgrade/predictions.txt` (ctest `upgrade_predictions`)
are reproduced, so the page's numbers predate the format-3 files (to be re-measured; not changed here).

### 19.10 Old projects of real users: the numeric locale, missing data files, unlisted final states (2026-11-25)

The PI: old projects of a colleague (19F + p) and his own 12C + p fit "fail".  On this build the command line converted
376 of 377 projects of that corpus (the one refusal a macOS `._` resource file); the window and the facade refused two
of them with E_NOT_A_NUMBER, E_REACTION_SYNTAX and E_PRIOR_SYNTAX when LC_NUMERIC was a decimal-comma language.

**The numeric locale.**  The engine's readers and writers parse and print numbers with strtod, std::stod,
std::to_string and printf, which follow LC_NUMERIC (about a hundred parses and several hundred printf-style writes
across io/, experiment/, convert/, src/, physics/, stopping/); the command line never sets the locale, a Qt
application sets it from the environment.  258e3760 resets LC_NUMERIC in the window; at the root the facade now takes
`support::ClassicNumericScope` (`support/include/azure2/support/ClassicNumeric.h`) at each of its 62 calls that read,
check, edit, convert, save or run: the calling thread's locale with LC_NUMERIC "C" (POSIX newlocale/uselocale from a
duplicate of the thread's locale; Windows a per-thread locale), nothing else changed, nothing changed in the C locale.
The run's OpenMP threads keep the process's locale (the window sets it to C); pyazr does not set the locale and has
no such scope (a Python program that calls locale.setlocale with a decimal-comma language would see the fault).
Test `api_front_locale`: three projects opened, validated, edited, saved and an old project of each era converted,
and T1 calculated, under C and de_DE.utf8 without a window: byte for byte equal; without the scope the validation and
the conversion differ, and without it in Run the run's files differ.  `convert_cli_locale`: the command line under
de_DE.utf8 gives the C bytes.  `gui_casual` (h): conversion from the window under the comma locale.

**Data files not on this computer.**  58 converted projects of the corpus did not validate only because their data
files are elsewhere (absolute paths of another computer, placeholder names, moved folders); the 2020 engine refused a
run with a missing active data file as well, so the converter keeps its note.  The window now says it in one note,
"N data file(s) not found on this computer" (Details: record and path), with **Locate Data Files...**: a folder,
each file looked for by its name there, the data set pointed to it (relative to the project; the project is modified,
not saved); the Diagnostics dock stays closed when those are the only errors.  `gui_casual` (i).

**Unlisted final states.**  Two projects captured into a photon pair whose final state is no level of <levels>; the
engine ran such projects until 2026-10-26 (35793eb3) with a hidden level and refuses them since.  The converter now
refuses them at conversion with that reason (project_format3.md 8.6) instead of writing a file whose first run fails.

### 19.11 Small buttons sized from the font (2026-11-25)

The PI: "the NDS text is too big to the button box".  The Levels tab's "+", "-" and "NDS" had pixel maxima (28x28,
50x28) and "Fix All Widths", "Fix All Energies", "Export LaTeX" a 28 px maximum height; under a larger application
font (reproduced at 18 pt, `work/gui-casual/shots/nds_before18/`) the label of "NDS" was cut and the row's buttons
were lower than the style asks.  `ButtonSizes.h`: the row's height is the larger of 28 px and the style's height of a
text button at the current font; "+" and "-" are squares of it; a text button is at least as wide as its label plus
one line height; the same for the Pairs tab's "+" and "-", the add bar's "Add" and "Duplicate", "Only included", and
the OK buttons of the two information dialogs (their 80x30 maximum removed).  At the usual font the row looks as
before (shots `nds_after0/`, `nds_after18/`).  Not changed: at 18 pt in a 1280 px window the levels column is narrower
than its add bar wants (the window would grow on a real screen; offscreen it stays 1280 px).  `gui_casual` (j).

### 19.12 The Coulomb table in the window (2026-11-25)

The PI approved: say in the window that the table can be built, and build it without Python.  Before, the window
named the table nowhere in standard view: the Tools menu (hidden in standard view) started `python -m pyazr
coulomb-table build`, and the engine's stderr line pointed to a menu entry "Configure > Build Coulomb Table..." that
this window does not have.  A user without the table runs about 4 times slower with the same results.

- **State** (`front::CoulombTableStatus`, `api/front/src/FrontCoulombTable.cpp`): the path from
  `CoulombTable::DefaultPath` (the engine's rule, not a copy: `$AZURE2_COULOMB_TABLE`, else
  `~/.azure2/coulomb_table.bin`), whether a file is there and whether `CoulombTable::Shared`, the loader the runs
  call, takes it (so a usable table is read once and kept for the runs).  A file the loader refused is loaded once
  more on its own to give the reason; a file that loads now although the loader found none before (put there
  since) is handed back to it with `ForgetMissing`.
- **Build** (`front::BuildCoulombTable`): `CoulombTable::BuildFile`, the routine of `AZURE2 --build-coulomb-table`
  (written as `<path>.new`, renamed when whole; on cancel nothing is left), with the row counter and the cancel flag
  of `BuildSpec`; threads `CoulombTable::DefaultBuildThreads()` (new accessor, the CLI now calls it too: every
  OpenMP thread) capped at 4.  After a success `CoulombTable::ForgetMissing()` (it existed; no new state): a path the
  loader failed on in this process is tried again, so the next run uses the table.
- **Window** (`gui/src/CoulombTableUi.cpp`): `CoulombTableNotice`, one line (`role=hint`, the placeholder colour,
  never red) with `Build...`, on the start page and at the end of the Overview's "What to look at next", hidden once
  the table is usable; `CoulombTableDialog` (not modal: the path and the state, `Build` / `Build Again`, a progress
  bar from the row counter polled every 200 ms, `Cancel Build`), the build in a `QThread` holding a shared job (the
  dialog's destructor cancels and waits); `CoulombTableControl`, owned by the window, keeps the notices in step and
  knows whether a run of the window goes on (`AZURESetup::updateActions`): no build starts during a run; a run started
  during a build calls the loader, finds no file and runs without the table.  Menus: Run > Build the Coulomb
  Table... and Run > Check the Coulomb Table... (standard view); Tools' entry opens the same dialog.
- **Engine text**: the stderr line of a run without the table names Run > Build the Coulomb Table....
- **Test** `gui_coulomb` (37 checks; HOME an empty folder of the build tree and `AZURE2_COULOMB_TABLE` unset, set by
  the test before the engine reads the environment): the line and its button on both pages, the menu entries in
  standard view, a file that is no table named with the loader's reason, no build during a calculation, a 2004-row
  build that advances and is cancelled leaving neither file, a small table (l <= 2, eta 0.1-3, rho 0.1-10, 30 per
  decade) built from the dialog and then used by a calculation of T1 in the same process (the run's "N lookups" line,
  absent before).  Shown to fail without `ForgetMissing` (4 checks).  The other gui tests were run once with an empty
  HOME (as CI) and pass with the line showing.
- **Not done**: `std::rename` over an existing file fails on Windows, so Build Again over a table there would say
  "could not write" (the CLI's routine, unchanged; engine code).  Check shows the loader's facts; it does not compare
  the table with the exact routine (`azure2-coulomb-table validate` does).

## 20. The potential of a pair and the partial waves without a level (U9, agent potential-gui, 2026-11-21)

The PI (2026-11-20): "We can add it to the GUI and also the possibility of switching it on or off and selecting
external only and external + internal mode which shows also which poles are created and a way of tuning it? Also I
would like an utility in the level tab to add these blank levels so casual users will not neglect some missing
waves."  The physics is `potential_background.md` (sections 1-5, the record's fields; section 13, the tuning).  Code:
`gui/src/PotentialPanel.cpp` (the panel), `gui/src/LevelsPartialWaves.cpp` (the Levels tab's check and its dialog),
`api/front/src/FrontPotential.cpp` (the facade), `physics/src/PotentialTuning.cpp` (a and r of a potential, the depth
for a chosen a).

### 20.1 Where: a panel of the Particle Pairs tab

The panel is the first tab under the pairs' table (beside the per-channel radii) and follows the selected pair.  A
potential belongs to a pair (one `potential` record per pair, named by its label), as a channel radius does, and what
the panel shows needs the pair's masses, charges, threshold and radius, which the Pairs tab holds; the Nuclear
Potential tab keeps the record table and form for the fields the panel does not edit (and "Edit record..." opens the
record pop-up of section 16.10 from the panel).

### 20.2 The panel

- **On/off.**  The format has no "active" field for a potential, and a removed record would lose its text.  Off is
  therefore the record kept in the file as comment lines: each of its lines (its comments, header and fields) after
  the mark `#off ` (`front::RecordOffMark()`, `Project::SetRecordOn`, `Project::RecordsOff`).  The engine and every
  reader take them as comments; on again takes the mark away and gives the lines back byte for byte.  A record named
  like an active one is refused on (the engine's rule of one name).
- **The waves.**  One row per `wave` field of the record (in its order, grouped by l) and one row per l without a line
  up to the Levels tab's maximum l.  Mode: *Central* (no line: the central potential acts beyond a_c), *Exterior only*
  (a line without `background`), *Exterior + interior* (`background interior boundary B`), *None* (`only bound_state`:
  point-Coulomb functions in the wave; there is no other way in format 3 to take the potential out of one wave while the
  pair has it -- the whole potential off is the on/off box).  Depth, width, B_bg, `subtract n` and `capture interior`
  are edited in the row; a depth of its own makes a central row a line.  B_bg, subtract and capture are offered only
  with a background (the grammar's structure: they are parts of the background); `B = 0` is put in when a background is
  chosen on a line without one (the record needs a B; 0 is a start to edit).  Every other rule is the engine's: the
  record as edited is set into a copy of the project and validated (`Validate`), and the set-up's checks of the wave
  (`subtract` naming a state the box has not, a background beyond the matching radius: `front::PotentialWaveOf`, the
  words of `CheckPotentialWaves`) are shown under the table.  The wave's text is written by the facade
  (`front::PotentialWaveText`, the record writer's tokens); a row not edited keeps its text, and Apply writes the
  record through `Project::SetRecord` (only the changed lines).
- **In the calculation.**  The last column says, per J^π of the wave, whether the engine will make its group: an
  active level of the J^π with the channel (pair, l), or `includeAllJPi` with l up to `maxOrbitalMomentum`
  (`front::PartialWaveStates`, the rule of `CompoundSystem::Fill` and `AddHardSphereGroups`, on the Levels tab's rows as
  they stand).  A wave line whose J^π is left out is named in red under the table: its potential does nothing (the
  trap met in practice).
- **Poles.**  For the selected wave, the box states of its potential at the channel radius (the pair's, or the
  channel's own from `<channelRadii>`) with a_c u'/u = B_bg (0 without background): nodes, E_c, E_x, γ_p², θ² against
  the engine's Wigner limit, the subtracted one in bold, up to an E_c the user sets.  `front::PotentialWaveOf` calls
  `physics::InteriorBoxStates` with the arguments the session's `potential_box_states` uses (one function,
  `PotentialWaveOf` of `api/include/PotentialWave.h`); api_front (h) checks the two equal bit for bit.  Beside them the
  project's levels of the J^π with a channel of the pair and l (E_x, E_c, the channel's value as written: Γ in eV or the
  ANC in fm^-1/2).  A wave without J of a potential that depends on J is shown for its lowest J (the title says so).
- **Tuning.**  Read out as the wave is edited: the potential's own a and r (Coulomb-modified effective-range
  expansion, l = 0; any l for a neutral pair), with the spread of the extrapolation and the energy window, its bound
  states and the nodes of its zero-energy solution.  *Depth for a*: the depth with that a in the branch of the present
  number of bound states (`physics::DepthForScatteringLength`; the result names the branch and the node count).
  *Depth and range for a, r* (added on the PI's approval of 2026-11-21): the depth and Gaussian width with both on the
  same branch (`physics::DepthWidthForEffectiveRange`, `potential_background.md` 13.4); the achieved a and r are shown
  beside the asked ones, and a branch without such a pair is said so in red with the range of r it reached, nothing to
  use.  The help says that a is the robust input and r the model-dependent one.
  *Depth to bind*: a level of the J^π below threshold; the depth within ±30 % that binds the wave at its E_c
  (`physics::DepthBindingAt`, the depth the set-up's refusal of `capture interior` prints), the eigenvalue, the node
  count, and the potential's own ANC beside the level's as written.  *Use this depth* puts it into the row (not
  applied).
- **Threads.**  Every computation runs in a `PhysicsWorker` (section 15.3) on a copy of the project's text and the
  record as edited; a newer request drops an older one's answer; the window never waits.  Before the engine reads the
  pairs the panel asks the window to write the Pairs and Levels tabs' rows into the project (`AZURESetup::commitLevels`,
  the first half of `commitTabs`), so that a pair added in the tab is the engine's pair.

### 20.3 The Levels tab: partial waves without a level

`Partial waves...` under the channel configuration opens a check: every J^π the particle pairs form up to the tab's
maximum l with no active level (`front::PartialWavesWithoutLevel`, nucleus by nucleus, with the lowest l and a pair
that forms it), what that means in plain words (the engine makes no group: the partial waves are left out, no
hard-sphere or potential scattering, no background, no capture from them, without a message), and two remedies:

- *Switch hard-sphere scattering in every J^π on*: the tab's box, the `<config>` key `includeAllJPi` (read in
  `src/Config.cpp`: `includeAllJPi=1` or `true`; off when absent).  With it the engine adds, for each J^π without a
  group, one with every particle channel up to l = `maxOrbitalMomentum` (absent: the largest l of a particle row of
  `<levels>`) and no level (`CompoundSystem::AddHardSphereGroups`).  So that it reaches every J^π the check lists, the
  window now writes `maxOrbitalMomentum` (the tab's maximum l) when the key is switched on in the window and the file
  names none (`commitLevels`); a file opened and saved without that switch is unchanged.
- *Add blank levels for the ticked*: per J^π a level with every width 0, its energy and its widths fixed, at 10 MeV
  above the highest level and threshold (whole MeV); one undo step.  A level with zero widths adds no resonance; it
  carries the group.

The red text under the box (section 13.3) names the check.

### 20.4 Tests

`tests/gui/gui_potential_test.cpp` (label gui) on `tests/potential_background/models/bound_level_a40.azr`: the panel on
pair 1; Apply and save without an edit byte for byte; off and on byte for byte with a valid project while off; each mode
written as expected (exterior only, exterior + interior with its B kept, capture interior, none refused with the
engine's E_POTENTIAL_WAVE, central removing the line); the p3/2 poles equal to the facade's with node 1 marked; the
3/2- level beside them; the depth binding it (83.589552 MeV, the written 83.589554) with the potential's ANC 4.093160
(scipy 4.0931604450); a0 = 30.953065 fm read out (scipy 30.953078), the depth for 40 fm 65.2851799 MeV (brentq
65.28518406), used and read out again as 40; the depth and width for scipy's (a, r) of (70 MeV, 2.4 fm) found back
to 3e-4 with the asked values beside the achieved, and r = 5 fm reported as out of reach; the 1/2+ level removed: the panel's warning, the check's list, a blank
level that brings it back (width 0, fixed) and the warning gone; includeAllJPi from the check and the save's
`includeAllJPi=1`, `maxOrbitalMomentum=3`.  Screenshots: `AZURE2_QT_SHOTS/u9-potential`.  `api_front` (h): the
facade (section 20.2) against the session and scipy.

### 20.5 Review for a newcomer and for bugs (review/potgui, 2026-11-28)

The PI: "go on the potential GUI review: it must bug free and easy to use, and do not have too much text, just not to
be overwhelming."  A pass with the scratch harness (`work/rev-potgui/harness/potshot`: a project opened, a pair
selected, the panel grabbed, then Add, tuning, the Physics pages; 1280x800 and 1600x1000, standard and expert view,
`QT_FONT_DPI` 96 and 120) on `tests/potential_background/models/bound_level_a40.azr`, `tests/upgrade/T3` and
`examples/li7_tumino2006` (no potential), and probes of absurd values.

**What a user saw, and what changed.**

| Before | Now |
|---|---|
| At 1280x800 the panel's lower half was squeezed: the pole table one clipped row, the tuning rows drawn over each other, the waves table over its buttons | The selected wave's poles and levels and its tuning are two pages (*Poles and levels*, *Tuning*); the panel scrolls rather than squeezing; the Potential panel gets three quarters of the tab's height at first (`RecordExtras`, was 5/7) |
| A paragraph under the title; long notes under the table; the waves' modes "Central (no wave line)", "None (point Coulomb)" | The paragraph is the title's tip; one short line per note; modes *Central*, *Exterior*, *Exterior + interior*, *Point Coulomb*; the engine's code (`E_POTENTIAL_WAVE`) only in expert view |
| The potential's own numbers (form, depth, radius, diffuseness or width, Coulomb radius) only in the record pop-up | A row under the title: form, depth (MeV), radius and diffuseness or width (fm), Coulomb radius (fm); matching radius and step in expert view or when not at 15 fm and 0.0275 fm; "+ spin-orbit" when the record has one (*All fields...* edits it) |
| *Add a potential...* opened the record pop-up with every required field empty ("Required") | *Add potential* writes a record the engine takes at once (`front::NewPotentialRecord`: Woods-Saxon, 50 MeV, R = 1.25 (A1^1/3 + A2^1/3) fm, a = 0.65 fm, R_C = R) and the panel shows it to edit; a pair whose label another pair shares (Tumino's 12C+12C, keys 1 and 6) gets `pair_key`, which the pop-up never set |
| An edit not applied was lost on Save, Calculate, another pair or another project, with no modified mark | Held edits mark the project modified; Save, Validate and a run apply them (`AZURESetup::commitTabs`), selecting another pair applies them (refused: back to that pair, the reason in the panel), opening another project asks to save |
| Apply wrote a record the engine refuses (depth 0, a word); the save then wrote it | Apply refuses it with the engine's words ("potential 'he3he4', field 'wave': the value must be positive, not 0"); so do a save and a run; Revert drops it |
| "70,5", "abc", "1e400", "nan" typed into a depth went into the file as typed | A number is read with ',' or '.' as the decimal sign and an optional unit ("50 keV"; none: the column's unit); anything else is refused at once, naming the wave ("l = 0, J = 1/2, depth: "abc" is not a number."); the same in the tuning fields |
| Two alpha particles: rows l = 1, 3 marked red "left out: 1-" | A wave the pair cannot have (identical bosons, l + s odd) is not listed (`front::PartialWaveStates` follows the engine's identical-particle rule) |
| A wave's own radius, diffuseness and interior charges (`charge_e1`, `charge_e2`) had no column (section 14.8: "no column for them") | Columns *Radius*, *Diffuseness*, *q E1*, *q E2*; a column no row uses is shown in expert view only (B_bg, Subtract and Capture while no wave has a background) |
| *Add wave...* for an l and J that has a line made a second line (refused by the engine) | The existing row is selected |
| *Depth to bind* only for a level of the J^pi below threshold | *Bind at E_x*: a typed excitation energy or a level's from the list; above the threshold it says so in a sentence |
| A tuning answer that arrived after Revert or another pair was offered to *Use this depth* on the row of the new record | Dropped |
| Physics, Channels page, on a pair whose potential has wave lines with their own J: "Not drawn: ERROR (E_SO_NEEDS_J) ..." on first showing | 2J "none" draws the lowest J that l and the spins make, and says "2J = 1 taken: the pair's potential depends on J" |

**Facade.**  `PotentialCentral` with `ParsePotentialCentral` / `PotentialCentralText` (the `central` field split and
written by the record's grammar, as `PotentialWave`), `NewPotentialRecord`, and the identical-particle rule in
`PartialWaveStates`.  Every call of `FrontPotential.cpp` now takes `support::ClassicNumericScope` (section 19.10): under
a decimal-comma LC_NUMERIC, `PotentialOfPair` found no potential at all (the copy of the project did not read); the
window was not hit (it sets LC_NUMERIC to C), another client of the facade was.  `api_front_locale` checks the calls
under C and de_DE.utf8 (seen to fail without the scopes).

**Standard and expert view of the panel.**  Standard: on/off, the potential's form, depth, geometry and Coulomb radius,
the waves' l, J, mode, depth and the geometry the central form uses, whether each wave is in the calculation, the
poles and levels, the tuning.  Expert, or when in use: matching radius and step; a wave's own radius, diffuseness or
width; B_bg, Subtract and Capture; q E1 and q E2 (in expert view only once a wave has Capture); the engine's
diagnostic codes.

**Found and left (not GUI faults; reproducing projects in `work/rev-potgui/repro/`).**  (1) `scatteringLengths.out`
takes the point-Coulomb zero-energy functions at a_c for a pair with a potential (`ScatteringLength::Evaluate`): T3
with the a+4He depth 10 and 30 MeV gives a0 = 224.13 and 224.25 fm, while the potential alone changes from a = 105 fm
to a different branch; only a wave with an interior background is refused.  A computed number: not changed here.
(2) A level on a state of the background potential without `subtract`: the engine warns at the set-up of a run
(`WarnLevelDoublesPotential`, section 14.5), not in `--validate`, so neither the panel nor Validate shows it before a
run.  (3) `depth 0 MeV` is refused by the format (`PositiveWithUnit`): the panel shows the engine's words; a wave
without the nuclear potential is the mode *Point Coulomb* (bound-state shape only) or a small depth.  (4) Removing a
pair leaves its potential record, as it leaves its data sets: Validate names each (`E_UNKNOWN_PAIR`).  (5) The record
edits of the window have no undo (the Levels tab has); the panel's Revert drops what is not applied.  (6) No
wave-function plot exists in the window or in `physics/` as an array function (the radial solution is computed inside
`IntegrateOutward` only); it would need a physics function first.  (7) Tuning a depth for an ANC at a given binding
energy needs the geometry varied as well (physics, not a facade call); the panel shows the potential's ANC at the
depth that binds.

**Tests.**  `gui_potential` (g)-(o) (section 20.4 lists (a)-(f)): the modified mark and a save that writes a held edit;
values that are not numbers; the engine's refusal of depth 0 in the panel, Apply and a save; the potential's own row
(Gaussian to Woods-Saxon, R_C "3,2", the matching radius in expert view and shown in standard view once set); the
columns; Add wave for an existing line; Bind at a typed E_x and above the threshold; a stale solve dropped; T3's waves
0, 2, 4; leaving a pair applies its edit; Add potential valid at once without a dialog; Tumino's key 6 with `pair_key`;
the Channels page's J.  Each was seen to fail with its fix taken out (the commit messages list them); (b) and (c) read
the shortened texts and the expert-only code, on purpose.

### 20.6 The PI's answers to 20.5's open questions (2026-11-28)

The PI: "Yes to all".  (1) The default of *Add potential* stays.  (2) `scatteringLengths.out` refusing a pair with a
potential: **not done**; it would change a pinned reference: `tests/upgrade/golden/T3/calc/scatteringLengths.out`
(line 4, pair 1, ⁴He+⁴He, a0 = 224.133 fm, T3's a+⁴He pair has a potential; `golden.py T3` fails with the refusal in
place, "1 differences, e.g. line 4").  Left for the PI (a re-baseline of that golden file).  (3) The double-counting
check runs in `--validate` and so in the panel (`potential_background.md` 14.5): W_LEVEL_DOUBLES_POTENTIAL on the
potential's wave field, from the set-up's own state finder and rule.  (4) A third page *Wave function* under the waves:
u(r) of the selected pole's box state and of the potential's bound state with its node count, the channel radius
marked, axis titles with units, one tool tip (`potential_background.md` 13.5; physics `PotentialWaveFunction.h`, pyazr
`Session.potential_wave_function`).  The waves' table gets about five rows at 1280x800: the splitter favours it (3:2),
its minimum is five rows, and the wave's title and the poles' limit moved into the pages' tab bar (no row of their
own).  Tests: `gui_potential` (p), (q); `physics_potential_wave_function`; `pyazr_potential_api` (h);
`pyazr_session_functions` (twelve rows); `potential_background/check.sh` 7; `experiment_diagnostics`.

## 21. Parity and a newcomer's walk-through (agent rev-parity, 2026-11-28)

The PI: "first we need to be sure that we have all functionalities in the GUI and that the GUI is newbie friendly and
that the code is bug free ... do not have too much text".  The inventory of what the program can do against what the
window offers is `qt_parity.md` section 16.  The walk-through was driven in a scripted copy of the screenshot harness
(scratch `work/rev-parity/drive/`: clicks, typing, menus, file dialogs, runs; every screenshot looked at), as a
physicist new to AZURE2: open a tutorial, Calculate, read chi2, plot, edit a level and refit, fix a parameter, build a
project from nothing, extrapolate, a rate, a band, close and reopen, an old project, missing data files, the docs.

**What stopped a newcomer, and what changed.**

| Found | Now |
|---|---|
| A new project's first Save As put its data files' relative paths in the wrong folder: the first run failed with E_DATA_FILE (a new project lived in the process's working directory, its paths relative to it) | `front::RebasePaths` on every Save As into another folder (record fields of type path, paths inside structured values and grids, `priorCovariance`, THM `table:`), a note listing them; a new project lives in the documents (or home) folder; an untouched new project closes without a question |
| A level added to a pair without a channel radius ended the window (Coulomb functions at rho = 0, an uncaught exception in `ChannelAtLevel`) | the facade says "the pair has no channel radius" and catches any exception of the channel functions; the pair dialog refuses a particle pair without radius and a decimal comma ("1,25" was read as 0) in a line under its fields |
| After a fit the Levels tab keeps the start values; the fitted values were behind "Read Parameters" (an empty table) and "Show Fitted Values" (a cut column, a step shown as the error of a fixed parameter) | the Fitting tab fills itself when shown, names each level parameter (J^pi, energy, pair, l), shows a fit's values at once, MINOS's intervals (`param.errors`) in a column, its two buttons disabled until `param.sav` exists; the Overview says where the fitted values are |
| A rate run showed "The run wrote no chi-squared." and nothing else | the Plot tab's Reaction Rate list (`front::ReadReactionRates`), drawn alone, ticked after the run |
| Documentation > Show Documentation For Current Tab: the old program's long texts (Pairs, Levels: "the code will crash") or a box naming no page | the tab's page of the user guide in the browser (a local copy when found, else the published pages) |
| The Pairs tab gave 5/7 of its height to the Potential panel (box states, depth tuning) in every new project | an expert option while the project has no potential record (rule of section 19.4) |
| The old-project question: 16 lines of paths and two commands | one sentence; the engine's message under Show Details |
| A failed run: the reason off screen in an unwrapped log | its first error in the status bar and the Calculate tab's line; the log wrapped |
| The status bar said "fit: evaluation 0, chi-squared ..." for a calculation and a chi-squared for an extrapolation | the facade names the stage by its command; extrapolate and rate show none |
| A band through zero on a log axis drawn as wedges across the panel; the y title of mixed S factors and phases "phase shift" | `PlotWidget::BandRuns`: one polygon per drawable run; a mixed title |
| Smaller: the channels column "Is"; "(section 3.4)" in the forms; four "required" on the rate's temperatures; a recent file clicked during a run did nothing; a read-only folder's "cannot write ....saving"; the Levels tab's last edit line kept for the next project | "Meaning" and header tips; `PlainDoc`; "required, or a file" / "or min, max, step"; a status line each; cleared |

Added from the facade's calls: File > Convert an Old Parameter File... (`front::ConvertParameterFile`, as
`AZURE2 --convert-params`).  Tests: `api_front_parity` (facade), `gui_parity` (window); `gui_polish`'s first pair
dialog now types a radius (no expectation changed).

**Left as they are (decisions or engine work):** the window cannot write a fit's values into the project
(`pyazr` `Session.save_fit`; its logic is Python only: a C++ call shared by pyazr and the facade is the way);
uncertainty bands other than `--covariance-band` (pyazr's `uncertainty_bands`, priors and covariance builders, model
averaging, the samplers) are in Python and the web page; the window's minimum width is 1000 px (an 800x600 screen
crops it); the engine's options `--coulomb-table=FILE`, `--srim-data-dir`, `--refine-quadrature`,
`--fold-depth-steps`, `--ec-table-nodes` have no control.

**Follow-up (the PI's "Yes to all", 2026-11-28).**  (1) A fit's values into the project: `PlaceLevelValues` and
`PlaceFitValues` (`api/include/SaveFit.h`, `api/src/AZUREAPISaveFit.cpp`) hold save_fit's rule (the level values into
their rows, a fixed width stated 0 kept, any other unplaced value refused; the nuisances into their record fields);
pyazr's `snapshot.place_level_values` calls `_azure2.place_level_values`, the window's "Take the Fitted Values as the New
Start" calls `front::WriteFittedValues` (project saved first, then edited section by section, modified); the copy of
param.sav as the next start stays in expert view as "Start the Next Run from param.sav".  pyazr still writes THM
coherent backgrounds and verifies a snapshot in Python (the window refuses free cbkg and its round trip is the test).
The paths of a moved project: `experiment::RebaseFieldValue` (`ProjectPathEdits.h`), used by `front::RebasePaths` and
by pyazr's `rebase_paths`, which before missed the paths inside grids and structured values (test
`pyazr_save_fit_paths`).  (2) Runtime Options in expert view: the six run options of `support::SwitchTable` without a
control (`front::RunSwitches`), for this window's runs, not project keys.  (3) The window's width: unchanged.  (4) The
examples' manifest lists the tutorials first.  (5) Bands, priors, model averaging: in Python and the web page.  The
Potential panel: "Add Potential..." beside Duplicate shows it in standard view (gui_parity (f)).

