# AZURE2

AZURE2 is a software package for performing multi-channel, multi-level
[R-matrix](https://en.wikipedia.org/wiki/R-matrix) analyses of low-energy
nuclear reaction and scattering data. It provides a fast C++ calculation engine
run from the command line, parameter fitting via Minuit2, optional Bayesian
(MCMC) sampling, and an in-process Python interface (`pyazr`, built on pybind11)
for scripting and external samplers. The `thm` branch adds the Trojan Horse
Method (see [Trojan Horse Method](#trojan-horse-method-thm) below).

> **Two graphical interfaces.** A browser interface served by `pyazr`
> (`pyazr ui project.azr`; user guide, "web interface"), and the Qt setup
> program AZURESetup (`gui/`, Qt 6 Widgets, built with `-DBUILD_GUI=ON`; user
> guide, "graphical interface"). Neither needs Qwt. The Qt 5 program of the
> earlier releases (branches `main`, `qt5`) is not part of this branch.

**Documentation:** <https://azure2dev.github.io/AZURE2/> — user guide, the
physics and conventions, and the C++ API reference at
[`/api/`](https://azure2dev.github.io/AZURE2/api/).

Upstream project: <https://azure.nd.edu/> · Source:
<https://github.com/AZURE2DEV/AZURE2>

---

## What's in this repository

| Path           | Description |
|----------------|-------------|
| `src/`         | Core C++ R-matrix engine (`CNuc`, `EData`, cross-section/χ² calculation, output). |
| `include/`     | Public headers for the core engine. |
| `api/`         | Python bindings: `AZUREAPI` C++ API + the pybind11 `_azure2` module. |
| `gui/`         | The Qt 6 setup program AZURESetup (optional, `BUILD_GUI`). |
| `numcmc/`      | Affine-invariant ensemble MCMC sampler (`USE_MCMC`). |
| `pyazr/`       | Python package that drives AZURE2 in-process via the `_azure2` module. |
| `external/`    | Vendored third-party code, built in-tree: `minuit2/` (ROOT Minuit2). The Coulomb wave functions are in `physics/coulomb/` (from pycoulomb), the stopping powers (SRIM-2013 through LunaSRIM) in `stopping/`. |
| `tests/`       | Physics regression suite — reference evaluations and the runner. |
| `cmake/`       | Custom CMake find-modules (GSL, Minuit2). |
| `packaging/`   | Distribution: `docker/` images and `icons/`; the AppImage, Windows and macOS packaging live in the CI workflow. |
| `scripts/`     | Convenience build scripts (Linux, Windows, Docker, the CRC cluster). |
| `examples/`    | Example THM evaluations (`<name>.azr`, `data/`), and a Docker run script for MCMC. |
| `docs/`        | Documentation sources: Sphinx under `source/`, Doxygen via `Doxyfile`. |
| `.github/`     | Continuous integration. |
| `.claude/`     | [Claude Code](https://claude.com/claude-code) project skills (see below). |

> **Note:** Minuit2 is vendored under `external/` and compiled as part of the
> build (one local change, listed in `docs/source/developer/architecture.rst`); the Coulomb functions (`physics/coulomb/`), the SRIM stopping
> (`stopping/`) and the MCMC sampler (`numcmc/`) are part of the source tree. None of these need to be
> downloaded or installed separately, unlike in older versions of AZURE2.
> The web interface's page ships one third-party file, plotly.js 4.1.2 (the
> cartesian bundle, MIT licence), at `pyazr/ui/static/vendor/` with its licence
> beside it (`plotly-LICENSE.txt`); the page loads nothing from the network.

---

## Ready-built downloads

If you only want to *run* AZURE2, take one of these instead of building it.
They are builds of `dev`: the command-line program, without a graphical setup
utility (see the note at the top). The Windows and Linux downloads are
self-contained; the macOS one loads GSL and the OpenMP runtime from Homebrew.

| Platform | Download | How to run it |
|---|---|---|
| **Windows** (x86_64) | [`AZURE2-windows-x86_64.zip`](https://github.com/AZURE2DEV/AZURE2/releases/download/continuous-windows/AZURE2-windows-x86_64.zip) | Unzip anywhere, run `AZURE2.exe`. |
| **macOS** (Apple silicon) | [`AZURE2-macos-arm64.tar.gz`](https://github.com/AZURE2DEV/AZURE2/releases/download/continuous-windows/AZURE2-macos-arm64.tar.gz) | `brew install gsl libomp`, unpack, run `./AZURE2` in a terminal. On an Intel Mac, build from source. |
| **Linux** (x86_64) | [`AZURE2-x86_64.AppImage`](https://github.com/AZURE2DEV/AZURE2/releases/download/continuous-windows/AZURE2-x86_64.AppImage) | `chmod +x AZURE2-x86_64.AppImage` and run it. |

These are rolling builds of the latest `dev` commit, replaced on every push, so
they are for using the code rather than citing it — for a citable version use a
tagged release.

The Linux AppImage is built against glibc 2.35 (Ubuntu 22.04), so it also runs
on Debian 12, RHEL/Alma/Rocky 9 and anything newer. A `GLIBC_2.xx not found`
error means the system is older than that and AZURE2 has to be built from
source there. On a system without FUSE 2 the AppImage cannot mount itself; run
it as `./AZURE2-x86_64.AppImage --appimage-extract-and-run` instead, which
unpacks to a temporary directory and needs no kernel support.

Every push, on any branch, also attaches the Linux, macOS and Windows builds to
its run under **Actions → build → Artifacts** (for signed-in GitHub users, kept
7 days), and tagging a commit `v*` collects them into a draft GitHub release.

We deliberately do not ship a snap or a Flatpak. Both sandbox the application,
and AZURE2 reads `.azr` projects and data from wherever you point it -- an
external disk, a network share, cluster scratch -- while writing `output/` and
`checks/` beside the project. Under strict confinement those paths are denied,
and the failures look like AZURE2 bugs rather than permission errors. `snapd`
is also absent by default outside Ubuntu, so a snap would reach fewer machines
than the AppImage does.

The macOS build is not notarized with an Apple Developer ID. If the first run
is refused ("the developer cannot be verified"), clear the download mark with
`xattr -d com.apple.quarantine AZURE2 azure2-coulomb-table`. It is compiled for
Intel and loads Homebrew's Intel libraries (under `/usr/local`); the disk image
with the Qt application of the earlier code is no longer built.

---

## Dependencies

These are the only components you need to install yourself; everything else is
bundled in-tree.

**Build tools**
- A C++ compiler with OpenMP support (GCC or Clang)
- [CMake](https://cmake.org/) ≥ 3.16
- `pkg-config` — CMake locates GSL through it, so configuring fails without it
  even when the library is installed

**Libraries**
- [GSL](https://www.gnu.org/software/gsl/) — GNU Scientific Library (math routines)

**For the Python client (`pyazr`)**
- Python 3.10+ with [NumPy](https://numpy.org/) 1.24+ ([SciPy](https://scipy.org/) with the extras `web` and
  `examples`); `pip install .` from the repository's root builds the engine with
  scikit-build-core and installs pyazr, the commands `pyazr` and `AZURE2`, and these dependencies
- [pybind11](https://pybind11.readthedocs.io/) ≥ 2.6 (to build the `_azure2`
  module; without it CMake warns and builds no module)

### Installing dependencies

**Ubuntu / Debian**
```bash
sudo apt-get update
sudo apt-get install build-essential cmake pkg-config libgsl-dev \
    python3 python3-numpy
```

**macOS (Homebrew)**
```bash
brew install cmake pkg-config gsl libomp
```

A Homebrew-specific note, which does not apply to a conda/miniforge toolchain
(which ships its own compiler and OpenMP in a single prefix):

- **`libomp` is required.** Apple's clang understands no `-fopenmp` and ships
  no OpenMP runtime, so without it CMake stops at `find_package(OpenMP)`.
  CMake asks `brew` for its location automatically, so a plain
  `cmake -S . -B build` works.

---

## Building from source

```bash
git clone https://github.com/rdeboer1/AZURE2.git
cd AZURE2
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

The resulting executable is `build/src/AZURE2`, and the `_azure2` module for `pyazr` lands in `pyazr/`. The
two are separate targets: `cmake --build build --target AZURE2` does not
rebuild `_azure2`, so build both after an engine change. `CMAKE_BUILD_TYPE`
defaults to `Release`; set it to `Debug` explicitly if you want an unoptimized
build with symbols.

### The Coulomb-function table

AZURE2 takes the Coulomb functions of charged-particle channels from a table
when it finds one: the results are the same and a calculation is several times
faster (about four times for the natural-neon example). The table is not
distributed; build it once from the command line, with a ready-built AZURE2 or
your own:

```bash
./build/src/AZURE2 --build-coulomb-table
```

This takes about 5 minutes on four threads and writes 88 MB to
`~/.azure2/coulomb_table.bin` (or to the file named by `$AZURE2_COULOMB_TABLE`).
Without it AZURE2 says so once per run and computes the functions directly.

### Convenience scripts

Platform build scripts that set sensible options live in `scripts/`:

```bash
source scripts/build_linux.sh     # Linux       -> build-linux/
source scripts/build_windows.sh   # Windows cross-compile (MinGW)
source scripts/build_docker.sh    # Docker image
```

### Build options

Pass options to CMake with `-D<OPTION>=ON|OFF` (or edit them interactively with
`ccmake ..`).

| Option                  | Default | Description |
|-------------------------|:-------:|-------------|
| `USE_API`               | ON      | Build the `AZUREAPI` library and the pybind11 `_azure2` module (required for `pyazr`). |
| `USE_MCMC`              | ON      | Enable MCMC Bayesian sampling via the bundled `numcmc`. |
| `USE_STAT`              | ON      | Use `stat()` for directory checks (turn OFF on Windows). |
| `USE_NLOPT`             | OFF     | Use NLopt as an alternative minimizer (expects an `nlopt/` tree). |
| `BUILD_LIBRARY`         | OFF     | Build AZURE2 as a library. |
| `BUILD_GUI`             | OFF     | Build the Qt setup program AZURESetup (needs Qt 6.4 or newer and `USE_API=ON`). |
| `CROSS_COMPILE_WINDOWS` | OFF     | Cross-compile a Windows binary with MinGW. |

If GSL is installed in a non-standard location, point CMake at it with
`-DCMAKE_PREFIX_PATH=/path/to/prefix`.

---

## Running AZURE2

AZURE2 reads a `.azr` configuration file describing the compound nucleus,
channels, levels, and data segments.

```bash
./build/src/AZURE2 calculate path/to/config.azr
./build/src/AZURE2 fit --parameter-file=param.sav path/to/config.azr
./build/src/AZURE2 rate --rate-entrance=1 --rate-exit=2 --temperature-file=temps.dat path/to/config.azr
```

A command (`calculate`, `fit`, `extrapolate`, `minos`, `rate`, `mcmc`) runs one
calculation with the answers its options give and reads nothing from standard
input; a missing or wrong option is refused with exit status 2 and the fix, and
so is a run without a command. `AZURE2 --help` lists the commands and their
options; `pyazr` runs the same engine from Python. A script written for the old
text menu (`printf '1\n\n\n7\n' | AZURE2 ...`): `python3 tools/menu_to_command.py
'<its answers>'` prints the command that replaces the pipe
(`docs/source/reference/command_line.rst`, "Scripts written for the menu").

Useful flags (`AZURE2 --help` for the full list):

| Flag                  | Effect |
|-----------------------|--------|
| `--no-gui`            | Accepted and ignored, so that older scripts keep working. |
| `--use-brune`         | Use the alternative level matrix of C. R. Brune (the default). |
| `--no-brune`          | Use the standard Lane–Thomas parametrization instead. |
| `--use-park`          | Fit Park's amplitudes (the observed widths); same cross sections as Brune's. |
| `--use-lm`            | Levenberg–Marquardt on the analytic Jacobian (falls back to MIGRAD). |
| `--no-coulomb-table`  | Compute every Coulomb function directly instead of taking charged channels from the table. |
| `--build-coulomb-table[=FILE]` | Build the Coulomb table (about 5 min, 88 MB) and exit. |
| `--no-grid-replacement` | Keep the experimental-effect sub-point grids where the file's levels put them, instead of laying them out again at every evaluation. |
| `--use-rmc`           | Reich–Moore approximation for capture (neutron capture). |
| `--ignore-externals`  | Ignore external resonant capture when the internal width is zero. |
| `--no-transform`      | Skip the initial parameter transformations. |

A run that fails exits non-zero; a refused command line exits with 2.

---

## Trojan Horse Method (THM)

The `thm` branch fits Trojan Horse (half-off-energy-shell) data with the
modified R-matrix, together with direct data: THM segments, experiments with a
shared profiled normalization and background, the vertex and kinematic-factor
conventions of the data reduction, the spectator-momentum window and angular
acceptance, the distortion factor R(E), a distorted-wave entrance vertex with
global optical potentials, the Coulomb line shape, a coherent background, a
fixed-angle observable, Brune's and Park's parametrizations, and model
averaging over refitted variants (`scripts/thm_model_average.py`). THM is
opt-in: a project without THM content is unaffected; a segment with observable
code 10 or more is a THM segment, and the `<thm>` block is optional.

- Theory and every option: `docs/source/theory/thm_implementation.rst`
- Worked projects with their file-alone chi-squared:
  `docs/source/getting_started/examples.rst` and `examples/`
- What the branch changes, also for classic projects:
  `docs/source/getting_started/whats_new.rst` and `MERGE_NOTES.md`

The published site follows the default branch; build these pages locally with
`make -C docs html` (see [Documentation](#documentation)).

---

## Python interface (`pyazr`)

`pyazr` embeds the AZURE2 engine in-process: the R-matrix code is compiled into
a pybind11 extension module (`_azure2`), and a `Session` object is a real
`AZUREAPI` session living in the interpreter. No subprocesses, no sockets, no
port bookkeeping — which also makes it easy to plug AZURE2 into external
samplers such as [`emcee`](https://emcee.readthedocs.io/)
or [`brick`](https://github.com/odell/brick).

```python
from pyazr import Session

# Build the in-process engine bound to a configuration file.
azr = Session("config.azr")

# Experimental data, grouped by segment.
energies = azr.energies
cross    = azr.cross

# Evaluate the model at the free vector (the fit vector): every number from one evaluation.
ev = azr.evaluate(azr.parameters.x0)
fit = [d.model for d in ev.data]       # the model of each data set
print(ev.chi2, ev.terms)               # the data chi-squared and each term of the objective
f = azr.objective()                    # the objective for a minimiser: f(x), f.value_and_grad(x), f.residuals(x)

# Inspect the fit parameters with full physics metadata.
print(azr.parameters.table())          # readable overview
for w in azr.parameters.of_kind("width").free:   # free reduced-width amplitudes
    print(w.name, "J^pi", w.jpi, "L", w.L, "S", w.S)

azr.close()
```

The `parameters` view returns a `Parameters` table of `Parameter` objects, each
carrying what the parameter *is* — for R-matrix parameters the level it belongs
to (`J`, `parity`, `level_energy`) and for widths the channel (`L`, `S`, `pair`,
`radiation_type`) — plus filtered views (`.free`, `.energies`, `.widths`,
`.norms`, `.shifts`) and lookups (`.by_level(...)`, `.by_name(...)`).

`pip install .` builds the `_azure2` module and installs it with the package
(`docs/source/getting_started/installation.rst`; the Coulomb table built once with
`pyazr coulomb-table build`, about 5 minutes: it is not published). For development, the CMake build
(`USE_API=ON`, the default) writes it into `pyazr/`, so `import pyazr` picks it
up from the repository root.

### Fetching experimental data (`pyazr.sources.nds`)

`pyazr.sources.nds` is the package's client for the IAEA data services: **EXFOR** for
measured cross sections, differential cross sections, analyzing powers and
yields, and **LiveChart/ENSDF** for evaluated level schemes and gamma
transitions. It converts what it fetches into AZURE2's own conventions — lab
energies, barns or barns/sr — so a published dataset becomes a data segment
without hand editing:

```python
import os
from pyazr import Project
from pyazr.sources import nds

hits = nds.search_exfor(target="C-13", reaction="p,g", quantity="SIG")
data = nds.fetch_exfor("O2599004")                # S-factor, reported in b·keV
print(data.to_sfactor_dataset("run/data", "S_luna",   # writes run/data/..., returns the text of a format-3
                              norm="1 fit prior 1 5%"))  # `dataset` record (quantity sfactor) for <data>
xs = nds.fetch_exfor(entry_id)                    # a cross section in B, MB, ...: a data file, then a record
kw = xs.to_azr("run/data", entrance=1, exit=2)    # -> barns, lab energies
p = Project.open("run/13N.azr")
p.add_dataset("xs", reaction=p.reaction(1, -1), quantity="sigma", unit="b", norm="1 fixed",
              file="data/" + os.path.basename(kw["data_file"]), columns="E_lab[MeV] _ value error")
p.save()

nds.fetch_levels("14n")                           # ENSDF level scheme
nds.resolve_doi(nds.reference("O2599004"))        # the paper behind the data
```

Units and frames are handled from the column headers (`EN-CM` → lab, `B*KEV`
S-factors → barns, `NB/SR` → b/sr, ratio-to-Rutherford → b/sr). It needs only
the standard library beyond NumPy, and works from the shell too:

```bash
python -m pyazr.sources.nds search --target C-13 --reaction p,g --quantity SIG
python -m pyazr.sources.nds download O2599004 -o data/skowronski.dat
```

See `pyazr/examples/exfor_fetch.py`.

---

## Containers

**Docker** — a self-contained image (Ubuntu 22.04 + ROOT + Python tooling) is
defined in `packaging/docker/Dockerfile.azure2`:
```bash
source scripts/build_docker.sh
source examples/run_mcmc.sh     # run an MCMC script in the container
```

**Singularity / Apptainer** — for HPC environments, convert the Docker image:
```bash
sudo apptainer build AZURE2.sif docker-daemon://azure2:latest
```
Copy the resulting `AZURE2.sif` to your HPC resource.

---

## Tests

Four kinds of test, all run by CI on Linux, macOS and Windows:

```bash
ctest --test-dir build -LE slow --output-on-failure   # unit, reference, pyazr, consistency
ctest --test-dir build -L slow                         # the long pyazr tests (5-40 min each)
./tests/run_tests.sh                                   # physics regression, newest build*/src/AZURE2
./tests/run_tests.sh path/to/AZURE2                    # ... or an explicit binary
TOL=1e-4 ./tests/run_tests.sh                          # tighter tolerance
```

- **Physics regression** (`tests/<name>/`). Each evaluation is run through
  AZURE2 and its χ² compared against a recorded result, which catches a change
  that still compiles and still runs but moves the physics. AZURE2 agrees to
  about 1×10⁻⁵ across GCC, Clang and MinGW, so the default relative tolerance
  is 1×10⁻³ — loose enough for that spread, far tighter than any real
  regression. A `tests/<name>/check.sh` covers what one χ² cannot (a sequence
  of runs, a cache, an error message).
- **Reference** (`tests/reference/`). Quantities computed a second way — from
  a closed form or an independent implementation — rather than against an
  earlier run of this code. See `tests/reference/README.md`.
- **pyazr** (`tests/pyazr/`). Round trips of the `.azr` file through pyazr, and
  pyazr against the engine.
- **Consistency** (`tests/consistency/`). Command-line flags against `--help`
  and the documentation, every test registered, every `check.sh` executable.

**Adding an evaluation.** Create `tests/<name>/` containing `<name>.azr`, its
`data/`, and `expected/chiSquared.out` taken from a run you trust. Cases are
discovered automatically; nothing in the runner needs editing. The comparison
covers the total χ², each segment's χ², and each segment's point count (that
one exactly — a change there means data was dropped or misread).

The runner also runs every executable `tests/*/check.sh`, and `ctest
--test-dir build` runs the reference and `pyazr` tests. The conventions
(time guard, shared check helpers, exit status 77 for a skipped test, what CI
requires) are in `docs/source/developer/contributing.rst`.

---

## Documentation

The site at <https://azure2dev.github.io/AZURE2/> is published by CI from
`dev`; pushes to other branches and pull requests build the documentation (with
warnings as errors) to catch breakage but do not publish. Sources live in `docs/`; the generated output is not tracked.
To build it locally:

```bash
pip install -r docs/requirements.txt
make -C docs html     # user guide  -> docs/_build/html/index.html
make -C docs api      # C++ internals via Doxygen -> docs/api/html/index.html
```

---

## Working on AZURE2 with Claude Code

Much of AZURE2's development is done with [Claude Code](https://claude.com/claude-code).
Two kinds of file in the repository steer it, and are read automatically when
it runs here:

- **`CLAUDE.md`** (with shorter ones in `tests/` and `pyazr/`) — how to
  *develop* the code: build and test commands, what "done" means for a change,
  the places a new `.azr` keyword has to reach, and the rules that keep the test
  references trustworthy. The human-readable version is the
  [contributing guide](https://azure2dev.github.io/AZURE2/developer/contributing.html).
- **`.claude/skills/`** — how to *use* the code: one owner skill per task
  (below). Skills link to this documentation for how the code behaves;
  `tools/check_skills.py` checks their rules (`docs/upgrade/RULES.md` §3).

Editing these files is the way to teach Claude something new about the
project. Personal notes go in `CLAUDE.local.md`, which is not committed.

The skills:

| Skill | Covers |
|---|---|
| `azure2-setup` | A new project: particle pairs and masses, levels and channels, segments, ENSDF levels and EXFOR data, conventions, first checks. |
| `azure2-calculate` | Observables at any energy and angle, extrapolation, S(0), reaction rates, decomposition; the CLI commands and pyazr sessions. |
| `azure2-fit` | Free and fixed parameters, staged fits, nuisances and priors, convergence, editing levels and background poles, parameter files, dropping data sets. |
| `azure2-check` | Whether a result can be trusted: pulls, residual structure, limits, radius and background-pole sensitivity, frames and units. |
| `azure2-uncertainty` | Data covariance, parameter covariance, profile likelihood, sampling, bands, systematic axes. |
| `azure2-plot` | Publication figures and showing a result to a person. |
| `azure2-targets` | Targets, stopping and straggling, resolution, Doppler, transmission and self-shielding. |
| `azure2-thm` | A complete THM evaluation, from vetting published THM data to model-averaged results. |
| `azure2-resonance-search` | Gated search for missing or misassigned levels. |
| `azure2-exchange` | Conventions and bases, GNDS/ENDF translation, comparison with evaluations. |
| `rmfit-campaign` | Global R-matrix fitting campaigns with rmfit (lives with rmfit: `rmfit/.claude/skills/rmfit-campaign/`). |

---

## License

AZURE2 is distributed under the terms of the GNU General Public License v3.
See the upstream project at <https://azure.nd.edu/> for details and citation
information.
