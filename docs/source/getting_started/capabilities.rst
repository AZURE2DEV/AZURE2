What AZURE2 Can Do
==================

A map of the whole package, with pointers to the chapter covering each part.
If you are looking for "can AZURE2 do X", start here.

The model
---------

AZURE2 implements **multi-channel, multi-level R-matrix theory** in the
formulation of Lane and Thomas. You describe a compound nucleus in terms of:

- **Particle pairs** — the reaction participants, with masses, charges, spins,
  separation and excitation energies, and a channel radius
  (:doc:`../user_guide/particle_pairs`).
- **Levels and channels** — resonances of the compound nucleus, each decaying
  through channels labelled by orbital angular momentum :math:`L`, channel
  spin :math:`S` and particle pair. Allowed channels are generated
  automatically from the pairs (:doc:`../user_guide/levels_channels`).
- **Segments** — what to compare against or compute: experimental datasets, or
  grids of energies and angles for prediction
  (:doc:`../user_guide/segments`).

The **alternative level matrix of C. R. Brune** (the default), the standard
Lane-Thomas parametrisation (``--no-brune``) and **Park's parametrization**
(``--use-park``, the observed widths as fit parameters; the same cross
sections as Brune's) are supported (:doc:`../reference/command_line`).
Capture may use the **Reich–Moore approximation** (``--use-rmc --no-brune``),
and external (direct) capture is included.

Observables
-----------

- Angle-integrated and **differential cross sections**, in the lab or
  centre-of-mass frame
- **S-factors**
- **Angular distributions** (Legendre coefficients)
- **Phase shifts**
- **Total capture**, summed over final states
- **Reaction rates** as a function of temperature
- **Analyzing powers** :math:`A_y` (:doc:`../theory/polarization_theory`)
- **Spin observables** of reactions between particle pairs: tensor analysing
  powers, spin correlations, outgoing polarizations and polarization transfers;
  and the vector and tensor analysing powers of the beam in radiative capture
  (:doc:`../theory/polarization_implementation`)
- **Trojan Horse (THM) half-off-energy-shell excitation functions**, fitted
  together with direct data (below)

All output is centre-of-mass, regardless of the frame the input used
(:doc:`../reference/output_files`).

Experimental effects
--------------------

Calculations can be corrected for the things that separate a measurement from
a point cross section (:doc:`../user_guide/experimental_effects`):

- **Target integration** — finite target thickness, with SRIM stopping powers
- **Beam energy convolution** — finite beam resolution and straggling
- **Detector geometry** — angular acceptance via Q-coefficients
- **Per-segment normalizations** and **energy shifts** (a constant shift
  and, optionally, a term in :math:`\sqrt{E}`), either fixed or treated as
  free parameters constrained by their quoted experimental uncertainties,
  with prior centres that can be held apart from the start values
  (:ref:`nominal-norm`)

Trojan Horse Method
-------------------

THM segments (observable code 10 or more) are fitted with the HOES
excitation function of the modified R-matrix, with the options of the
``<thm>`` block: the vertex boundary and kinematic factors, THM experiments
that share one profiled normalization and background, a coherent background,
the Coulomb line shape, the spectator-momentum window and angular
acceptance, the distortion factor :math:`R(E)` and a distorted-wave entrance
vertex with global optical potentials, a fixed-angle observable, under
Brune's or Park's parametrization. THM is opt-in: a project without THM
content is unaffected (:doc:`../user_guide/configure_menu`, "Runtime Options").
The model dependence of THM results is quoted from model averages over
refitted variants (``scripts/thm_model_average.py``, ``pyazr.modelavg``).
Theory and every option: :doc:`../theory/thm_implementation`; worked
projects: :doc:`examples`.

Fitting
-------

Parameters are fitted by **least squares** against the data
(:doc:`../user_guide/fitting`). What enters the objective — the data term, the
normalization and energy-shift penalties, nuisance parameters — is set out in
:doc:`../user_guide/chi_squared`.

- **Minuit2** (MIGRAD) is the default minimizer
- A **Levenberg–Marquardt** minimizer using the analytic Jacobian is available
  with ``--use-lm``, and is usually much faster for width-dominated fits
- **MINOS** error analysis gives asymmetric uncertainties
- **Covariance-based uncertainty bands** on the calculated cross section
  (``--covariance-band``)
- Parameter **limits** and **Wigner-limit bounds**, which can be populated
  automatically

Bayesian inference
------------------

Instead of a single best fit, sample the posterior with an
**affine-invariant ensemble sampler** — the same algorithm as ``emcee``
(:doc:`../user_guide/mcmc`). Priors for normalizations and energy shifts are
built automatically from the quoted experimental errors; priors on level
energies and widths are yours to state. The chain is written as CSV for
analysis in any tool.

Scripting
---------

Everything above is reachable from Python through :doc:`../user_guide/pyazr`,
which runs the AZURE2 engine in-process through a pybind11 module: no
subprocess, no socket. That covers custom minimizers, external samplers
(``emcee``, ``zeus``, ``dynesty``), parameter scans, cross-section
decomposition into individual level and interference contributions,
dimensionless widths, and programmatic editing of the model itself.

Performance
-----------

Two things make repeated evaluation cheap, and both matter most where it hurts
most — a long fit or an MCMC run.

**Derivatives are analytic.** The gradient of :math:`\chi^2`, and the full
residual Jacobian, are obtained by reverse accumulation through the same chain
the forward calculation uses, at roughly the cost of two forward evaluations
regardless of how many parameters are free. Finite differences would cost one
evaluation per parameter per iteration. This covers cross sections, S-factors,
phase shifts and analyzing powers; the one case still done numerically is an
analyzing power averaged over a target, which is a ratio of two integrals.

**Coulomb functions are cached, and the cache knows when to give up.** These are
among the most expensive quantities in an R-matrix calculation, and during a fit
the data energies stay fixed while the parameters move, so the same values are
wanted repeatedly. There is one situation where that stops being true: if an
energy shift is free, the energies move every iteration and a stored value is
never asked for twice. A cache that simply accumulated would grow without bound
and get slower as it grew. Each cache therefore watches its own hit rate and,
if too few of its entries are earning their keep, stops storing for nearby
energies — degrading to the uncached speed rather than past it. It keeps the
values at exactly the energies it has seen, in a bounded table (32 768 per
key), so a second session in the same process (``pyazr``) finds them: a
second session of the 12C+12C THM example starts in 2.6 s instead of 24.5 s, for 13 MB of memory. Values from such a table are
what recomputing gives, bit for bit.

Interfaces
----------

.. list-table::
   :widths: 22 78
   :header-rows: 1

   * - Interface
     - Use it for
   * - **Console**
     - Scripted or remote runs, batch jobs, HPC
       (:doc:`../reference/command_line`).
   * - **Python** (``pyazr``)
     - Anything programmatic (:doc:`../user_guide/pyazr`): the engine runs
       in-process through pybind11.

What AZURE2 does not do
-----------------------

Stated plainly, so you do not go looking:

- It does not compute nuclear structure. Levels, spins and parities are input.
- It does not select a model for you. Which levels to include, and which
  channels to free, are physics decisions.
- The MCMC reports an acceptance fraction but no autocorrelation time, so it
  cannot tell you whether a chain has converged. Use ``emcee``'s diagnostics on
  the output file.
- Uncertainty bands are covariance-based and therefore Gaussian near the
  minimum. For a non-Gaussian posterior, sample it.
