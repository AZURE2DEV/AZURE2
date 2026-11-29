Energy uncertainties of the data (x errors)
===========================================

A data point measured at a beam energy that is itself uncertain by :math:`\sigma_E` (point to point, uncorrelated)
can carry that uncertainty.  It enters the chi-squared as an *effective variance* (J. Orear, "Least squares when both
variables have uncertainties", Am. J. Phys. **50**, 912 (1982), doi:10.1119/1.12972; erratum Am. J. Phys. **52**, 278
(1984), doi:10.1119/1.13941): the residual of the point is divided by

.. math::

   \sigma_\mathrm{eff} = \sqrt{\sigma_y^2 + V_x},

where :math:`\sigma_y` is the error column and :math:`V_x` the variance of the model prediction :math:`f` over a
Gaussian of width :math:`\sigma_E` in the point's energy.  :math:`f` is the quantity the point is compared with, with
the data set's apparatus folds, in the units and frame of the datum and with its normalisation divided out, so that
:math:`V_x` is in the units of :math:`\sigma_y^2`.  The prediction compared with the datum stays :math:`f(E)`: the
mean over :math:`\sigma_E` is not used (that would be a resolution fold, which is the beam's energy spread,
:doc:`experimental_effects`).  Use it for point-to-point energy scatter.  A common calibration offset of a whole data
set is an energy shift (:doc:`segments`), and the beam spread and the target thickness are experimental effects.

Off by default: a project without the field gives every output byte for byte as before.

Giving it
---------

One field of the ``dataset`` record (format 3, :doc:`../reference/format3`), in the frame of the data set's energy
column (lab for ``E_lab``, c.m. for ``E_cm``):

.. code-block:: text

   energy_error   column            # sigma_E per row: a column energy_error[<unit>] after the fourth
   energy_error   constant 3 keV    # one sigma_E for every point
   energy_error   percent 0.5       # sigma_E = 0.5 % of E

With ``column`` the data set's ``columns`` name the role, e.g. ``columns E_lab[MeV] _ value error
energy_error[keV]``; without the field such a column is not read.  Refused (``E_ENERGY_ERROR``): ``column`` without
the column, a negative or non-numeric :math:`\sigma_E`, THM data, beta-delayed spectra, and a data set with a
covariance file (put the scatter into the covariance file instead).  The window's Segments tab has an *x error*
control for the same field (:doc:`graphical_interface`), and its Plot tab draws :math:`\sigma_E` as horizontal bars and
the residuals over :math:`\sigma_\mathrm{eff}` (pyazr's and the web page's residuals are the engine's, over
:math:`\sigma_\mathrm{eff}` too); pyazr edits it as any field
(``project.set("cap_g0", energy_error="constant 3 keV")``).

How V_x is computed
-------------------

With the three-point Gauss-Hermite rule of a Gaussian: the prediction at :math:`E` and :math:`E \pm \sqrt{3}\,\sigma_E`
(the nodes taken in the energy column's frame and carried to the lab), weights 2/3, 1/6, 1/6,
:math:`\bar f = \sum_k w_k f_k`, :math:`V_x = \sum_k w_k (f_k - \bar f)^2`.  For a linear :math:`f` this is
:math:`(f'\sigma_E)^2` exactly; unlike the first-order slope term it does not vanish at the top of a resonance.
Against dense quadrature (``tests/reference/effective_variance_reference_test.cpp``): exact for a linear model, within
3e-8 for a sub-barrier cross section at :math:`\sigma_E/E \le 1\%`, and on a Breit-Wigner within 1 % while
:math:`\sigma_E/\Gamma \le 0.03` and within 9.2 % wherever :math:`\max|f(E\pm\sqrt3\sigma_E) - f(E)| \le 0.3\,f(E)`.
Beyond that the rule is doubtful (72 % off at :math:`\sigma_E = \Gamma`), and the run warns once,
``W_ENERGY_ERROR_COARSE``, with the first such point.

The model at the outer nodes is computed on a copy of the data, the points moved to those energies by the energy-shift
path; a folded point's quadrature support is planned at set-up to reach them, so nothing is planned again during a
fit, and the nodes are evaluated, not interpolated (on test project T2's thin-target data set the variance equals the
three-point spread of two runs shifted by a fixed :math:`\mp\sqrt3\,\sigma_E` to 1e-8).  An evaluation of the
chi-squared costs what it cost without x errors (T1: 1.4 ms against 1.5 ms per evaluation; T2 with one folded data set:
31.7 ms against 31.8 ms); a refresh of :math:`V_x` costs three to four evaluations.

Frozen during a minimisation
----------------------------

If :math:`V_x` followed the parameters inside a minimisation, the fit could lower the chi-squared by steepening the
model.  It does not: :math:`V_x` is frozen at the starting parameters of a fit pass and held while the minimiser runs
(the gradient is then that of fixed errors), refreshed at the pass's end point, and the minimisation repeated until the
refreshed chi-squared changes by less than 0.1 or ``--x-error-passes=N`` passes ran (default 3).  This holds for every
fitter of the program and of ``Session.fit_with_engine`` (MIGRAD, the gradient fit, Levenberg-Marquardt, NLopt); the
output says how many passes ran and the last change::

   x errors: fit pass 1: chi^2 23.46616822 with the effective variances of its start, 23.18918528 with those of its end point (change 0.277).
   x errors: 2 fit pass(es) with frozen effective variances; last change of chi^2 0.0200768.

HESSE, MINOS and the band covariance after a fit use the variances of the fit's end point.  A calculation takes them at
its parameters (an extrapolation has no data, hence no x errors).  The engine's MCMC sampler takes them **frozen at its
start point** for the whole chain and says so: the posterior is that of fixed errors, without the
:math:`\sum\ln\sigma_\mathrm{eff}^2` term a live variance would need.  A fit or sampler outside the engine on pyazr's
objective (scipy, iminuit, emcee, rmfit) sees the session's frozen values; ``Session.refresh_x_errors(x)`` refreshes
them (:doc:`pyazr`).

What it does and does not do (synthetic test)
---------------------------------------------

Sixty synthetic data sets of T1's 12C(p,γ) capture across the 1/2\ :sup:`+` level (Γ\ :sub:`p` = 33 keV, 40 points,
4 % errors), the resonance energy and two widths free:

.. list-table::
   :header-rows: 1
   :widths: 30 14 14 14 28

   * - data
     - chi²/N without
     - chi²/N with
     - pulls with (sd)
     - width bias (amplitude g\ :sub:`p`): frozen / live weights
   * - y drawn from N(f(E), σ_y² + V_x), σ_E = 4 keV
     - 21.7
     - 0.96
     - 0.98, 0.83, 0.84
     - +1.0 % ± 0.8 % / −2.6 % ± 0.7 %
   * - true energy scatter, σ_E = 2 keV
     - 6.2
     - 0.97
     - 1.01, 0.98, 0.99
     - +1.4 % ± 0.5 % / +0.3 % ± 0.5 %
   * - true energy scatter, σ_E = 4 keV
     - 21.3
     - 1.00
     - 1.04, 0.91, 0.90
     - +6.9 % ± 1.1 % / +1.5 % ± 0.8 %

The first row is the method's own model: with frozen variances the width is unbiased, while minimising a chi-squared
whose variances follow the parameters ("live" weights) narrows the resonance by 2.6 %, 3.6 standard errors.  With true
energy scatter the data themselves are, on average, the model folded with a Gaussian of width σ\ :sub:`E`: near a
peak the mean of :math:`f(E+\delta)` is :math:`f + f''\sigma_E^2/2`.  The effective variance widens the errors but does
not fold the model, so the fitted width keeps a bias of order :math:`(\sigma_E/\Gamma)^2` (here +1.4 % at
:math:`\sigma_E/\Gamma_\mathrm{lab}` = 0.06, +6.9 %, 0.7 of its error, at 0.11); the live weights partly cancel it by
their own bias of the opposite sign.  Where :math:`\sigma_E` is not small against a resonance's width, model the spread
as the beam's energy spread instead.

``examples/x_errors_synthetic`` is a project of this kind with the option off and on (:doc:`../getting_started/examples`).
