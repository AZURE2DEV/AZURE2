Computing Polarization Observables in AZURE2
============================================

This chapter is the companion to :doc:`polarization_theory`. It describes what
was actually built, how each step was tested, what went wrong, and how far the
result can be trusted. Everything here is checkable against the source.

What the code already had, and the one thing it did not
--------------------------------------------------------

Seyler's Eq. (4) needs five ingredients. AZURE2 had four of them:

* **the collision matrix** :math:`U`, from the A- or R-matrix inversion;
* **Coulomb and hard-sphere phases**, ``Unit::GetExpCoulombPhase`` and the
  hard-sphere phases stored per channel;
* **the Coulomb amplitude** :math:`C(\theta)`, ``Unit::GetCoulombAmplitude``;
* **Clebsch–Gordan and Racah coefficients**, ``AngCoeff::ClebGord`` and
  ``AngCoeff::Racah``;
* and the whole code is written in the **channel-spin representation** already,
  so :math:`s` and :math:`s'` are available per channel rather than needing to be
  recoupled out of a :math:`jj` scheme.

The missing ingredient was the angular functions. A search of ``src/`` and
``include/`` turned up exactly one angular function, ``Unit::GetLegendreP(L)``
— no associated Legendre functions and no spherical harmonics anywhere. As
:doc:`polarization_theory` explains, this is not an oversight but a direct
consequence of what the code had been asked to compute: unpolarized cross
sections need only :math:`\mu = 0`.

GSL was already a dependency and provides ``gsl_sf_legendre_sphPlm``, the
normalized associated Legendre function, so the addition was small
(``src/AngCoeff.cpp:37``):

.. code-block:: cpp

   complex AngCoeff::SphericalHarmonic(int l, int m, double theta, double phi) {
     if (l < 0 || std::abs(m) > l) return complex(0.0, 0.0);
     const int am = std::abs(m);
     const double norm = gsl_sf_legendre_sphPlm(l, am, std::cos(theta));
     complex y = norm * complex(std::cos(am * phi), std::sin(am * phi));
     if (m < 0) { y = std::conj(y); if (am % 2) y = -y; }
     return y;
   }

The negative-\ :math:`m` branch applies
:math:`Y_l^{-m} = (-1)^m \left(Y_l^{m}\right)^{*}`. GSL's ``sphPlm`` already
carries the Condon–Shortley phase, so it is not applied again here — applying it
twice is a mistake that leaves :math:`|A_y|` untouched and flips its sign, which
is precisely the class of error that internal checks cannot catch.

The step that made the rest easy
---------------------------------

The most useful thing found during this work was not written; it was already
there. Look at how ``AMatrixFunc`` forms its T-matrix element
(``src/AMatrixFunc.cpp:408``):

.. code-block:: cpp

   complex uphase = coulombPhaseEn * hardSpherePhaseEn
                  * coulombPhaseEx * hardSpherePhaseEx;
   complex umatrix = 2.0 * complex(0.0,1.0) * sqrtPenEn * sqrtPenEx
                   * this->GetUBilinear(jNum, chNum, chpNum);
   complex tphase  = coulombPhaseEn * coulombPhaseEn;
   if (chNum == chpNum) tmatrix = tphase - uphase * (1.0 + umatrix);
   else                 tmatrix = -uphase * umatrix;

Since :math:`U = \texttt{uphase}\,(1 + \texttt{umatrix})` and ``tphase`` is
:math:`e^{2i\omega_l}`, this is

.. math::

   \texttt{tmatrix} = e^{i(\omega_l + \omega_{l'})}
                      \left( \delta_{ss'}\delta_{ll'} - U^J_{s'l'sl} \right),

which is the bracket of Eq. :eq:`seyler` **with its exponential already
applied**. No phase has to be reconstructed, no convention has to be guessed,
and — most importantly — the polarization code is guaranteed to see the same
:math:`U` that the cross-section code sees, including every boundary-condition
and Brune-parametrization subtlety. Had this not been the case the sensible
approach would have been to rebuild :math:`U` from scratch, which would have
doubled the surface area for disagreement.

The amplitude matrix
--------------------

``Polarization::AmplitudeMatrix`` (``include/PolarizationFunc.h``) holds one
complex number per :math:`(s,\nu,s',\nu')` and is filled by accumulating one
reaction pathway at a time. The constructor enumerates the channel spins
available in the entrance and exit pairs, from :math:`|j_1 - j_2|` to
:math:`j_1 + j_2`, and allocates a slot for every projection pair.

``AddPathway`` is Eq. :eq:`seyler` transcribed:

.. code-block:: cpp

   for (double v = -s; v <= s + 1.e-6; v += 1.0) {
     const double cg1 = AngCoeff::ClebGord(s, (double)l, jValue, v, 0.0, v);
     if (std::fabs(cg1) < 1.e-12) continue;
     for (double vp = -sp; vp <= sp + 1.e-6; vp += 1.0) {
       const double mu = v - vp;
       if (std::fabs(mu) > lp + 1.e-6) continue;
       const double cg2 = AngCoeff::ClebGord(sp, (double)lp, jValue, vp, mu, v);
       if (std::fabs(cg2) < 1.e-12) continue;
       const complex y = AngCoeff::SphericalHarmonic(lp, (int)std::lround(mu), theta_);
       At(s, v, sp, vp) += complex(0.0,1.0) * std::sqrt(2.0*l+1.0)
                           * cg1 * cg2 * tMatrixElement * y;
     }
   }

The loops run over half-integers by stepping in units of one from
:math:`-s`, with a tolerance on the upper bound, and comparisons of spins use a
tolerance rather than equality — a spin of :math:`1/2` is exactly representable
but :math:`\nu - \nu'` accumulated in floating point is not reliably so.

``AddCoulomb`` adds :math:`-C(\theta)` on the diagonal in
:math:`(s,\nu)`, and only when the entrance and exit pairs coincide.
``AnalyzingPowerAy`` evaluates Eq. :eq:`ay` directly.

Validating it, in the order the checks were applied
----------------------------------------------------

The strategy was to test the amplitude matrix against something already trusted
*before* asking it for a new observable, so that a disagreement could only come
from the new code.

**Gate 1 — the unpolarized cross section, checked as angle independence.**
:math:`M` must reproduce what ``GenMatrixFunc::CalculateCrossSection`` produces
by the Blatt–Biedenharn route. The two differ by kinematic factors that are
tedious to match exactly, so the test used was sharper and needed no bookkeeping:
at fixed energy, the *ratio* of the two must be constant in angle. Any error in
the coupling order, or in the choice of :math:`l` against :math:`l'` inside the
spherical harmonic, gives an angle-dependent ratio. The ratio came out constant
to between :math:`10^{-9}` and :math:`10^{-11}`, which is the level of the
accumulated floating-point noise.

This gate is the one that matters. It tests the Clebsch–Gordan ordering, the
spherical-harmonic indices, the phase convention and the pathway enumeration all
at once, against a code path that has been in production for years.

**Gate 2 — the bounds and the zeros.** :math:`|A_y| \le 1` everywhere;
:math:`A_y \to 0` at :math:`\theta \to 0`; :math:`A_y \to 0` far below the
resonances where scattering is pure Coulomb.

A false negative was encountered here and is worth recording. On first inspection
:math:`A_y` appeared to be identically zero, and the natural conclusion was that
the spin-flip amplitudes were not being built. In fact only low-energy points had
been examined, where :math:`A_y = 0` is the *correct* answer. Scanning the full
energy range showed the expected structure. A test whose passing value and whose
failure value are both zero proves nothing.

**Gate 3 — the sign, against data.** As :doc:`polarization_theory` explains, no
internal check can fix the overall sign. Baumann *et al.* [Baumann1992]_ mark
four points in their fig. 4 where :math:`|A_y|` reaches unity. Scanning the
``tests/13N`` model over the same window reproduces all four, including the
pattern of three positive extrema and one negative:

.. list-table::
   :header-rows: 1
   :widths: 30 30 20

   * - Baumann fig. 4
     - computed
     - :math:`\Delta E`
   * - 1.665 MeV, 97°, +
     - 1.670, 100°, +0.998
     - 5 keV
   * - 1.725 MeV, 120°, +
     - 1.740, 125°, +0.998
     - 15 keV
   * - 1.750 MeV, 80°, −
     - 1.750, 80°, −0.992
     - 0
   * - 1.770 MeV, 145°, +
     - 1.775, 145°, +0.998
     - 5 keV

The agreement in position is within the precision of reading crosses off a
contour plot. The agreement in sign pattern is what fixes the convention.

That this works at all is a non-trivial statement about the model rather than
just the code: the ``tests/13N`` evaluation carries a :math:`3/2^-` level at
:math:`E_x = 3.503` MeV and a :math:`5/2^+` at 3.545 MeV, fitted to cross-section
and capture data with no knowledge of any polarization measurement, and
Baumann's table 1 gives 3.499 and 3.546 MeV from their phase-shift analysis of
:math:`A_y`. Two independent routes to the same two states.

Making it an observable
-----------------------

Computing :math:`A_y` at a point is one thing; letting a user *ask* for it is
another. The observable code 7 was added to the segment machinery, and two
defects surfaced that are worth describing because both were silent.

**A valid extrapolation line was rejected outright.** ``ExtrapLine`` reads its
ten fields and then calls ``getline`` to look for optional advanced-segment
data. For a plain segment those ten fields are the whole line, so the stream is
already at end-of-file and ``getline`` sets ``failbit``. ``WorkingCopy::MakePoints``
tests ``rdstate()`` and returns :math:`-1` on it — which aborts the parse of
``<segmentsTest>`` entirely. One plain segment therefore discarded every test
segment in the file, with no message. It had gone unnoticed because the GUI
always writes the trailing field; only a hand-written or generated ``.azr``
trips it. The fix is to read only when something is left.

**Target-effect sub-points never learned what they were.** A segment carrying
target integration is not evaluated at its own points. ``Unit::Calculate``
builds sub-points spanning the target thickness, evaluates those, and combines
them into a yield. Sub-points are copied from the parent *before* the observable
was stamped on it, so they never became analyzing-power points and the
:math:`A_y` branch never ran for them. The symptom was that of three declared
:math:`A_y` segments, exactly one — the one that happened to have no target
effect — returned an analyzing power, and the other two returned cross sections.

Diagnosing this took longer than it should have because two plausible
explanations had to be eliminated first: the stored points were verified to
carry the flag correctly after ``MakePoints``, and pointer identity showed that
the points being *calculated* were different objects entirely, with a null parent
``WorkingCopy``. Only then did the sub-point mechanism become the obvious candidate.
``AddSubPoint`` now propagates the observable (``src/Unit.cpp:1577``).

Averaging a ratio over a target
--------------------------------

Fixing the flag exposed the physics point of Eq. :eq:`aytarget`: the existing
integrator computes a yield, and running it on :math:`A_y` as though
:math:`A_y` were a cross section is meaningless.

``Unit::FoldSubPoints`` (``src/PointPass.cpp``) runs the
existing yield integrator twice — once on :math:`\sigma`, once on the product
:math:`\sigma A_y` — and divides:

.. code-block:: cpp

   for (int i=1;i<=n;i++) sigma[i-1] = GetSubPoint(i)->GetFitCrossSection();
   FoldPoint(*this, data, configure, results);
   const double denominator = GetFitCrossSection();

   for (int i=1;i<=n;i++)
     GetSubPoint(i)->SetFitCrossSection(sigma[i-1] *
                                        GetSubPoint(i)->GetAnalyzingPower());
   FoldPoint(*this, data, configure, results);
   const double numerator = GetFitCrossSection();

   for (int i=1;i<=n;i++) GetSubPoint(i)->SetFitCrossSection(sigma[i-1]);
   SetFitCrossSection(std::fabs(denominator) > 0.0 ? numerator/denominator : 0.0);

Reusing the integrator rather than writing a second one is deliberate: the
quadrature, the straggling model and the energy-loss treatment are then
identical to the cross-section path by construction, and there is only one of
them to maintain. The cost is one extra integration per analyzing-power point,
which is negligible against the R-matrix evaluation itself.

This also required :math:`A_y` to be carried *beside* the cross section rather
than replacing it, since :math:`\sigma` is the weight. Only a non-sub-point
substitutes :math:`A_y` into the reported value, which keeps output files,
:math:`\chi^2` and plotting free of special cases.

The dilution this produces is dramatic and is a genuine prediction, not a bug.
For the thick gas target in ``tests/13N`` the sub-point grid runs from 0.42 to
1.54 MeV; Rutherford scattering makes :math:`\sigma` diverge at the low end where
:math:`A_y \approx 0`, and a resonant :math:`A_y \approx 0.8` averages down to
about :math:`10^{-6}`. Comparisons against thin-target data must use segments
with no target integration.

.. warning::

   ``<targetInt>`` assigns effects to segments **by index**, and
   ``<segmentsTest>`` shares that numbering with ``<segmentsData>``. Test
   segments 1 and 2 therefore silently inherit whatever the data segments 1 and 2
   declare. This is not specific to analyzing powers, but it is much more visible
   here, because the wrong answer is a factor of :math:`10^{6}` rather than a few
   percent.

Getting data to test against
-----------------------------

Baumann *et al.* publish no table of :math:`A_y`. Their results are contour
plots, plus six angular distributions in fig. 1 at
:math:`E_p = 1.618, 1.658, 1.708, 1.738, 1.758` and 1.779 MeV. Those six panels
are the only numerically recoverable data in the paper, so they were digitised:
the six files under ``tests/13N/data/`` hold 178 points in all, 24 to 38 per
energy, spanning 1 to 177 degrees. Angles are centre-of-mass, as printed on the
figure axis, which is what observable 7 expects; energies are laboratory.

Two properties of that data matter when reading any fit against it, and are
repeated in ``tests/13N/README.md`` so they cannot be lost.

**They are samples of the drawn curve, not the measured points.** Baumann
measured at ten angles between 40 and 160 degrees; the files span 1 to 177
degrees with up to 38 points per energy. What is sampled is the curve of the
paper's phase-shift analysis, which is smooth and defined over the whole
angular range. Neighbouring points are therefore strongly correlated, and there
are many more of them than there were measurements -- so a :math:`\chi^2`
computed from them counts the same information repeatedly.

**The uncertainties are relative, which is the wrong model here.** They are 10%
of the value with its sign, so 50 of the 178 are negative and the smallest is
:math:`1.6\times10^{-5}`. A point where :math:`A_y` passes through zero does
not have a vanishing uncertainty. Those near-zero errors dominate everything
else. Until they are re-quoted as a roughly constant absolute value, of order
the digitisation precision, a fit against this set is not describing the data
within its stated errors.

Fitting it
----------

The analyzing-power data live in ``tests/13N`` as segments 11--16, one per
energy, beside the capture and scattering data of the same compound nucleus.
Fitting :math:`A_y` *alone* -- every level fixed except the excitation energy
and proton width of the two resonances the energy range is sensitive to --
finds both of them (``tests/13N/README.md`` gives the recipe):

.. list-table::
   :header-rows: 1
   :widths: 26 22 26 22

   * - parameter
     - fitted
     - Baumann table 1
     - start
   * - :math:`3/2^-`  :math:`E_x`
     - 3.5079 MeV
     - 3.499 MeV
     - 3.5032 MeV
   * - :math:`3/2^-`  :math:`\Gamma_p`
     - 41.9 keV
     - 57 keV
     - 55.2 keV
   * - :math:`5/2^+`  :math:`E_x`
     - 3.5444 MeV
     - 3.546 MeV
     - 3.5453 MeV
   * - :math:`5/2^+`  :math:`\Gamma_p`
     - 45.8 keV
     - 50 keV
     - 49.0 keV

The excitation energies come out 9 keV and 2 keV from the published values,
which is the result worth having: an R-matrix model fitted to :math:`A_y` alone
lands on the same two states, from the correct side, knowing nothing about the
cross section.

The widths do not, and the reason is the uncertainty model rather than the
physics. :math:`\chi^2` per point is 40.6 -- the fit is not describing the data
within its stated errors, because the points near :math:`A_y = 0` carry
uncertainties of order :math:`10^{-5}` and outweigh everything else, pulling
both widths low.

Differentiating it
------------------

The analyzing power has an exact adjoint, which matters because without one a
fit either falls back to numerical derivatives or -- worse -- uses the wrong
ones. Before this was written, an analyzing-power point fell through
``AMatrixFunc::PointTBar`` into the differential-cross-section branch, since
:math:`A_y` segments are flagged differential. It silently returned
:math:`\partial\sigma/\partial p` where :math:`\partial A_y/\partial p` was
wanted.

One structural fact makes the derivative easy. ``AddPathway`` is called in a
loop over exactly the ``(k, m)`` K-group and M-group indices that
``PointTBar`` uses for its T-matrix cotangents ``tBar``, so the forward and
reverse passes are the same loop and no index mapping is needed. And since
:math:`M` is *linear* in :math:`T`, the coefficient that ``AddPathway``
multiplies :math:`T` by **is** the derivative:

.. math::

   M_{s'\nu' s\nu} = \sum_{k,m} c^{(k,m)}_{s'\nu' s\nu}\, T_{k,m}
                     + \text{(Coulomb)},
   \qquad
   \frac{\partial A_y}{\partial T^{*}_{k,m}}
     = \sum_{s'\nu' s\nu} \overline{c^{(k,m)}_{s'\nu' s\nu}}\;
       \frac{\partial A_y}{\partial M^{*}_{s'\nu' s\nu}} .

The Coulomb amplitude depends only on energy, so it drops out.

With :math:`u_i = M_{s'\nu',+1/2}` and :math:`d_i = M_{s'\nu',-1/2}`, and
:math:`A_y = N/D` as in :eq:`ay`, the Wirtinger derivatives are

.. math::

   \frac{\partial N}{\partial u_i^{*}} = i\, d_i, \quad
   \frac{\partial N}{\partial d_i^{*}} = -i\, u_i, \quad
   \frac{\partial D}{\partial u_i^{*}} = u_i, \quad
   \frac{\partial D}{\partial d_i^{*}} = d_i,

so that

.. math::

   \frac{\partial A_y}{\partial u_i^{*}} = \frac{i\, d_i}{D}
       - \frac{N}{D^{2}}\, u_i ,
   \qquad
   \frac{\partial A_y}{\partial d_i^{*}} = -\frac{i\, u_i}{D}
       - \frac{N}{D^{2}}\, d_i .

``AmplitudeMatrix::AnalyzingPowerBar`` returns twice these, matching the
cotangent convention the rest of ``AMatrixFunc`` uses -- it finally takes
``Re(conj(bar) * dz/dp)`` with no further factor, so the bar must carry the
:math:`2` that a real function of a complex variable requires.
``PathwayAdjoint`` then walks the ``AddPathway`` loop and contracts. Everything
downstream -- T to :math:`U`, :math:`U` to the level matrix, level matrix to
:math:`E_\lambda` and :math:`\gamma` -- is the machinery that already existed.

Verified against central differences on all 71 analyzing-power rows of
``tests/13N`` and all 14 free parameters. Agreement is at :math:`10^{-9}` to
:math:`10^{-10}` for twelve of them. The two level-energy parameters, whose
derivatives are the largest, show :math:`4\times10^{-6}` at a step of
:math:`10^{-5}` -- and that residue falls as :math:`h^2`
(:math:`1.5\times10^{-5}`, :math:`1.5\times10^{-7}`, :math:`1.7\times10^{-9}`
for :math:`h = 10^{-4}, 10^{-5}, 10^{-6}`), which is finite-difference
truncation rather than an error in the adjoint. The capture-channel widths give
identically zero, correctly: they cannot affect elastic scattering.

A point whose :math:`A_y` is averaged over a target is deliberately not
supported. That quantity is a ratio of two integrals (Eq. :eq:`aytarget`), so
its derivative needs the quotient rule across sub-points and both integrals
differentiated. Rather than approximate it, such a point reports itself
unsupported, which makes the whole Jacobian unavailable and returns the fit to
numerical derivatives.

Using it
--------

In the GUI, choose *Analyzing Power* from the **Data Type** menu when adding a
data or test segment. It behaves like a centre-of-mass differential segment:
the angle fields are enabled, **Vary Norm?** is disabled because a
normalization factor means nothing for a ratio, and the Plot tab switches the
y-axis to linear and to *Cross Section* when such a segment is drawn, since a
logarithmic axis cannot show a quantity that goes negative.

By hand, the observable is code 7. Angles are centre-of-mass and energies
laboratory, as for any differential segment:

.. code-block:: text

   <segmentsData>
   1  1  1  1.5  1.9  40  160  7  1  0  5  0  0.005  0  data/baumann_ay.dat 0 0
   </segmentsData>

The data file carries ``E_lab  theta_cm  A_y  dA_y``. From Python:

.. code-block:: python

   from pyazr import Session
   with Session("13N.azr") as azr:
       ay = azr.evaluate().data[0].model     # A_y of the first data set

Because :math:`A_y` is reported in place of the cross section, everything
downstream — :math:`\chi^2`, output files, plotting, fitting, MCMC — works
without modification.

Two things to keep in mind. A normalization factor is meaningless for a ratio, so
leave ``varyNorm`` at 0. And use segments without target integration when
comparing against thin-target data, for the reason given above.

Capture channels
----------------

A photon exit has no amplitude matrix of the form of Seyler's Eq. (4), so the
capture analyzing power is built the other way round: from the Legendre
coefficients of Seyler and Weller [SeylerWeller1979]_, Eqs. (20) and (21), in
the channel-spin representation. ``CompoundSystem::CalcCaptureAnalyzingPower`` builds the
coefficient table; ``GenMatrixFunc::AnalyzingPowerCoefficientsOf`` sums the
numerator and denominator coefficients per order at each energy, and the
reader's angular row (``P_k`` and ``P_k^1`` at its angle) evaluates

.. math::

   A_y(\theta) = \frac{\sum_k b_k P_k^1(\cos\theta)}
                      {\sum_k a_k P_k(\cos\theta)}

and ``AMatrixFunc::PointTBar`` differentiates it (its T-matrix cotangents are then
back-propagated with the other units at the same energy, ``AMatrixFunc::TBarAdjoint``). The forward evaluation
consumes the T-matrix elements the code has already computed, external capture
included: a term may pair two internal pathways, two external ones, or one of
each, exactly as the ``Interference`` objects of the unpolarized angular
distribution do.

Where the pathway pairs come from
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The interference list of the pathway table (``include/PathwayTable.h``) already
pairs pathways for the unpolarized angular distribution, but only *within* one
spin group — one entrance channel spin — because Eq. (20) forces
:math:`s = s'`. Eq. (21) does not, and the channel-spin off-diagonal terms are
the whole point of the observable, so the terms are built over ordered pairs
drawn from **all** spin groups of the exit. Each term therefore carries its own
spin-group index on each side, which is why it is a list of its own
(``CaptureAyTerm``) rather than another interference.

The terms cost 9-j symbols, so they are built at set-up only for the reactions
that a capture analyzing-power data set names: a run without one never pays
for them.

Three conventions, settled numerically
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The paper leaves three things implicit, and each of them is a silent factor or
sign if guessed wrong. All three were settled against the worked example the
paper prints on p. 458 (``tests/13N_capture_ay/seyler_weller_check.py``
reproduces every one of its coefficients, :math:`a_0` through :math:`a_4` and
:math:`b_1` through :math:`b_4`, to the two decimals given):

* :math:`X(l s b; l' s' b'; k 1 k)` is the **bare 9-j symbol**, not the
  :math:`[\prod (2j+1)]^{1/2}`-normalized Fano X. The normalized form is wrong
  by a factor of order 100 here.
* :math:`P_L^M` is the associated Legendre function **without** the
  Condon-Shortley phase (their Eq. (12) carries the :math:`(-1)^M` explicitly),
  so ``AngCoeff::LegendreP1`` is the negative of ``gsl_sf_legendre_Plm``.
* The terms are written with the larger-:math:`L` channel first, which fixes the
  sign of the :math:`\sin(\phi - \phi')` factor; the sum over ordered pairs in
  the code makes this automatic.

What pins it inside AZURE2
~~~~~~~~~~~~~~~~~~~~~~~~~~

The same table carries :math:`a_k`, and the denominator
:math:`\sum_k a_k P_k` must reproduce the differential capture cross section
AZURE2 builds by the entirely separate Blatt-Biedenharn route of the
interference list, up to the angle-independent factor
:math:`400\pi/(\text{geom} \times I_1I_2)` — since that route's ``z1z2`` is
:math:`a_k/4` and ``GenMatrixFunc`` forms
:math:`\sigma = \mathrm{Re}(\text{sum})/\pi \times \text{geom} \times I_1I_2/100`.
Set ``AZURE2_CAPPOL_DEBUG=1`` to print the ratio per point. It agrees to machine
precision, which is what pins the pathway enumeration, the coupling order, every
hat factor, and the identification of Seyler and Weller's :math:`R` with the
code's T-matrix element.

What the :math:`a_k` check cannot see is a global complex conjugation:
:math:`a_k` depends on :math:`\mathrm{Re}\,R R'^*` and :math:`b_k` on
:math:`\mathrm{Re}\,(i R R'^*)`, so :math:`R \to R^*` would leave the cross
section untouched and flip the sign of :math:`A_y`. The convention is inherited
rather than assumed: the capture T-matrix element comes out of the same
``GetUBilinear`` as the particle one, whose imaginary part is what the
elastic :math:`A_y` — validated against measured data in ``tests/13N`` — already
rests on.

The adjoint
~~~~~~~~~~~

:math:`A_y = N/D` with :math:`N` and :math:`D` each bilinear in the T-matrix
elements, so with
:math:`\partial \mathrm{Re}(T_1 T_2^*)/\partial T_1^* = T_2/2` and
:math:`\partial \mathrm{Re}(i T_1 T_2^*)/\partial T_1^* = -i T_2/2`,

.. math::

   \frac{\partial A_y}{\partial T_1^*}
     = \frac{-i\, b_k P_k^1 T_2 - A_y\, a_k P_k T_2}{2D} ,

and its partner with :math:`1 \leftrightarrow 2` and :math:`i \to -i`. Both
sides of every term are accumulated, into ``tBar`` or ``ecBar`` according to
whether that side is an internal or an external-capture pathway. It agrees with
central differences to about :math:`10^{-6}` of the column scale.


What is not done
----------------

* **Target and residual-nucleus operators in capture.** ``spin_observable``
  on a photon exit computes analysing powers of the beam only (Seyler and
  Weller's sums; below); target analysing powers, beam-target correlations and
  the polarization of the residual nucleus are refused.
* **The analytic gradient of a capture analysing power over a line window.**
  The value is the ratio of the line-integrated sums, which the per-node
  adjoint does not give; a fit with such a data set takes finite differences
  for its whole gradient ("analytic block BAILED" under ``AZURE_GRAD_CHECK``).
* **In-plane outgoing components** (:math:`P_{x'}`, :math:`K_x^{x'}`,
  :math:`K_z^{z'}` ...). They need the exit frame (:math:`z'` along
  :math:`\mathbf k_\text{out}`) pinned; only normal (*y*) exit operators are
  meaningful in a ``spin_observable`` today.
* **Attenuation coefficients for the capture** :math:`A_y`. When a segment
  carries target effects, ``Unit::CalcLegendreP`` folds the geometric
  attenuation :math:`Q_k` into :math:`P_k`, but there is no :math:`Q_k^1` for
  the :math:`P_k^1` of the numerator. Use segments without target integration,
  which is the right choice for an analyzing power anyway.
* **Analytic derivatives through a target integration.** :math:`A_y` itself now
  has an exact adjoint (see below), but a point whose :math:`A_y` is averaged
  over a target is a ratio of two integrals and is not differentiated
  analytically. Such a point returns *unsupported*, which makes the whole
  Jacobian unavailable and falls the fit back to numerical derivatives -- coarse,
  but never wrong.
* **Photon polarization** (linear or circular) for capture exits. The capture
  analyzing power is the only capture polarization observable implemented.


General spin observables (the quantity ``spin_observable``)
-----------------------------------------------------------

A data set or extrapolation of quantity ``spin_observable`` names its
observable with the field ``operator``, one token:

.. code-block:: text

   token := side [ '>' side ]
   side  := term { '*' term }
   term  := who ':' op
   who   := b | t | e1 | e2          beam, target, exit particle 1 (light) or 2 (heavy)
   op    := x | y | z                vector: S_i / j (Pauli matrices for spin 1/2, Ohlsen's S_i for spin 1)
          | xx | yy | zz | xy | xz | yz    Cartesian tensor, spin 1 only: (3/2)(S_i S_j + S_j S_i) - 2 delta_ij
          | T<k><q> | iT<k><q>       spherical tensor tau_kq (Madison normalization), q >= 0; "i" multiplies by i

Entrance terms (``b``, ``t``) form the operator on the incident spins, exit
terms (``e1``, ``e2``) the operator on the outgoing ones; with ``>`` the left
side is the entrance and the right side the exit (a polarization transfer).
``b:y`` is :math:`A_y`, ``t:y`` the target analysing power, ``b:y*t:y``
:math:`C_{yy}`, ``b:yy`` and ``b:T20`` tensor analysing powers of a spin-1
beam, ``e1:y`` an outgoing polarization, ``b:y>e1:y`` a transfer coefficient.
Literature names are ambiguous between the spin correlations of spin-1/2
particles and the tensor analysing powers of spin 1 (:math:`A_{yy}` is
either), so a project carries only this grammar. The frame is the Madison
one (:math:`z` along :math:`\mathbf k_\text{in}`, :math:`y` along
:math:`\mathbf k_\text{in}\times\mathbf k_\text{out}`); the exit operators
use the same :math:`y`.

The amplitude matrix of the previous sections holds :math:`M(s'\nu';s\nu)` in
the channel-spin basis. Decomposing both indices with the Lane–Thomas
coefficients the :math:`A_y` code already uses (``ParticleCG``, particle 1
first),

.. math::

   F(m_3 m_4; m_1 m_2) = \sum_{s s'} \langle j_1 m_1 j_2 m_2|s\nu\rangle
                        \langle j_3 m_3 j_4 m_4|s'\nu'\rangle M(s'\nu';s\nu),

gives the amplitude in the product basis of the particles' projections, and
every observable is one trace ([Ohlsen1972]_):

.. math::

   O = \frac{\mathrm{Re}\,\big(c\,\mathrm{Tr}(F A F^\dagger B)\big)}{\mathrm{Tr}(F F^\dagger)},

with :math:`A` a product of beam and target operators, :math:`B` of exit
operators (unity for analysing powers and correlations) and :math:`c = i` for
:math:`iT_{kq}`. The token, its matrices and the trace are angular-momentum
algebra and live in ``physics/`` (``azure2/physics/SpinObservable.h``, checked
without a project by ``physics_spin_observable``);
``Polarization::AmplitudeMatrix::SpinObservableValue`` builds :math:`F` from
the amplitudes. A site's record of an analysing power holds the amplitudes'
coefficients and no operator (``SiteObservable.h``), so the operator is the
reader's: its angular row carries it, and ``analyzing_power`` keeps its own
code path with every result as it was.

**Adjoint.** With :math:`N=\mathrm{Tr}(FAF^\dagger B)` and
:math:`D=\mathrm{Tr}(FF^\dagger)`, :math:`\partial N/\partial F^* = BFA`,
:math:`\partial N^*/\partial F^* = B^\dagger F A^\dagger` and
:math:`\partial D/\partial F^* = F`, so

.. math::

   \frac{\partial O}{\partial F^*} = \frac{\tfrac12\,(c\,BFA + c^*B^\dagger F A^\dagger) - O\,F}{D}.

:math:`F` is linear in :math:`M` with real coefficients and :math:`M` linear in
:math:`T`, so ``SpinObservableBar`` maps this back to the amplitude slots and
``PathwayAdjoint`` finishes the contraction. ``AZURE_GRAD_CHECK`` agrees with
central differences to :math:`10^{-7}` of the largest component on the test
projects.

**Capture.** On a photon exit (a particle entrance) the operator must act on
the beam alone, up to rank 2. The pathway table holds, beside :math:`a_k` and
:math:`b_k`, Seyler and Weller's :math:`c_k`, :math:`d_k`, :math:`e_k`
(Eqs. (22)–(25), ``capture_tensor_coefficients``; zero below spin 1); the
record keeps the five sums per order and the beam's spin, and the reader's
operator weights them (``CaptureSpinWeightsOf``: the operator expanded in the
Madison :math:`\tau_{kq}`, :math:`T_{10} = 0`, :math:`T_{1\pm1}` imaginary
and :math:`T_{2q}` real by parity):

.. math::

   O = w_0 + \frac{\sum_k\left[w_v b_k P_k^1 + w_{20} c_k P_k + w_{21} d_k P_k^1
         + w_{22} e_k P_k^2\right]}{\sum_k a_k P_k} ,

with :math:`w_v = (x+1)/(3x)` for :math:`A_y`, :math:`w_{20} = 1` for
:math:`T_{20}`, :math:`w_{21} = w_{22} = 1/2` for :math:`T_{21}`,
:math:`T_{22}`. The gradient is that of :math:`A_y` with the shares
:math:`h = w_v b_k P_k^1` (on :math:`\mathrm{Re}\,iTT'^*`) and
:math:`g = w_{20} c_k P_k + w_{21} d_k P_k^1 + w_{22} e_k P_k^2` (on
:math:`\mathrm{Re}\,TT'^*`), ``capture_spin_cotangents``. With ``line_window``
the five sums are integrated over the final state's line shape and the value is
their ratio. Checked against the trace of an m-scheme amplitude
(``physics/tests/capture_spin_test.cpp``: 1,904 cases, spins 1/2, 1, 3/2, to
2e-15) and end to end (``tests/capture_tensor_ap``: nine operators of a spin-1
model against a substate truth to 3e-10, the pure :math:`^4S_{3/2}` limit
:math:`A_{yy} = 0.2` of d + t capture, the line window, the analytic gradient
to 2e-10).

**What is refused.** A beta pair or a photon entrance; on a photon exit, an
operator on the target or the residual nucleus, or of rank above 2; an
operator on a particle of spin 0; a Cartesian tensor on a spin other than 1; a
rank :math:`k > 2j`; a lab angle.

**Validation** (``tests/spin_observables_p3He``, ``_dd``, ``_reaction``):

* an independent code (mpmath Coulomb functions, sympy Clebsch–Gordan, its own
  S-matrix and operators) on p+\ :sup:`3`\ He with :math:`l`- and
  :math:`s`-mixing (15 observables) and identical-boson d+d (19, symmetrized,
  with tensor powers): agreement to :math:`10^{-6}`–:math:`10^{-7}`;
* time reversal in a reaction (:sup:`3`\ H(p,n)\ :sup:`3`\ He against
  :sup:`3`\ He(n,p)\ :sup:`3`\ H at the same excitation energy): beam
  analysing power = outgoing polarization of the inverse, target analysing
  power = the other outgoing polarization, and the transfer coefficients, to
  :math:`10^{-9}`;
* the operators against the Madison closed forms in :math:`S_x, S_y, S_z`,
  :math:`A_{xx}+A_{yy}+A_{zz}=0`, and the value for spin 1/2 on spin 0
  (:math:`M = g + h\sigma_y`) in ``physics/tests/spin_observable_test.cpp``.
