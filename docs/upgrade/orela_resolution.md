# The ORELA resolution function as a UDR table

SAMMY's analytic resolution function for the Oak Ridge Electron Linear Accelerator (its "ORR", the `ORRES` lines of
card set 9) is computed in Python and written in the UDR format the engine already folds
(`experiment/src/KernelUdr.cpp`, the `udr` field of a `detector` record). No engine code is specific to it. Module `pyazr/resolution_orela.py`, test
`tests/pyazr/resolution_orela_test.py` (ctest `pyazr_resolution_orela`), user guide: `experimental_effects.rst`, section
"ORELA resolution function (SAMMY's ORR) as a UDR table".

## 1. The function

Source: SAMMY manual (ORNL/TM-9179), chapter "Experimental conditions", section "Oak Ridge Resolution Function (ORR)".
The resolution function is I = I₁ ∗ I₂ ∗ I₃ ∗ I₄ in flight time, evaluated at the point's nominal energy E.

| | component | definition (t in time, l in flight-path length) | mean |
|---|---|---|---|
| 1 | electron burst | 1/p on 0 < t < p | p/2 |
| 2a | water moderator | l^m e^(−l/Λ) / (m! Λ^(m+1)), Λ = Λ₀ + Λ₁ ln E + Λ₂ ln² E, m = 1 … 10 | (m+1)/a, a = b/Λ |
| 2b | tantalum target | 0 below x₁; u + v on (x₁, x₂); u + w on (x₂, x₃); w beyond; u = e^(−a²(l−x₀)²), v = α (l/x₂) e^(−w(l−x₂)), w = α e^(−w(l−x₂)); normalised to 1 | by quadrature |
| 3 | channel width | 1/c on 0 < t < c; c by energy region | c/2 |
| 4a | NE110 | ∝ e^(−λσ(E) l) on 0 < l < δ | 1/f − d e^(−fd)/(1 − e^(−fd)) |
| 4b | lithium glass | D g on 0 < t < d; D e^(−f(t−d)) beyond; D = f/(1 + g f d) | (g f d · f d/2 + 1 + f d) / (f (1 + g f d)) |

Length to time (manual, "Converting length to time dependence"): l = b t with b = √(2E/mₙ), so xᵢ = xᵢ′/b, d = δ/b,
f = λσb, a = b/Λ, and the tantalum a and w are multiplied by b. Units as on SAMMY's lines: p, c, d in ns, f in 1/ns,
lengths in mm, tantalum a and w in 1/mm, λ in molecules per mm·barn, E in eV. The flight time is
t = 72.298 L/√E µs (L in m), from mₙ c² = 939.56542052 MeV (SAMMY's own constant gives 72.2985).

What the source was used for (the manual leaves these open): the units above; that Λ is in mm with ln E of E in eV; that
m is the fourth flag of the first `WATER` line; the order of the `TANTA` lines (a; x₁ x₂ x₃ x₀; w α); that the NE110
cross section is linear in E between the given points and continued along the end segments; that SAMMY displaces the
function by ⟨t⟩ = Σ of the component means (so the table goes with `centred yes`); and the layout of the lines
(A5, 1X, 4I1, 4F10.1).

## 2. How it is computed

The manual says the convolution is "performed analytically where possible and numerically where necessary" and gives
the form of the result, not its coefficients. Here:

1. **Burst, channel and detector in closed form.** With Aₙ the n-fold antiderivative of the detector function
   (A₀ the function itself), a convolution with a square of width w is [Aₙ₊₁(t) − Aₙ₊₁(t − w)]/w. So burst ∗ channel
   ∗ detector is the second difference of A₂ divided by pc, and its cumulative distribution that of A₃. The Aₙ are
   elementary: with φₙ(x) = Σₖ (−x)ᵏ/(k+n)!, NE110 has Aₙ(u) = D uⁿ φₙ(fu) up to d, and lithium glass has
   D g uⁿ/n! up to d and D (u−d)ⁿ φₙ(f(u−d)) beyond, each continued past d by the polynomial of a finished
   distribution. φₙ is summed as a series below x = 0.5 (no cancellation at small f). No detector: A₁ is the step.
2. **The source numerically**: I(t) = ∫ I₂(s) K(t − s) ds by 10-point Gauss–Legendre on panels that end at every
   breakpoint of either factor (0, p, c, d and their sums, shifted by t; x₁, x₂, x₃) and at marks along each
   exponential scale (k/a, k/f, k/w).
3. **The table holds cell averages.** A block is `points` uniform delays from one step below 0 to one step above
   the support (exponential tails cut at e⁻²³); the value at a node is [C(τ + h/2) − C(τ − h/2)]/h with C the
   cumulative distribution (the same integral with the next antiderivative). The table's integral and mean are then
   the function's on any grid, and a jump (a burst alone) or a component narrower than h costs O(h²) in the
   variance instead of O(h) in the area.
4. **Energy dependence.** One block per energy. The engine interpolates two neighbouring blocks linearly in E, node
   by node (delays and densities), so every block has the same number of nodes; a boundary between two channel
   widths gets a pair of energies 10⁻⁹ apart so that no interpolation spans the step.

The UDR format represents the function without loss beyond these two discretisations, so nothing in C++ changed.

## 3. Not implemented

- The "old" form of the `ORRES` lines.
- Fitting a resolution parameter: the table is of fixed values. (SAMMY varies them by finite differences.)
- A mixture of tantalum-target and water-moderator neutrons (not in SAMMY either).
- SAMMY's RPI/GELINA/n_TOF function (card set 14).

## 4. Verification (measured, CRC login node)

**Closed forms** (`resolution_orela_test.py`, at 180 keV): each component alone has `mean()` equal to its closed form
(10⁻¹²) and a table (2001 points) with integral 1 (10⁻⁹), mean (≤ 1.3 × 10⁻⁶) and variance (≤ 5.1 × 10⁻⁶) of the
closed form; the water moderator's cumulative distribution is the incomplete gamma function (3 × 10⁻¹⁶); burst ∗
channel is the trapezoid (6 × 10⁻¹⁶ of its height); a tantalum target with a = α = 0 is the square on (x₁, x₃) and
with x₁ = x₂ = x₃ the exponential of mean x₃ + 1/w. For the four combinations of source and detector with burst and
channel, the table's mean and variance are the sums over the four components (≤ 3.6 × 10⁻⁶, ≤ 1.2 × 10⁻⁵), the
density equals an FFT convolution of the sampled components (≤ 1.4 × 10⁻⁴ of the peak, the FFT's own accuracy) and
the differences of the cumulative distribution (≤ 1.3 × 10⁻⁵). A vanishing burst, channel or detector gives the
function without it (≤ 4.5 × 10⁻⁷ of the peak).

**Through the engine** (17O(n,α) model of `tests/udr_low_energy`, 69 points across its resonances at 0.19 and
0.25 MeV, 7 m flight path, where the folds change the cross section by more than a factor 2):

| check | measured | tolerance |
|---|---|---|
| channel-only table (20 ns) against the engine's own 20 ns channel on a 2 ps spike table | 9.2 × 10⁻⁵ | 10⁻³ |
| the same table against the mean of the engine's unfolded cross section over ±10 ns, in numpy | 4.6 × 10⁻⁵ | 5 × 10⁻⁴ |
| burst (12 ns) + channel (20 ns) in one table against the burst's table under the engine's channel | 2.1 × 10⁻⁴ | 10⁻³ |
| burst 10 ns + water moderator (SAMMY's default Λ) + lithium glass + channel 6 ns against a numpy fold of the unfolded cross section (35 001 energies) with the function computed at each point's energy | 1.3 × 10⁻⁴ | 10⁻³ |
| the engine's interpolation between blocks at 40 energies per decade (L1 distance at the energy halfway) | 1.5 × 10⁻⁵ | 10⁻³ |

The last-but-one row includes the block interpolation, the engine's sub-point quadrature (400 points) and its
relativistic flight time against the table's b = √(2E/m).

**The NE110 table.** `SAMMY_NE110_CROSS_SECTION` is SAMMY's built-in table (17 points, 10 eV to 20 MeV, with the
density 0.0047 molecules/(mm b)), copied unchanged from SAMMY 8.2 under its open source license
(`pyazr/data/SAMMY-LICENSE.txt`, also among the wheel's licence files). With it, the times SAMMY prints for its test
`tr021` with the water moderator and the NE110 detector are reproduced to the five digits printed: at 180 keV the
total 4.7316e-3 µs and the detector 8.4167e-5 µs, at 183 keV 4.7295e-3 and 8.3482e-5 (a test). The function's shape
with NE110 has no SAMMY listing to compare with.

**Against SAMMY's numbers.** SAMMY's test case `tr021` runs its program SAMORT, which lists the total function and
its components at 180 keV over 201.578 m (5000 points), for burst 1.775 ns, channel 7.179 ns, lithium glass
(5 ns, 0.392235 /ns, 1.009) and (i) a water moderator (Λ = 0.2 mm, m = 4) or (ii) a tantalum target (a 0.2, w 0.079,
x 0.010 / 0.050 / 0.090, x₀ 0.040, α 1). The listings were read in place and are not in this repository; the
comparison script is kept outside it.

- (i) water + lithium glass: ⟨t⟩ = 8.84254 × 10⁻³ µs (SAMMY prints 8.8425E-03), source 1.70409 × 10⁻⁴ (1.7041E-04),
  detector 4.19513 × 10⁻³ (4.1951E-03). The component listings agree to 4.8 × 10⁻⁷ (water) and 6.6 × 10⁻⁸ (lithium
  glass). The total agrees to **4.3 × 10⁻⁸ of the peak, 5.6 × 10⁻⁸ relative wherever it exceeds 10⁻³ of the peak**
  (SAMMY prints 8 digits), once SAMORT's listing is read as displaced by one of its grid steps (13 ps: its weight i
  belongs to the energy of row i − 1); read as printed the difference is 2.1 × 10⁻³ of the peak. Eight densities of
  this case are pinned in the test (computed by this module).
- (ii) tantalum + lithium glass: **not confirmed.** The function of the manual (this module's default) differs from
  SAMORT's total listing by up to 9.1 × 10⁻² of the peak, and its source mean is 2.148 × 10⁻³ µs where SAMMY prints
  1.5522E-03; SAMORT's own listing of the tantalum component, which it computes from the manual's formula directly,
  agrees with this module (to the 0.7 % of its rectangle-sum normalisation). Dividing u by a (x₃ − x₁)
  (`u_height="sammy"`) gives a source mean of 1.55271 × 10⁻³ and agreement with the total listing to **1.0 × 10⁻⁷
  beyond the last breakpoint p + c + d = 13.95 ns** (842 points above 10⁻³ of the peak); below it SAMMY's listing
  differs by piecewise-constant amounts between the breakpoints (about ±0.5 and ±0.009 per µs on a peak of
  100 per µs; 5.3 × 10⁻³ of the peak at most) and starts with a jump at zero delay, which a convolution with a
  square burst cannot have. So SAMMY's convolution appears to weight the Gaussian piece by 1/(a (x₃ − x₁)) relative to its manual
  (its routine takes the Gaussian's integral divided by that argument), with a further offset in the polynomial
  terms; which of the two the fitted ORELA tantalum parameters in the literature mean is not settled here. In this
  test case a (x₃ − x₁) = 0.016; for a (x₃ − x₁) near 1 the two heights coincide.

**A finding about the engine's own channel.** The `udr` field's rectangular channel is sampled on the table's step
with both end nodes counted, so it is one step wider than asked: with the 0.2 ns spike table of
`tests/udr_low_energy` a 20 ns channel acts as 20.1 ns and differs from the exact rectangle by 9.1 × 10⁻³ on this
model (2.2 × 10⁻³ against a 20.1 ns rectangle). On a fine table (n_TOF files, the tables of this module) the effect
is the step over the channel width. Not changed here.

## 5. Open

- The tantalum target against SAMMY (above).
- A UDR table cannot carry a fitted parameter; fitting p, c, Λ or the detector constants would need the function in
  the engine (a kernel with its own parameters) or a table per trial value.
