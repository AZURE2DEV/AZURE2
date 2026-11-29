Gallery: tutorials
==================

The synthetic test projects T1–T3 (``tests/upgrade/T<n>``): data made from known parameters with noise, so a fit must return those parameters. Points are the data (times the data set's norm, with their errors), lines the model at the parameters stored in the project, the small panels the pulls (model − data)/error. The model line, the table of χ² and the model summary come from one pyazr session of the project as stored (``tools/make_example_figures.py``).

T1
^^

p + ¹²C → ¹³N: proton elastic scattering at three lab angles, the analysing power, the s-wave phase shift and radiative capture to two bound states (one fictitious), with external capture (E1, M1, E2). Synthetic; true parameters in ``tests/upgrade/T1/README.md``.

.. include:: gallery/T1_table.rst

.. figure:: gallery/T1.png
   :width: 95%

T2
^^

p + ¹⁵N → ¹⁶O through an apparatus: thin and thick targets with stopping and straggling, beam resolution and profile, Doppler broadening, energy-scale shifts, a natural target, a THM fold, norms with priors and a data covariance. Synthetic; ``tests/upgrade/T2/README.md``. ``T2.azr`` holds the start values of the recovery fit (hence the large χ² and the shifted resonance of ``s05_implanted``); ``T2_true.azr`` the true ones.

.. include:: gallery/T2_table.rst

.. figure:: gallery/T2.png
   :width: 95%

T3
^^

⁸Be: α + α (identical bosons), p + ⁷Li, n + ⁷Be and the β⁻ decay of ⁸Li; neutron total cross sections, a hybrid potential. Synthetic; ``tests/upgrade/T3/README.md``.

.. include:: gallery/T3_table.rst

.. figure:: gallery/T3.png
   :width: 95%

x_errors_synthetic
^^^^^^^^^^^^^^^^^^

Data with an energy uncertainty per point (synthetic: T1's ¹²C(p,γ)¹³N across the ½⁺ level, each point's beam energy
scattered by σ_E = 2 keV, 4 % noise). Without the option the fit sees scatter it cannot explain; with ``energy_error
column`` each point is weighted by the effective error √(σ_y² + V_x) (Orear, Am. J. Phys. 50, 912 (1982),
doi:10.1119/1.12972), largest where the slope is steep (grey bars of the figure).

.. list-table::
   :widths: 40 30 30

   * - project
     - calculate: χ²/N
     - fit: χ²/N (README)
   * - ``x_errors_off.azr`` (column not read)
     - 135.2/40
     - 120.6/40
   * - ``x_errors_synthetic.azr`` (x errors on)
     - 25.7/40
     - 23.2/40

.. figure:: gallery/x_errors_synthetic.png
   :width: 60%
