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
