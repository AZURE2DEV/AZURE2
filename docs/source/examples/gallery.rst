Example gallery
===============

One short entry per project of ``examples/`` and per tutorial, grouped as the start page of the Qt program groups them
(:doc:`../getting_started/examples`): a few sentences, a table and a figure. Every number and every figure comes
from a run of the project with this build. The figures are regenerated with

.. code-block:: bash

   PYAZR_ENGINE_DIR=<build>/pyazr-out PYTHONPATH=. python3 tools/make_example_figures.py --binary <build>/src/AZURE2 [name ...]

(PNGs in ``docs/source/examples/gallery/``, with the χ² tables of the projects with published data), in the PRC
style of ``tools/prcstyle.py``. The verification and R-matrix projects are checked against their independent truth by
``tests/verification_examples/check.sh``. Each folder's ``README.md`` (or the project's own page) gives the details.

.. toctree::
   :maxdepth: 1

   gallery_tutorials
   gallery_rmatrix
   gallery_verification
   gallery_thm
   gallery_onshell
   gallery_direct
