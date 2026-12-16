O-CN ensemble emulation
=======================

The `O-CN ensemble of Meyerholt et al. (2020) <https://doi.org/10.1111/gcb.15114>`_
combines two representations of carbon-to-nitrogen ratios, five of biological
nitrogen fixation and three of nitrogen losses. The notebook uses a separate
CNit parameter set for each of the 30 combinations.

Four coupled experiments and three carbon-only experiments cover 1850–2099.
Paired simulations under RCP2.6 and RCP8.5 show how nitrogen cycling affects
the terrestrial carbon cycle, including net primary production, total land
carbon storage and net biome production.

The `O-CN ensemble emulation notebook
<https://github.com/gangtang-au/cnit/blob/main/notebooks/CNit_example_OCN_emulation.ipynb>`_
is in the project-level ``notebooks/`` directory. It is available in a source
checkout, including when CNit is installed in editable mode.

To run the notebook locally, download ``OCN_best_fitting_parameters.csv``,
``OCN_cali_forcing.nc``, and ``OCN_cali_target.nc`` from the `CNit Model
Calibration and Results <https://doi.org/10.5281/zenodo.18116573>`_ and put them
in the project-level ``data/`` directory.

.. toctree::
   :maxdepth: 1
   :titlesonly:

   O-CN notebook <../CNit_example_OCN_emulation>
