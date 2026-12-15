TRENDY DGVM emulation
=====================

This workflow emulates 20 TRENDY-v11 dynamic global vegetation models for the
historical ``S1``–``S3`` experiments (1850–2021). It compares carbon and nitrogen
stocks and fluxes for individual models and ensemble means. An additional
experiment uses CNit calibrated to CABLEPOP to explore the effect of doubling
historical warming under ``S3``.

The `TRENDY DGVM emulation notebook
<https://github.com/gangtang-au/cnit/blob/main/notebooks/CNit_example_TRENDY_DGVMs_emulation.ipynb>`_
is in the project-level ``notebooks/`` directory. It is available in a source
checkout, including when CNit is installed in editable mode.

To run the notebook locally, download ``TRENDY_best_fitting_parameters.csv``,
``TRENDY_cali_forcing.nc``, and ``TRENDY_cali_target.nc`` from the `CNit Model
Calibration and Results <https://doi.org/10.5281/zenodo.18116573>`_ and put them
in the project-level ``data/`` directory. See :doc:`../project_info/calibration-data`
for more about the archive.

.. toctree::
   :maxdepth: 1
   :titlesonly:

   TRENDY notebook <../CNit_example_TRENDY_DGVMs_emulation>
