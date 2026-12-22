CNit physics API
================

This section documents CNit's process equations, parameterizations, and
implementation classes. The topic pages provide detailed physics descriptions
alongside the corresponding API documentation.

.. toctree::
   :maxdepth: 1

   physics/landuse
   physics/effects
   physics/carbon-cycle
   physics/nitrogen-cycle
   physics/carbon-nitrogen-cycle

.. note::

   The physics API allows you to construct and run individual model components
   directly. For example, you can run a carbon cycle experiment using
   :class:`cnit.physics.carbon_cycle.CarbonCycleModel`.

   We recommend using the :doc:`model configuration <configs/model-config>` to
   construct models and the :doc:`experiment configuration <configs/experiment-config>`
   to define experiments (see the :doc:`CNit configuration API <cnit.configs>`).
   The model configuration checks parameter units and ranges, pool switches and
   method selections. The experiment configuration checks forcing units and
   verifies that each time series matches the time axis.

   If you construct physics components or call ``model.run()`` directly, ensure
   that parameters and forcings have the documented units and dimensions and
   fall within their valid ranges. Correct units are especially important
   because the solvers use numerical values without converting units. For
   example, if you set the plant carbon turnover time to ``Q(365, "day")``
   when constructing a carbon cycle model directly, the solver interprets
   the value as 365 years.
