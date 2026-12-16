CNit documentation
==================

|CI| |PyPI version| |Documentation| |PyPI Downloads|

.. |CI| image:: https://github.com/gangtang-au/cnit/actions/workflows/ci.yml/badge.svg?branch=main
   :target: https://github.com/gangtang-au/cnit/actions/workflows/ci.yml
   :alt: CI

.. |PyPI version| image:: https://img.shields.io/pypi/v/cnit
   :target: https://pypi.org/project/cnit/
   :alt: PyPI version

.. |Documentation| image:: https://img.shields.io/readthedocs/cnit/latest
   :target: https://cnit.readthedocs.io/en/latest/
   :alt: Documentation

.. |PyPI Downloads| image:: https://static.pepy.tech/personalized-badge/cnit?period=total&units=INTERNATIONAL_SYSTEM&left_color=BLACK&right_color=GREEN&left_text=downloads
   :target: https://pepy.tech/projects/cnit
   :alt: PyPI Downloads

Welcome to the documentation for **CNit** (Carbon-Nitrogen Interactions in Terrestrial
ecosystems), the coupled carbon-nitrogen cycle model for **MAGICC** (Model for the
Assessment of Greenhouse Gas Induced Climate Change).

.. image:: _static/CNit_logo.png
   :alt: CNit logo
   :height: 150px
   :align: right

CNit is a process-based terrestrial biogeochemistry model that simulates the coupled
dynamics of carbon and nitrogen cycles in terrestrial ecosystems. The model tracks carbon
and nitrogen through plant, litter, soil, and mineral pools, with explicit representation
of carbon-nitrogen feedbacks, environmental effects (CO₂ fertilization, temperature, land
use change), and nitrogen limitation on carbon uptake.

**Key features:**

* Explicit carbon-nitrogen coupling with nitrogen limitation feedbacks
* Four nitrogen pools (plant, litter, soil, mineral) and three carbon pools
* Environmental modifiers: CO₂, temperature, land use, nitrogen availability
* Separation of deforestation and afforestation for CDR scenarios
* Annual timesteps use flux-allocation and pool-turnover fractions to represent
  within-year transfers
* Evenly spaced subannual timesteps are also supported; allocation fractions apply
  within each timestep
* Computationally efficient for integrated assessment modeling

Quick navigation
----------------

**🔬 For scientists**
   Understand the model's scientific basis, processes, and when to use CNit.

   → See :doc:`CNit model overview <overview>` for the model’s scientific basis and :doc:`References <project_info/references>` for recommended publications.

   → See :doc:`CNit physics API <api/cnit.physics>` for detailed scientific process descriptions and parameterizations.

**📚 For model users**
   Install CNit and run your first simulation.

   → See :doc:`quickstart` for installation and basic usage.

   → See :doc:`CMIP6 ESM emulation <examples/cmip6-esm>`,
   :doc:`TRENDY DGVM emulation <examples/trendy-dgvm>` and :doc:`O-CN ensemble emulation <examples/ocn>` for complete workflows,
   code, and outputs.

   → See :doc:`CNit physics API <api/cnit.physics>` for detailed process equations and parameterizations.

   → See :doc:`api/cnit.configs` for model parameters and experiment inputs.

**🛠️ For developers**
   Contribute to CNit development.

   → See :doc:`api/cnit.physics` for implementation details.

   → See :doc:`contributing` for development setup and coding guidelines.

Model overview
--------------

Learn about CNit’s structure, processes, scientific basis, and intended use.

.. toctree::
   :caption: Model overview
   :maxdepth: 2

   overview

Getting started
---------------

Install CNit, then follow the basic usage guide to set up and run a simulation.

.. toctree::
   :caption: Getting started
   :maxdepth: 2

   quickstart

API reference
-------------

Look up detailed process parameterizations, model calculations, configuration
parameters, and class methods.

.. toctree::
   :caption: API reference
   :maxdepth: 2

   api/cnit.physics
   api/cnit.configs

Emulation workflows
-------------------

Explore the CMIP6, TRENDY and O-CN emulation notebooks.

.. toctree::
   :caption: Emulation workflows
   :maxdepth: 2

   examples/cmip6-esm
   examples/trendy-dgvm
   examples/ocn

Development
-----------

Read the release history and find guidance for contributing to CNit.

.. toctree::
   :caption: Development
   :maxdepth: 2

   development/changelog
   contributing


Project information
-------------------

Find maintainer contact details, licensing and citation information, and related projects.

.. toctree::
   :caption: Project information
   :maxdepth: 2

   project_info/references
   project_info/calibration-data
   project_info/license
   project_info/related-projects
   project_info/contact
