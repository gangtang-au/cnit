CNit model overview
===================

What is CNit
------------

CNit (Carbon-Nitrogen Interactions in Terrestrial ecosystems) is a process-based
terrestrial biogeochemistry model that simulates the coupled dynamics of carbon and
nitrogen cycles. It is designed as the land component of MAGICC (Model for the Assessment
of Greenhouse Gas Induced Climate Change), providing a computationally efficient
representation of terrestrial carbon-nitrogen feedbacks for integrated assessment and
climate projection studies.

CNit answers questions about terrestrial biogeochemistry in the climate system:

- How does nitrogen availability limit carbon uptake by ecosystems?
- How do land use changes affect terrestrial carbon and nitrogen pools?
- What are the feedbacks between carbon and nitrogen cycles under climate change?
- How do CO₂ fertilization and warming interact with nitrogen limitation?
- What is the carbon sequestration potential of afforestation scenarios?

Conceptual framework
--------------------

.. image:: _static/CNit_v2.png
   :alt: CNit conceptual diagram
   :align: center
   :width: 600px

CNit represents the terrestrial biosphere as interacting carbon and nitrogen pools
connected by process-based fluxes. The model tracks both elements through their coupled
cycles, with explicit representation of nitrogen constraints on carbon uptake.

CNit supports annual and evenly spaced subannual time axes; the default examples use
annual timesteps. In the annual case, flux-allocation and pool-turnover fractions
represent transfers within the year. If a subannual time axis is used, the same fractions
apply within each model timestep.

Model structure
---------------

Carbon pools (3)
~~~~~~~~~~~~~~~~

**Plant carbon pool (CplsP)**
    Living plant biomass including leaves, wood, and roots.

**Litter carbon pool (CplsL)**
    Dead plant material undergoing decomposition.

**Soil carbon pool (CplsS)**
    Soil organic matter.

Nitrogen pools (4)
~~~~~~~~~~~~~~~~~~

**Plant nitrogen pool (NplsP)**
    Organic nitrogen in living plant biomass.

**Litter nitrogen pool (NplsL)**
    Organic nitrogen in dead plant material.

**Soil nitrogen pool (NplsS)**
    Organic nitrogen in soil organic matter.

**Mineral nitrogen pool (NplsM)**
    Inorganic nitrogen (NH₄⁺, NO₃⁻).

Key processes
-------------

Carbon processes
~~~~~~~~~~~~~~~~

**Net primary production (NPP)**
   Carbon fixation by plants through photosynthesis. Modified by:

   - CO₂ fertilization effect
   - Temperature effect
   - Nitrogen effect
   - Land use effect

**Litter production respiration (LPR)**
   Heterotrophic respiration associated with plant tissue fast turnover within one model timestep.

**Carbon turnover**
   - Litter production (cLP): Transfer from plants to litter
   - Litter decomposition (cLD): Transfer from litter to soil
   - Soil respiration (cSR): Release from soil organic matter to atmosphere

**Land use change**
   - Deforestation (cLUdfst): Carbon loss from land clearing
   - Afforestation (cLUafst): Carbon gain from reforestation
   - Regrowth (cLUrgr): Carbon uptake as vegetation returns after deforestation

Nitrogen processes
~~~~~~~~~~~~~~~~~~

**Plant nitrogen uptake (PU)**
   Transfer of mineral nitrogen from soil to plants, driven by plant demand.

**Biological nitrogen fixation (BNF)**
   Conversion of atmospheric N₂ to organic nitrogen by microorganisms.

**External inputs**
   - Atmospheric deposition (AD): Wet and dry deposition
   - Fertilizer application (FT): Anthropogenic nitrogen addition

**Nitrogen turnover**
   - Litter production (nLP): Transfer from plants to litter
   - Litter decomposition (nLD): Transfer from litter to soil
   - Soil respiration (nSR): Release of nitrogen from soil organic matter to the mineral pool
   - Mineral loss (nLS): Gaseous emissions and leaching from the mineral pool

**Land use change**
   - Organic nitrogen losses (nLUgrs): From deforestation
   - Mineral nitrogen losses (nLUmin): Direct emissions during land conversion

Carbon-nitrogen coupling
~~~~~~~~~~~~~~~~~~~~~~~~~

The key feature of CNit is bidirectional coupling between C and N cycles:

**Nitrogen limitation of carbon uptake**
   Nitrogen availability constrains NPP. The model calculates nitrogen deficit:

   .. math::

      PUdef = PUreq - PUavail

   where PUreq is based on potential NPP and stoichiometric requirements, and PUavail
   combines atmospheric deposition with estimated net mineralization.
   Fertilizer enters the mineral nitrogen pool separately. The uptake deficit
   affects actual NPP through an exponential response.

**Carbon-driven nitrogen demand**
   Carbon uptake drives nitrogen demand through a fixed N:C ratio. Higher NPP increases
   nitrogen uptake requirements and can stimulate biological nitrogen fixation.

Key model features
------------------

Time resolution and allocation fractions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CNit supports annual and evenly spaced subannual time axes; the default examples use
annual timesteps. Flux-allocation and pool-turnover fractions apply within each model
timestep, representing within-year transfers in the annual case. The supplied calibration
files are based on an annual timescale; subannual applications require calibration at the
corresponding timescale. The model represents post-deforestation regrowth and afforestation
decay over their configured timescales.

For example, if NPP is a constant 50 GtC/yr during a one-year timestep and
``frc_NPP2P = 0.6``, then 60% of the NPP flux, or 30 GtC, is allocated to the plant pool
over that year. This is the NPP contribution to the pool; other incoming and outgoing
fluxes also affect its final size.

Explicit deforestation-afforestation separation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CNit separates gross land use emissions into:

- **Deforestation (LUdfst)**: Always positive, carbon loss
- **Afforestation (LUafst)**: Always positive, carbon gain
- **Regrowth (LUrgr)**: Carbon uptake as vegetation returns after deforestation
- **Afforestation decay (LUafst_decay)**: Gradual carbon loss from afforested areas

This separation is critical for carbon dioxide removal (CDR) scenarios where afforestation
plays a major role.

Nitrogen deficit feedback
~~~~~~~~~~~~~~~~~~~~~~~~~~

CNit explicitly calculates nitrogen deficit (PUdef = PUreq - PUavail), which:

- Creates nitrogen limitation on NPP (positive deficit reduces NPP)
- Can enhance NPP when surplus exists (negative deficit)
- Drives compensatory biological nitrogen fixation
- Affects decomposition rates through C-N coupling

Flux-based nitrogen availability
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Because mineral nitrogen can be taken up and replenished on timescales of
days to weeks, much shorter than the annual timestep, CNit assesses overall
nitrogen status by comparing the nitrogen available for plant uptake with
plant nitrogen demand. CNit estimates availability as the sum of atmospheric nitrogen
deposition and a parameterized estimate of net mineralization. It estimates demand from
potential NPP (without nitrogen limitation) and the nitrogen-to-carbon
ratio required for plant growth. Demand exceeding availability indicates
a nitrogen deficit, while availability exceeding demand indicates a surplus.

Environmental effects
~~~~~~~~~~~~~~~~~~~~~

CNit uses dimensionless factors to represent how environmental conditions
affect individual processes.

**CO₂ effect**
   CNit represents the response of NPP to atmospheric CO₂ concentration
   using a logarithmic, rectangular-hyperbolic or sigmoid function.
   ``method_CO2_NPP`` selects a function or blends two adjacent functions
   in this sequence. Litter production respiration shares the same CO₂ response.

**Temperature effects**
   Temperature affects NPP, respiration, decomposition, plant nitrogen uptake,
   biological nitrogen fixation and gaseous nitrogen losses. Leaching has no
   direct temperature response.

**Nitrogen effects**
   NPP and decomposition respond exponentially to the plant nitrogen uptake
   deficit. The sensitivity of each process determines the strength and
   direction of its response.

**Land use effects**
   Modifications to process rates based on cumulative deforestation and afforestation history,
   blending equilibrium and instantaneous perspectives to capture transient dynamics.

When to use CNit
----------------

CNit is designed for:
~~~~~~~~~~~~~~~~~~~~~

✅ **Global-scale simulations** - Parameterized for global terrestrial biosphere

✅ **Century-timescale projections** - Annual timesteps in the default examples; evenly
spaced subannual time axes are also accepted

✅ **Integrated assessment modeling** - Computational efficiency enables large ensemble studies

✅ **Climate-carbon cycle feedbacks** - Explicit CO₂, temperature, and C-N coupling

✅ **Land use change scenarios** - Explicit deforestation/afforestation for CDR analysis

✅ **Carbon budget analysis** - Mass-conserving structure for carbon accounting

Use caution when:
~~~~~~~~~~~~~~~~~

⚠️ **Individual site simulations** - Not parameterized for site-specific characteristics

⚠️ **Spatial heterogeneity critical** - Pools are well-mixed, no spatial structure

⚠️ **Extreme events matter** - Fires, storms, pests not explicitly represented

⚠️ **Subannual dynamics** - CNit supports subannual time steps, but representing
subannual dynamics requires calibration at the corresponding time scale. The
calibration files provided with CNit are currently based on an annual time scale.

⚠️ **Other nutrients limit** - Only carbon and nitrogen are modeled

Model assumptions
-----------------

Key assumptions in CNit:

1. **Well-mixed pools** - No spatial heterogeneity or depth structure within pools. All
   carbon and nitrogen in each pool is assumed to be uniformly mixed at the global scale.

2. **Time resolution** - Annual timesteps are used in the default examples; evenly spaced
   subannual time axes are also accepted. Allocation fractions partition incoming fluxes
   and describe turnover transfers among pools within each timestep. Land-use emissions
   are treated as constant over their corresponding intervals.

3. **First-order kinetics with environmental modifiers** - CNit calculates
   turnover fluxes using the general equation

   .. math::

      \text{Flux} = \frac{\text{Pool size}}{\tau}
      \times \prod \text{Environmental effects}

   where :math:`\tau` is the baseline turnover time. For plant, litter and
   soil pools, the product combines temperature, nitrogen and land-use
   effect factors.

   For mineral nitrogen, CNit divides the baseline loss rate into gaseous
   losses and leaching. It applies the temperature factor only to gaseous
   losses, then adds the two components to obtain the total loss rate.

4. **Constant baseline turnover times** - Turnover times (τ) are fixed parameters that do
   not vary with environmental conditions or ecosystem state. Environmental responses are
   captured through effect modifiers rather than dynamically changing turnover times.

5. **Prescribed land-use emissions** - CNit takes net or gross land-use emissions as
   inputs and derives the associated deforestation, afforestation, regrowth, and
   afforestation-decay fluxes. Direct mineral-nitrogen land-use emissions are supplied
   separately. CNit does not simulate land-cover transitions, affected areas, or
   ecosystem carbon and nitrogen densities.

6. **Fixed stoichiometric parameters and emergent variability in pool stoichiometry** -
   The nitrogen-to-carbon (N:C) ratio used to estimate plant nitrogen demand
   (``NCratio_PUreq``) is fixed and does not vary with environmental conditions.
   Through carbon–nitrogen coupling, plant/litter/soil pool N:C ratios can vary as
   carbon and nitrogen accumulate or are lost at different rates.

7. **No explicit vegetation types** - All vegetation is represented as a generic "plant"
   pool without differentiation of forests, grasslands, croplands, or plant functional
   types.

8. **Implicit microbial processes** - Decomposition occurs through parameterized first-order
   turnover rates rather than explicit representation of microbial biomass, enzyme dynamics,
   or microbial community composition.

.. _numerical-solution:

Numerical solution
------------------

CNit solves the plant, litter and soil pools in sequence, followed by
the mineral pool for nitrogen. Each pool starts a timestep with the
amount of carbon or nitrogen remaining at the end of the previous step.

Pool equation
~~~~~~~~~~~~~

Let :math:`X` be the pool size and :math:`t` the time elapsed since the
start of a timestep of length :math:`h`. The pool changes according to

.. math::

   \frac{dX}{dt} = I_0 + mt + U - kX.

* CNit interpolates influx and outflux excluding turnover linearly.
  Their difference (influx minus outflux) changes from :math:`I_0` at
  the start of the step to :math:`I_1` at the end, with slope
  :math:`m=(I_1-I_0)/h`.
* :math:`U` is the mean influx from turnover of other pools, held
  constant during the step.
* :math:`kX` is the outgoing turnover rate. CNit averages the reciprocals
  of the effective turnover times at the start and end of the step,
  :math:`\tau_0` and :math:`\tau_1`, to obtain
  :math:`k=(1/\tau_0+1/\tau_1)/2`.

Analytical solution
~~~~~~~~~~~~~~~~~~~

For :math:`k>0`, CNit calculates the final pool size :math:`X_1` from
the initial size :math:`X_0` using

.. math::

   X_1 = X_0 e^{-kh} + (I_0+U)A + m\frac{h-A}{k},
   \qquad A=\frac{1-e^{-kh}}{k}.

The three terms give the amounts remaining from the initial pool, the
constant part of the influx and the change in influx during the step.
The coefficient :math:`A` has units of time. When :math:`k=0`, the pool
retains all incoming material.

To conserve mass between pools, CNit calculates the mean outgoing
turnover rate :math:`\overline{T}` as the mean net influx before outgoing turnover minus the change
in pool size per unit time.

.. math::

   \overline{T} = \frac{I_0+I_1}{2} + U - \frac{X_1-X_0}{h}.

Example of plant carbon turnover
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Consider a plant pool with :math:`X_0=100` GtC over one year
(:math:`h=1` yr). Assume there are no losses other than plant turnover.
NPP allocated to plants increases from :math:`I_0=10` to
:math:`I_1=20` GtC/yr, so :math:`m=10` GtC/yr². Plants receive no
turnover from other pools (:math:`U=0`). The effective turnover time
is 10 years at both endpoints, so :math:`k=0.1` yr⁻¹.

The pool equation is therefore :math:`dX/dt=10+10t-0.1X`. Substituting
:math:`A=(1-e^{-0.1})/0.1\approx 0.951626` yr into the analytical solution gives

.. math::

   X_1 = 100 e^{-0.1} + (10+0)A + 10\frac{1-A}{0.1}
       \approx 90.48 + 9.52 + 4.84 = 104.84\ \mathrm{GtC}.

Because the influx increases linearly from 10 to 20 GtC/yr, its annual
mean is :math:`(10+20)/2=15` GtC/yr. Over one year, 15 GtC enters the
plant pool. The pool grows by only :math:`104.84-100=4.84` GtC, so
10.16 GtC leaves through litter production. The mean turnover rate is

.. math::

   \overline{T} = \frac{10+20}{2} + 0 - \frac{104.84-100}{1}
                = 10.16\ \mathrm{GtC/yr}.

CNit uses this mean rate to calculate the influx to the litter pool and
any direct transfer to the soil pool. Together, these pools receive
exactly the 10.16 GtC released by plants over the year, conserving carbon
across the three pools.

For this one-year step, the carbon cycle result stores the mean rate
of 10.16 GtC/yr in ``c_turnover_interval_mean["CflxLP"][0]``.
With :math:`n` timestamps, each active pool has :math:`n-1` interval means
in ``c_turnover_interval_mean`` or ``n_turnover_interval_mean``.

CNit reports instantaneous litter production (``CflxLP``) on the same
time grid as the pool sizes. At each timestamp, CNit divides the plant
pool size by the effective turnover time at that timestamp. At year end, the instantaneous rate is
:math:`X_1/\tau_1 = 104.84/10 \approx 10.48` GtC/yr. It exceeds the
annual mean because the plant pool grew during the year while its
turnover time remained constant.

Next steps
----------

**Understand the science:**
   See the API documentation at :doc:`api/cnit.physics` for detailed equations and scientific
   descriptions in the docstrings. For complete theoretical background and validation,
   see the publications on the :doc:`References <project_info/references>` page.

**Start using CNit:**
   Continue to :doc:`quickstart` to install CNit and run your first simulation.

**Browse examples:**
   See :doc:`CMIP6 ESM emulation <examples/cmip6-esm>`,
   :doc:`TRENDY DGVM emulation <examples/trendy-dgvm>` and :doc:`O-CN ensemble emulation <examples/ocn>` for common use cases and
   analysis workflows.

Further reading
---------------

See the :doc:`References <project_info/references>` page for publications describing CNit
and its applications.
