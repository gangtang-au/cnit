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
   - Litter production (cLP): Plant → Litter transfer
   - Litter decomposition (cLD): Litter → Soil transfer and respiration
   - Soil respiration (cSR): Soil organic matter decomposition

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
   - Litter production (nLP): Plant → Litter transfer
   - Litter decomposition (nLD): Litter → Soil transfer and mineralization
   - Soil respiration (nSR): Soil organic nitrogen turnover and mineralization
   - Mineral losses (nLS): Gaseous emissions and leaching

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
   comes from mineralization and external inputs. This deficit applies an exponential
   limitation effect on actual NPP.

**Carbon-driven nitrogen demand**
   Carbon uptake drives nitrogen demand through fixed C: N ratios. Higher NPP increases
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

Because mineral nitrogen has very fast turnover (days to weeks) compared to the annual
timestep, nitrogen availability is parameterized as a flux rather than a pool size. Net
mineralization is calculated from organic matter decomposition and provides an estimate
of plant-available nitrogen from internal sources.

Two-stage nitrogen solution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The nitrogen cycle is solved in two stages:

1. Organic nitrogen pools (plant, litter, soil)
2. Mineral nitrogen pool using net mineralization from stage 1

This approach reflects the coupling between organic matter decomposition and mineral
nitrogen availability.

Environmental effects
~~~~~~~~~~~~~~~~~~~~~

All process rates are modified by dimensionless effect factors:

**CO₂ effect**
   Exponential enhancement of NPP with atmospheric CO₂ concentration.

**Temperature effects**
   Temperature modifiers for NPP, respiration, decomposition, plant uptake, biological
   fixation, and mineral nitrogen losses.

**Nitrogen effects**
   Exponential limitation of carbon processes (NPP, decomposition) based on nitrogen deficit.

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

3. **First-order kinetics with environmental modifiers** - All turnover processes follow:

   .. math::

      Flux = \frac{Pool\ Size}{\tau} \times \prod Environmental\ Effects

   where τ is the baseline turnover time and environmental effects are multiplicative
   modifiers (temperature, nitrogen, land use).

4. **Constant baseline turnover times** - Turnover times (τ) are fixed parameters that do
   not vary with environmental conditions or ecosystem state. Environmental responses are
   captured through effect modifiers rather than dynamically changing turnover times.

5. **Prescribed land-use emissions** - CNit takes net or gross land-use emissions as
   inputs and derives the associated deforestation, afforestation, regrowth, and
   afforestation-decay fluxes. Direct mineral-nitrogen land-use emissions are supplied
   separately. CNit does not simulate land-cover transitions, affected areas, or
   ecosystem carbon and nitrogen densities.

6. **Fixed stoichiometric parameters** - Carbon-to-nitrogen ratios for plant uptake
   requirements (C:N ratios) are fixed parameters rather than dynamically varying with
   environmental conditions. However, through carbon-nitrogen coupling, the model allows
   for emergent variability in ecosystem C:N ratios as nitrogen availability constrains
   carbon uptake and decomposition rates vary with substrate stoichiometry.

7. **No explicit vegetation types** - All vegetation is represented as a generic "plant"
   pool without differentiation of forests, grasslands, croplands, or plant functional
   types.

8. **Implicit microbial processes** - Decomposition occurs through parameterized first-order
   turnover rates rather than explicit representation of microbial biomass, enzyme dynamics,
   or microbial community composition.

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
