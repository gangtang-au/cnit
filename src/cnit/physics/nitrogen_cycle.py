"""
MAGICC terrestrial nitrogen cycle model implementation

This module provides the implementation of the nitrogen cycle component of MAGICC's
coupled carbon-nitrogen cycle model (CNit). It simulates the dynamics of terrestrial
nitrogen pools and their interactions with carbon cycling, climate change, atmospheric
deposition, fertilizer application, and land use change.

**Nitrogen cycle components:**

- :class:`NitrogenPUBNFCalculator`: Calculates plant nitrogen uptake (PU) and biological
  nitrogen fixation (BNF) fluxes with environmental modifiers and nitrogen deficit feedbacks
- :class:`NitrogenTurnoverCalculator`: Computes nitrogen turnover fluxes (litter production,
  litter decomposition, soil respiration, mineral losses) based on pool sizes and turnover times
- :class:`NitrogenCycleCalculator`: Handles nitrogen mass balance and flux partitioning among
  plant, litter, soil, and mineral pools using empirical allocation fractions
- :class:`NitrogenCycleModel`: Advances the four nitrogen pools analytically over each interval
- :class:`NitrogenCycleModelResult`: Stores and processes nitrogen cycle simulation results

**Key model features:**

1. **Four-pool structure**: The model tracks nitrogen in plant, litter, soil organic matter,
   and mineral (plant-available inorganic) pools, representing both organic and inorganic
   nitrogen reservoirs.

2. **Two-stage solution**: The nitrogen cycle is solved in two sequential stages:

   - Stage 1: Organic nitrogen pools (plant, litter, soil)
   - Stage 2: Mineral nitrogen pool using net mineralization from Stage 1

   This approach reflects the coupling between organic matter decomposition and mineral
   nitrogen availability.

3. **Nitrogen deficit feedback**: A key feature is the explicit calculation of nitrogen
   deficit for plant uptake:

   .. math::

       PUdef = PUreq - PUavail

   where nitrogen requirement (PUreq) is based on NPP and stoichiometric N: C ratios, and
   nitrogen availability (PUavail) comes from mineralization and external inputs. This
   deficit drives compensatory responses in plant uptake efficiency and biological fixation.

4. **Mineralization**: The mineral pool receives the mean nitrogen released
   by litter and soil over each interval. Reported mineralization uses the
   instantaneous turnover rates at the output timestamps.

5. **Allocation fractions with cascading**: Empirical allocation fractions represent
   nitrogen transfers through multiple pools within each model timestep. Annual timesteps
   are used in the default examples; evenly spaced subannual time axes are also supported.

6. **Environmental modifiers**: All process rates are modified by dimensionless effect factors
   representing:

   - Temperature effects on turnover and mineralization
   - Nitrogen availability effects (carbon-nitrogen coupling)
   - Land use change effects on turnover rates

   (see :mod:`effect_factor_calculators`)

7. **Multiple nitrogen inputs**: The model includes both natural and anthropogenic nitrogen
   inputs:

   - Biological nitrogen fixation (BNF): Natural N₂ fixation by microorganisms
   - Atmospheric deposition (AD): Wet and dry deposition from atmospheric sources
   - Fertilizer application (FT): Direct anthropogenic nitrogen addition

8. **Nitrogen losses**: The model represents nitrogen losses through:

   - Gaseous emissions: Denitrification (N₂, N₂O, NO) and ammonia volatilization
   - Leaching: Nitrate leaching and dissolved organic nitrogen export
   - Land use change: Direct losses during deforestation and land conversion

**Model structure:**

The nitrogen cycle includes four terrestrial pools:

- **Plant pool (NplsP)**: Nitrogen in living plant biomass (structural and storage compounds)
- **Litter pool (NplsL)**: Nitrogen in dead plant material undergoing decomposition
- **Soil pool (NplsS)**: Nitrogen in soil organic matter (proteins, amino acids, humus)
- **Mineral pool (NplsM)**: Plant-available inorganic nitrogen (primarily NH₄⁺ and NO₃⁻)

Key processes:

- **External inputs**: Biological nitrogen fixation (BNF), atmospheric deposition (AD),
  fertilizer application (FT)
- **Plant uptake (PU)**: Transfer from mineral to organic pools
- **Organic matter turnover**: Litter production (nLP), litter decomposition (nLD),
  soil respiration/turnover (nSR)
- **Mineralization**: Release of plant-available nitrogen from organic matter decomposition
  (NetMIN = nLD2M + nSR)
- **Nitrogen losses**: Gaseous emissions and leaching from mineral pool (nLS)
- **Land use emissions**: Nitrogen lost from organic pools (nLUgrs) and mineral pool (nLUmin)
  during land conversion
"""

from typing import Dict
from attrs import define, field
import numpy as np
import xarray as xr
import pint

from ..utils.units import check_units, Q
from ..utils.maths import calculate_allocation, solve_linear_pool
from ..utils.data_utils import make_dataset_from_var_dict
from ..utils.switches import check_binary_switches


@define
class NitrogenPUBNFCalculator:
    """Calculator for nitrogen plant uptake and biological nitrogen fixation.

    This class computes nitrogen fluxes in the terrestrial biosphere, including:
    - Plant uptake (PU)
    - Biological nitrogen fixation (BNF)

    The calculator accounts for multiple environmental controls including temperature,
    carbon cycle dynamics, nitrogen availability, nitrogen deposition,
    and anthropogenic inputs (fertilization). A key feature is the plant uptake deficit feedback, where
    insufficient nitrogen availability for plant uptake (positive deficit) can stimulate
    compensatory responses in both uptake efficiency and biological fixation.
    """

    PU0: pint.Quantity = field(
        default=Q(0.5, "GtN/yr"),
        validator=check_units("GtN/yr"),
    )
    """Base plant uptake rate under reference conditions, before environmental
    effects [GtN/yr].
    """

    BNF0: pint.Quantity = field(
        default=Q(0.1, "GtN/yr"),
        validator=check_units("GtN/yr"),
    )
    """Base biological nitrogen fixation rate under reference conditions, before
    environmental effects [GtN/yr].
    """

    # Stoichiometric Ratios
    NCratio_PUreq: pint.Quantity = field(
        default=Q(0.02, "GtN/GtC"),
        validator=check_units("GtN/GtC"),
    )
    """Required nitrogen-to-carbon ratio for plant uptake [GtN/GtC]. Stoichiometric
    ratio determining nitrogen demand based on carbon uptake. This represents the
    N:C ratio needed to support new plant biomass production.
    """

    NetMIN0: pint.Quantity = field(
        default=Q(0.5, "GtN/yr"),
        validator=check_units("GtN/yr"),
    )
    """Initial net mineralization rate under reference conditions [GtN/yr].
    Net mineralization is the balance between nitrogen release from organic matter
    decomposition (mineralization) and nitrogen uptake by microbes (immobilization).
    This flux is temperature-sensitive.
    """

    sns_NetMIN2dT: pint.Quantity = field(
        default=Q(0, "1/K"),
        validator=check_units("1/K"),
    )
    """Temperature sensitivity of net mineralization [1/K]. Controls how strongly
    mineralization responds to temperature changes. Higher values indicate stronger
    temperature effect on mineralization rates. Positive values indicate increased
    mineralization with warming.
    """

    NetMINlt0: pint.Quantity = field(
        default=Q(0.5, "GtN/yr"),
        validator=check_units("GtN/yr"),
    )
    """Long-term net mineralization rate under reference conditions [GtN/yr].
    This component is sensitive to nitrogen deposition and changes in net primary
    productivity, representing slower-turnover mineral nitrogen pools.
    """

    sns_NetMINlt2AD: pint.Quantity = field(
        default=Q(0, "yr/GtN"),
        validator=check_units("yr/GtN"),
    )
    """Sensitivity of long-term net mineralization to nitrogen deposition [yr/GtN].
    Controls how strongly the long-term mineralization rate responds to the
    atmospheric nitrogen deposition rate. This represents priming effects where
    added nitrogen can stimulate or suppress organic matter decomposition.
    """

    def calculate(
        self,
        eff_dT_PU: pint.Quantity,
        eff_C_PU: pint.Quantity,
        eff_N_PU: pint.Quantity,
        eff_dT_BNF: pint.Quantity,
        eff_C_BNF: pint.Quantity,
        eff_N_BNF: pint.Quantity,
    ) -> Dict[str, pint.Quantity]:
        """
        Calculate nitrogen fluxes for plant uptake (PU) and biological nitrogen fixation (BNF).

        Parameters
        ----------
        eff_dT_PU
            Temperature effect on plant uptake [dimensionless]. Values > 1 indicate
            enhanced uptake with warming, < 1 indicate reduced uptake.
        eff_C_PU
            Carbon cycle effect on plant uptake [dimensionless]. Represents how
            changes in NPP affect nitrogen uptake capacity. This is a sigmoid function
            of relative NPP change (see ``calculate_eff_C_PUBNF``), where increased
            NPP enhances the ability to take up nitrogen up to a maximum value.
        eff_N_PU
            Nitrogen cycle effect on plant uptake [dimensionless]. Represents
            the response of plant nitrogen uptake to nitrogen limitation. This is
            an exponential function of nitrogen deficit (see ``calculate_eff_N_PUBNF``),
            where positive deficit (N limitation) can enhance uptake efficiency through
            mechanisms like increased root allocation, upregulation of N transporters,
            or mycorrhizal associations. With positive sensitivity (``sns_PU2PUdef > 0``),
            values > 1 indicate enhanced uptake under N limitation.
        eff_dT_BNF
            Temperature effect on biological nitrogen fixation [dimensionless].
            Values > 1 indicate enhanced fixation with warming.
        eff_C_BNF
            Carbon cycle effect on biological nitrogen fixation [dimensionless].
            Represents how changes in NPP affect BNF rates. BNF is energetically
            costly and requires carbon from photosynthesis. This is a sigmoid function
            of relative NPP change (see ``calculate_eff_C_PUBNF``), where increased
            NPP provides more carbon energy to support fixation up to a maximum value.
        eff_N_BNF
            Nitrogen cycle effect on biological nitrogen fixation [dimensionless].
            Represents the response of BNF to nitrogen limitation. This is an
            exponential function of nitrogen deficit (see ``calculate_eff_N_PUBNF``).
            With positive sensitivity (``sns_BNF2PUdef > 0``), N limitation (positive
            deficit) stimulates BNF as it becomes favorable to invest energy in fixation
            when soil N is scarce. With negative sensitivity, high N availability
            (negative deficit) can down-regulate fixation since it is energetically
            expensive and unnecessary when soil N is abundant.

        Returns
        -------
            Dictionary with keys:

            - NflxPU: Plant uptake nitrogen flux [GtN/yr]
            - NflxBNF: Biological nitrogen fixation flux [GtN/yr]

        Notes
        -----
        The following formulas are used:

        .. math::

            PU = PU_0 \\times \\epsilon_{T(PU)} \\times \\epsilon_{C(PU)} \\times \\epsilon_{N(PU)}

            BNF = BNF_0 \\times \\epsilon_{T(BNF)} \\times \\epsilon_{C(BNF)} \\times \\epsilon_{N(BNF)}

        where:

        - :math:`PU_0` is the initial plant uptake rate
        - :math:`BNF_0` is the initial biological nitrogen fixation rate
        - :math:`\\epsilon_{T}` represents temperature effects
        - :math:`\\epsilon_{C}` represents carbon cycle effects (NPP-driven enhancement via sigmoid response)
        - :math:`\\epsilon_{N}` represents nitrogen deficit effects (exponential response to N limitation)

        The carbon effects (:math:`\\epsilon_{C(PU)}` and :math:`\\epsilon_{C(BNF)}`)
        are computed as sigmoid functions of relative NPP change, ensuring smooth
        transitions from reference conditions and saturation at high productivity levels.

        The nitrogen effects (:math:`\\epsilon_{N(PU)}` and :math:`\\epsilon_{N(BNF)}`)
        are exponential functions of the plant uptake deficit, representing compensatory
        responses when nitrogen availability for plant uptake is insufficient. When the
        deficit is positive (required > available for PU), these effects can enhance
        nitrogen acquisition, creating negative feedbacks that help maintain plant
        nitrogen supply.
        """

        return {
            "NflxPU": self.PU0 * eff_dT_PU * eff_C_PU * eff_N_PU,
            "NflxBNF": self.BNF0 * eff_dT_BNF * eff_C_BNF * eff_N_BNF,
        }

    def calculate_NflxPU_req_avail_def(
        self,
        CflxNPP: pint.Quantity,
        CflxNPP0: pint.Quantity,
        NflxAD: pint.Quantity,
        NflxFT: pint.Quantity,
        dT: pint.Quantity,
    ) -> Dict[str, pint.Quantity]:
        """
        Calculate required, available, and deficit nitrogen for plant uptake.

        This method diagnoses the nitrogen budget specifically for plant uptake by
        comparing the nitrogen required for plant uptake (based on stoichiometric
        requirements for NPP) with the nitrogen available for plant uptake (from
        mineralization and external inputs). The plant uptake deficit determines
        whether plants have sufficient nitrogen to support their carbon uptake and
        is used to calculate feedback effects on various carbon-nitrogen processes.

        The calculation uses potential NPP (NPP without nitrogen limitation) to
        determine nitrogen requirement, ensuring that the deficit calculation is
        independent of the current nitrogen limitation state. This allows for
        proper feedback dynamics in carbon-nitrogen coupling.

        Parameters
        ----------
        CflxNPP
            Net primary production carbon flux [GtC/yr]. This should be potential
            NPP (NPPpot) calculated with no nitrogen limitation effect (ε_N(NPP) = 1)
            to properly determine nitrogen requirement independent of current limitation.
        CflxNPP0
            Initial/reference net primary production carbon flux [GtC/yr]. Used
            to normalize NPP changes for long-term mineralization calculation.
        NflxAD
            Nitrogen deposition flux [GtN/yr]. Atmospheric nitrogen deposition
            from anthropogenic and natural sources. All deposition is assumed to be
            immediately available for plant uptake.
        NflxFT
            Nitrogen fertilizer flux [GtN/yr]. Direct fertilizer application
            (currently not used in calculation but included for future extension).
        dT
            Temperature change relative to reference [K]. Used to calculate
            temperature-dependent mineralization.

        Returns
        -------
            Dictionary with keys:

            - NflxPUreq: Required nitrogen for plant uptake [GtN/yr]
            - NflxPUavail: Total available nitrogen for plant uptake [GtN/yr]
            - NflxPUavail_netMIN: Available nitrogen from net mineralization [GtN/yr]
            - NflxPUdef: Nitrogen deficit (positive means demand exceeds supply) [GtN/yr]

        Notes
        -----
        The following formulas are used:

        **Nitrogen required for plant uptake:**

        .. math::

            PUreq = NPPpot \\times NCratio

        where :math:`NPPpot` is the potential NPP (calculated without nitrogen
        limitation) and :math:`NCratio` is the required nitrogen-to-carbon ratio
        (``NCratio_PUreq``). This reflects the requirement for plants to maintain
        specific carbon-to-nitrogen stoichiometry during carbon assimilation.

        **Nitrogen available for plant uptake:**

        Nitrogen availability comes from two sources:  atmospheric deposition and
        net mineralization. The net mineralization available for plant uptake
        (NetMIN) is separated into two components:

        .. math::

            PUavail = AD + NetMIN0 \\times e^{dT \\times s_{netmin2dT}} +
            NetMINlt_0 \\times e^{AD \\times s_{netmin2AD}} \\times
            \\frac{NPPpot}{NPP0}

        where:

        - :math:`AD` is atmospheric nitrogen deposition (assumed immediately available)
        - :math:`NetMIN0` is the baseline short-term net mineralization rate
        - :math:`s_(netmin2dT)` is the temperature sensitivity (``sns_NetMIN2dT``)
        - :math:`dT` is the temperature change
        - :math:`NetMINlt0` is the baseline long-term net mineralization rate
        - :math:`s_{netmin2AD}` is the sensitivity to nitrogen deposition (``sns_NetMINlt2AD``)

        **Components of net mineralization:**

        1. **Short-term component** (:math:`NetMIN_0 \\times e^{dT \\times sns_T}`):
           Represents the portion of current net mineralization available for plant
           uptake from fast-turnover organic matter pools. Temperature-dependent
           because decomposition rates increase with warming.

        2. **Long-term component** (:math:`NetMINlt0 \\times e^{AD \\times s_{netmin2AD}}
           \\times \\frac{NPPpot}{NPP0}`): Represents nitrogen that accumulates in
           the mineral nitrogen pool (from the long-term past) and becomes available
           for plant uptake in the current timestep. Scaled by:

           - :math:`NPPpot/NPP0` ratio: Higher NPP produces more organic matter
             substrate for decomposition/mineralization, controlling the baseline
             rate for long-term net mineralization
           - Exponential response to AD: Incorporates that net mineralization
             (mineralization - immobilization) is nitrogen-demanding, with deposition
             affecting the balance through priming effects (Cheng et al., 2019)

        **Plant uptake deficit:**

        .. math::

            PUdef = PUreq - PUavail

        The plant uptake deficit represents the balance between nitrogen required
        and nitrogen available specifically for the plant uptake process:

        - When :math:`PUdef > 0`: Nitrogen required exceeds availability, indicating
          nitrogen limitation on plant growth
        - When :math:`PUdef < 0`: Nitrogen available exceeds requirement, indicating
          nitrogen surplus

        This deficit is a key diagnostic variable used in nitrogen effect calculation
        to determine compensatory responses in various carbon-nitrogen processes (see
        methods in ``EffectCarbonNitrogenCouplingCalculator``). The nitrogen effect
        on NPP follows an exponential response. Multiply potential NPP by
        :math:`\\epsilon_{N(NPP)} = e^{-s_{NPP2PUdef} \\times PUdef}` to obtain actual NPP.

        This formulation does not explicitly represent the full ecosystem mineral
        nitrogen budget, which would include additional fluxes such as microbial
        immobilization, denitrification, and leaching. Net mineralization implicitly
        accounts for the balance between gross mineralization and microbial immobilization,
        while other nitrogen losses are not directly modeled in this simplified framework.

        **Methodological rationale for the flux-based approximation:**

        The parameterization of PUavail effectively approximates mineral nitrogen
        availability for plant uptake without explicitly relying on the current
        mineral nitrogen pool size. This flux-based approximation represents nitrogen
        deficit from mineral supply and demand without explicitly modeling short-term
        mineral nitrogen pool dynamics.

        In complex carbon-nitrogen models, nitrogen availability is typically based on
        the current mineral nitrogen pool size (mass unit), and nitrogen requirement is
        computed from integrated fluxes in a given timestep (mass unit) (Thornton et al.,
        2007; Wiltshire et al., 2021; Zaehle et al., 2014). Competition from microbial
        immobilization is also considered in some complex models. However, in a model
        when integrated over annual or longer intervals, such a pool-based system can be
        unstable: the mineral nitrogen pool size is orders of magnitude smaller than
        annual nitrogen demand because its turnover time is substantially shorter than a
        year. CNit may use subannual integration intervals, but does not resolve these
        short-term mineral-pool fluctuations.

        While the full ecosystem mineral nitrogen budget is usually balanced over long
        timescales (annual in CNit), short-term imbalances are the key that
        determines nutrient limitation on processes. To represent this effect, we
        transform the mineral nitrogen availability from a pool size basis to a flux
        basis by estimating the net mineralization fluxes that would be available for
        plant uptake over a year. This flux-based approach allows us to compare nitrogen
        supply and demand on comparable annual timescales, capturing the essential
        dynamics of nitrogen limitation without explicitly modeling the rapid turnover
        of mineral nitrogen pools.
        """
        # Calculate required nitrogen
        NflxPUreq = CflxNPP * self.NCratio_PUreq

        # Calculate available nitrogen from net mineralization
        NflxPUavail_netMIN = self.NetMIN0 * np.exp(
            dT * self.sns_NetMIN2dT
        ) + self.NetMINlt0 * np.exp(NflxAD * self.sns_NetMINlt2AD) * (
            CflxNPP / CflxNPP0
        )

        # Calculate total available nitrogen
        NflxPUavail = NflxPUavail_netMIN + NflxAD

        return {
            "NflxPUreq": NflxPUreq,
            "NflxPUavail": NflxPUavail,
            "NflxPUavail_netMIN": NflxPUavail_netMIN,
            "NflxPUdef": NflxPUreq - NflxPUavail,
        }


@define
class NitrogenTurnoverCalculator:
    """Calculator for nitrogen turnover processes in terrestrial pools.

    This calculator determines nitrogen fluxes between different pools in the
    terrestrial nitrogen cycle based on pool sizes, turnover times, and
    environmental effects. The turnover processes include:

    - Plant nitrogen turnover (nLP): Transfer from plant to litter pool
    - Litter nitrogen decomposition (nLD): Transfer from litter to soil pool
    - Soil nitrogen turnover (nSR): Release from soil organic matter
    - Mineral nitrogen loss (nLS): Gaseous and leaching losses from mineral pool

    Each flux is controlled by pool size, baseline turnover time, and environmental
    effects including temperature, nitrogen availability, and land use change.
    """

    # Pool turnover times
    tau_NplsP: pint.Quantity = field(
        default=Q(10, "yr"),
        validator=check_units("yr"),
    )
    """Plant nitrogen pool turnover time under reference conditions [yr].

    Determines the baseline rate at which nitrogen is transferred from plant
    biomass to litter through senescence and mortality.
    """

    tau_NplsL: pint.Quantity = field(
        default=Q(1, "yr"),
        validator=check_units("yr"),
    )
    """Litter nitrogen pool turnover time under reference conditions [yr].

    Determines the baseline rate at which nitrogen is released from litter
    and transferred to soil organic matter through decomposition.
    """

    tau_NplsS: pint.Quantity = field(
        default=Q(100, "yr"),
        validator=check_units("yr"),
    )
    """Soil nitrogen pool turnover time under reference conditions [yr].

    Determines the baseline rate at which nitrogen is released from soil
    organic matter through decomposition and mineralization processes.
    """

    tau_NplsM: pint.Quantity = field(
        default=Q(1, "yr"),
        validator=check_units("yr"),
    )
    """Mineral nitrogen pool turnover time under reference conditions [yr].

    Determines the baseline rate at which mineral nitrogen is lost from the
    system through gaseous emissions (denitrification, volatilization) and
    leaching.
    """

    # Fractionation parameters
    frc_nLSgas: pint.Quantity = field(
        default=Q(1, "1"),
        validator=check_units("1"),
    )
    """Fraction of mineral nitrogen loss occurring as gaseous loss [dimensionless].
    Partitions total mineral nitrogen loss between gaseous pathways (denitrification,
    volatilization) and leaching. Values range from 0 (all leaching) to 1 (all
    gaseous).
    Only gaseous losses are temperature-sensitive in this formulation.
    """

    def calculate_nLPLDSR(
        self,
        NplsP: pint.Quantity,
        NplsL: pint.Quantity,
        NplsS: pint.Quantity,
        eff_dT_nLP: pint.Quantity,
        eff_dT_nLD: pint.Quantity,
        eff_dT_nSR: pint.Quantity,
        eff_N_nLP: pint.Quantity,
        eff_N_nLD: pint.Quantity,
        eff_N_nSR: pint.Quantity,
        eff_LU_nLP: pint.Quantity,
        eff_LU_nLD: pint.Quantity,
        eff_LU_nSR: pint.Quantity,
    ) -> Dict[str, pint.Quantity]:
        """
        Calculate nitrogen turnover fluxes from plant, litter, and soil nitrogen
        pools based on pool sizes, turnover times, and environmental effect factors.

        Parameters
        ----------
        NplsP
            Plant nitrogen pool size [GtN]. Total nitrogen contained in living
            plant biomass.
        NplsL
            Litter nitrogen pool size [GtN]. Total nitrogen contained in dead
            plant material (litter).
        NplsS
            Soil nitrogen pool size [GtN]. Total nitrogen contained in soil
            organic matter.
        eff_dT_nLP
            Temperature effect on litter production nitrogen turnover [dimensionless].
        eff_dT_nLD
            Temperature effect on litter decomposition nitrogen turnover [dimensionless].
        eff_dT_nSR
            Temperature effect on soil nitrogen turnover [dimensionless].
        eff_N_nLP
            Carbon-nitrogen coupling effect on plant-to-litter turnover [dimensionless].
        eff_N_nLD
            Carbon-nitrogen coupling effect on litter decomposition [dimensionless].
        eff_N_nSR
            Carbon-nitrogen coupling effect on soil nitrogen turnover [dimensionless].
        eff_LU_nLP
            Land use effect on litter production nitrogen turnover [dimensionless].
        eff_LU_nLD
            Land use effect on litter decomposition nitrogen turnover [dimensionless].
        eff_LU_nSR
            Land use effect on soil respiration nitrogen turnover [dimensionless].

        Returns
        -------
            Dictionary with keys:

            - NflxLP: Nitrogen flux from litter production [GtN/yr]
            - NflxLD: Nitrogen flux from litter decomposition [GtN/yr]
            - NflxSR: Nitrogen flux from soil respiration [GtN/yr]

        Notes
        -----
        The following formulas are used:

        .. math::

            nLP = \\frac{N_P}{\\tau_{N_P}} \\times \\epsilon_{T(nLP)} \\times
            \\epsilon_{N(nLP)} \\times \\epsilon_{LU(nLP)}

            nLD = \\frac{N_L}{\\tau_{N_L}} \\times \\epsilon_{T(nLD)} \\times
            \\epsilon_{N(nLD)} \\times \\epsilon_{LU(nLD)}

            nSR = \\frac{N_S}{\\tau_{N_S}} \\times \\epsilon_{T(nSR)} \\times
            \\epsilon_{N(nSR)} \\times \\epsilon_{LU(nSR)}

        where:

        - :math:`N_P`, :math:`N_L`, :math:`N_S` are the plant, litter, and soil
          nitrogen pool sizes
        - :math:`\\tau_{N_P}`, :math:`\\tau_{N_L}`, :math:`\\tau_{N_S}` are the
          respective turnover times
        - :math:`\\epsilon_{T}` represents temperature effects
        - :math:`\\epsilon_{N}` represents carbon-nitrogen coupling effects
        - :math:`\\epsilon_{LU}` represents land use effects

        Each flux is calculated using first-order kinetics where the turnover rate
        equals pool size divided by turnover time, modified by environmental effects.
        This formulation assumes that turnover processes follow exponential decay
        dynamics at baseline conditions, with multiplicative effects from environmental
        factors.
        """
        result = self.calculate_nLPLDSR_numeric(
            NplsP_GtN=NplsP.to("GtN").m,
            NplsL_GtN=NplsL.to("GtN").m,
            NplsS_GtN=NplsS.to("GtN").m,
            tau_NplsP_yr=self.tau_NplsP.to("yr").m,
            tau_NplsL_yr=self.tau_NplsL.to("yr").m,
            tau_NplsS_yr=self.tau_NplsS.to("yr").m,
            eff_dT_nLP=eff_dT_nLP.to("1").m,
            eff_dT_nLD=eff_dT_nLD.to("1").m,
            eff_dT_nSR=eff_dT_nSR.to("1").m,
            eff_N_nLP=eff_N_nLP.to("1").m,
            eff_N_nLD=eff_N_nLD.to("1").m,
            eff_N_nSR=eff_N_nSR.to("1").m,
            eff_LU_nLP=eff_LU_nLP.to("1").m,
            eff_LU_nLD=eff_LU_nLD.to("1").m,
            eff_LU_nSR=eff_LU_nSR.to("1").m,
        )
        return {key: Q(v, "GtN/yr") for key, v in result.items()}

    def calculate_nLPLDSR_numeric(
        self,
        NplsP_GtN: float,
        NplsL_GtN: float,
        NplsS_GtN: float,
        tau_NplsP_yr: float,
        tau_NplsL_yr: float,
        tau_NplsS_yr: float,
        eff_dT_nLP: float,
        eff_dT_nLD: float,
        eff_dT_nSR: float,
        eff_N_nLP: float,
        eff_N_nLD: float,
        eff_N_nSR: float,
        eff_LU_nLP: float,
        eff_LU_nLD: float,
        eff_LU_nSR: float,
    ) -> Dict[str, float]:
        """Compute turnover fluxes for scalar or array inputs without Pint.

        Use GtN for stocks, years for turnover times and GtN/yr for fluxes.
        Effects and allocation fractions are dimensionless.
        """
        return {
            "NflxLP": NplsP_GtN / tau_NplsP_yr * eff_dT_nLP * eff_N_nLP * eff_LU_nLP,
            "NflxLD": NplsL_GtN / tau_NplsL_yr * eff_dT_nLD * eff_N_nLD * eff_LU_nLD,
            "NflxSR": NplsS_GtN / tau_NplsS_yr * eff_dT_nSR * eff_N_nSR * eff_LU_nSR,
        }

    def calculate_nLS(
        self,
        NplsM: pint.Quantity,
        eff_dT_nLSgas: pint.Quantity,
    ) -> Dict[str, pint.Quantity]:
        """
        Calculate nitrogen loss flux from the mineral nitrogen pool.

        This method calculates total nitrogen loss from the mineral pool through
        two pathways: gaseous losses (denitrification and volatilization) and
        leaching. Only gaseous losses are assumed to be temperature-sensitive.

        Parameters
        ----------
        NplsM
            Mineral nitrogen pool size [GtN]. Total plant-available mineral
            nitrogen in the soil.
        eff_dT_nLSgas
            Temperature effect on gaseous nitrogen loss from mineral pool [dimensionless].
            Values > 1 indicate enhanced gaseous losses with warming. Only affects
            the gaseous component of total losses.

        Returns
        -------
            Dictionary with keys:

            - NflxLS: Total nitrogen loss from mineral pool [GtN/yr]

        Notes
        -----
        The following formula is used:

        .. math::

            nLS = \\frac{N_M}{\\tau_{N_M}} \\times \\left( f_{gas} \\times
            \\epsilon_{T(nLSgas)} + (1 - f_{gas}) \\right)

        where:

        - :math:`N_M` is the mineral nitrogen pool size
        - :math:`\\tau_{N_M}` is the mineral nitrogen pool turnover time
        - :math:`f_{gas}` is the fraction of losses occurring as gaseous emissions
          (``frc_nLSgas``)
        - :math:`\\epsilon_{T(nLSgas)}` is the temperature effect on gaseous losses
        - :math:`(1 - f_{gas})` represents the leaching fraction, which is assumed
          temperature-insensitive

        The total loss is partitioned between:

        1. **Gaseous losses** (:math:`f_{gas}` fraction): Temperature-sensitive
           losses through denitrification (conversion to N₂, N₂O, NO) and ammonia
           volatilization. These processes are enhanced by warming.

        2. **Leaching losses** (:math:`1 - f_{gas}` fraction): Temperature-insensitive
           losses through nitrate leaching and dissolved organic nitrogen export.
           These are primarily controlled by hydrology rather than temperature.

        This formulation uses first-order kinetics for baseline losses with differential
        temperature sensitivity for the two loss pathways, reflecting their different
        controlling mechanisms.
        """
        return {
            "NflxLS": (
                NplsM
                / self.tau_NplsM
                * (self.frc_nLSgas * eff_dT_nLSgas + (1 - self.frc_nLSgas))
            ),
        }


@define
class NitrogenCycleCalculator:
    """Calculator for terrestrial nitrogen cycle dynamics.

    This class handles the complete nitrogen cycle by tracking nitrogen transfers
    between pools and calculating pool dynamics. The nitrogen cycle includes four
    main pools:

    - Plant nitrogen pool (NplsP): Nitrogen in living plant biomass
    - Litter nitrogen pool (NplsL): Nitrogen in dead plant material
    - Soil nitrogen pool (NplsS): Nitrogen in soil organic matter
    - Mineral nitrogen pool (NplsM): Plant-available inorganic nitrogen

    Key processes include:

    - External inputs: Biological nitrogen fixation (BNF), atmospheric deposition
      (AD), and fertilizer application (FT)
    - Plant uptake (PU): Transfer from mineral to organic pools
    - Organic matter turnover: Litter production (nLP), litter decomposition (nLD),
      and soil respiration (nSR)
    - Mineralization: Release of mineral nitrogen from organic matter decomposition
    - Losses: Gaseous emissions and leaching (nLS)
    - Land use changes: Gross deforestation (nLUgrs) and direct mineral loss (nLUmin)

    Each input flux is partitioned among pools using empirically-derived fractions
    that represent the distribution of nitrogen through different pathways in the
    terrestrial biosphere. These fractions account for the cascade of nitrogen through
    multiple pools within the model timestep, capturing both immediate allocation
    and subsequent rapid turnover processes.
    """

    # Biological Nitrogen Fixation (BNF) fractions
    frc_BNF2P: pint.Quantity = field(
        default=Q(0.55, "1"),
        validator=check_units("1"),
    )
    """Fraction of biological nitrogen fixation allocated to plant pool [dimensionless].

    Represents the portion of newly fixed nitrogen directly incorporated into plant
    biomass through symbiotic associations (e.g., legume-rhizobia symbiosis) or
    free-living fixers in the rhizosphere.
    """

    frc_BNF2L: pint.Quantity = field(
        default=Q(0.35, "1"),
        validator=check_units("1"),
    )
    """Fraction of biological nitrogen fixation allocated to litter pool
    [dimensionless].

    Represents newly fixed nitrogen that enters the litter pool within the model
    timestep through rapid plant-to-litter turnover (e.g., fine root turnover, leaf
    senescence of N-fixing plants). The remainder (1 - frc_BNF2P - frc_BNF2L) goes
    to the soil pool, representing nitrogen that cycles through both plant and litter
    pools and enters soil within the model timestep.
    """

    # Plant Uptake (PU) fractions
    frc_PU2P: pint.Quantity = field(
        default=Q(0.55, "1"),
        validator=check_units("1"),
    )
    """Fraction of plant nitrogen uptake allocated to plant pool [dimensionless].

    Represents nitrogen remaining in plant biomass at the end of a model timestep,
    primarily in long-lived tissues (wood, structural tissues, storage organs) that
    do not turn over within the model timestep.
    """

    frc_PU2L: pint.Quantity = field(
        default=Q(0.35, "1"),
        validator=check_units("1"),
    )
    """Fraction of plant nitrogen uptake allocated to litter pool [dimensionless].

    Represents nitrogen that cycles from mineral pool to plant and then to litter
    within the model timestep through rapid turnover of short-lived tissues (fine
    roots, senescing leaves, reproductive structures). The remainder (1 - frc_PU2P -
    frc_PU2L) goes to the soil pool, representing nitrogen that cascades through
    plant, litter, and into soil within the model timestep.
    """

    # Litter fractions
    frc_nLP2L: pint.Quantity = field(
        default=Q(0.7, "1"),
        validator=check_units("1"),
    )
    """Fraction of litter production nitrogen retained in litter pool [dimensionless].

    Represents nitrogen in plant materials that remain in the litter pool at the end
    of a model timestep as recognizable plant structures. The remainder (1 - frc_nLP2L)
    goes directly to soil, representing materials that decompose rapidly and enter
    the soil pool within the model timestep, bypassing extended residence in the
    litter stage.
    """

    frc_nLD2S: pint.Quantity = field(
        default=Q(0.3, "1"),
        validator=check_units("1"),
    )
    """Fraction of litter decomposition nitrogen transferred to soil pool
    [dimensionless].

    Represents nitrogen incorporated into stable soil organic matter during
    decomposition. The remainder (1 - frc_nLD2S) is mineralized to the mineral pool
    (nLD2M), representing nitrogen released as plant-available forms (NH₄⁺,
    NO₃⁻) during litter breakdown.
    """

    # Grazing fractions
    frc_nLUgrs2P: pint.Quantity = field(
        default=Q(0.6, "1"),
        validator=check_units("1"),
    )
    """Fraction of gross deforestation nitrogen loss from plant pool [dimensionless].

    Represents the distribution of nitrogen lost during land conversion, with this
    fraction coming from plant biomass removal or burning.
    """

    frc_nLUgrs2L: pint.Quantity = field(
        default=Q(0.3, "1"),
        validator=check_units("1"),
    )
    """Fraction of gross deforestation nitrogen loss from litter pool [dimensionless].

    Represents nitrogen lost from litter during land conversion. The remainder
    (1 - frc_nLUgrs2P - frc_nLUgrs2L) comes from the soil pool.
    """

    def calculate_Nflx_all(
        self,
        NflxPU: pint.Quantity,
        NflxBNF: pint.Quantity,
        NflxLP: pint.Quantity,
        NflxLD: pint.Quantity,
        NflxSR: pint.Quantity,
        NflxLS: pint.Quantity,
        NflxAD: pint.Quantity,
        NflxFT: pint.Quantity,
        NflxLUgrs: pint.Quantity,
        NflxLUmin: pint.Quantity,
    ) -> Dict[str, pint.Quantity]:
        """
        Calculate all nitrogen fluxes and their partitioning in the system.

        This method computes the complete set of nitrogen fluxes including all
        partitioned flows between pools. Useful for detailed budget analysis and
        diagnostic output.

        Parameters
        ----------
        NflxPU
            Plant nitrogen uptake flux [GtN/yr].
        NflxBNF
            Biological nitrogen fixation flux [GtN/yr].
        NflxLP
            Litter production flux [GtN/yr].
        NflxLD
            Litter decomposition flux [GtN/yr].
        NflxSR
            Soil respiration flux [GtN/yr] (also called soil turnover).
        NflxLS
            Nitrogen loss flux [GtN/yr].
        NflxAD
            Atmospheric deposition flux [GtN/yr].
        NflxFT
            Fertilizer application flux [GtN/yr].
        NflxLUgrs
            Gross deforestation nitrogen flux [GtN/yr].
        NflxLUmin
            Direct mineral nitrogen loss from land use [GtN/yr].

        Returns
        -------
            Dictionary containing all nitrogen fluxes and their partitioned components:

            - Primary fluxes: NflxPU, NflxBNF, NflxLP, NflxLD, NflxSR, NflxLS,
              NflxAD, NflxFT, NflxLUgrs, NflxLUmin
            - PU partitioning: NflxPU2P, NflxPU2L, NflxPU2S
            - BNF partitioning: NflxBNF2P, NflxBNF2L, NflxBNF2S
            - LP partitioning: NflxLP2L, NflxLP2S
            - LD partitioning: NflxLD2S, NflxLD2M
            - LUgrs partitioning: NflxLUgrs2P, NflxLUgrs2L, NflxLUgrs2S
            - Derived flux: NflxNetMIN (total net mineralization = nLD2M + nSR)

        Notes
        -----
        Net mineralization (NetMIN) is calculated as:

        .. math::

            NetMIN = nLD_{2M} + nSR

        where:

        - :math:`nLD_{2M} = nLD \\times (1 - f_{nLD2S})` is litter decomposition to mineral
        - :math:`nSR` is soil respiration (all assumed to mineralize)

        This represents the total flux of nitrogen from organic to mineral forms,
        which is the internal source of plant-available nitrogen in the system.
        """
        NflxPU2P, NflxPU2L, NflxPU2S = calculate_allocation(
            NflxPU, self.frc_PU2P, self.frc_PU2L
        )

        NflxBNF2P, NflxBNF2L, NflxBNF2S = calculate_allocation(
            NflxBNF, self.frc_BNF2P, self.frc_BNF2L
        )

        NflxLUgrs2P, NflxLUgrs2L, NflxLUgrs2S = calculate_allocation(
            NflxLUgrs, self.frc_nLUgrs2P, self.frc_nLUgrs2L
        )

        NflxLP2L = NflxLP * self.frc_nLP2L
        NflxLP2S = NflxLP - NflxLP2L

        NflxLD2S = NflxLD * self.frc_nLD2S
        NflxLD2M = NflxLD - NflxLD2S

        NflxNetMIN = NflxLD2M + NflxSR  # total nitrogen mineralization flux

        return {
            "NflxPU": NflxPU,
            "NflxPU2P": NflxPU2P,
            "NflxPU2L": NflxPU2L,
            "NflxPU2S": NflxPU2S,
            "NflxBNF": NflxBNF,
            "NflxBNF2P": NflxBNF2P,
            "NflxBNF2L": NflxBNF2L,
            "NflxBNF2S": NflxBNF2S,
            "NflxLP": NflxLP,
            "NflxLP2L": NflxLP2L,
            "NflxLP2S": NflxLP2S,
            "NflxLD": NflxLD,
            "NflxLD2S": NflxLD2S,
            "NflxLD2M": NflxLD2M,
            "NflxSR": NflxSR,
            "NflxNetMIN": NflxNetMIN,
            "NflxLS": NflxLS,
            "NflxLUgrs": NflxLUgrs,
            "NflxLUgrs2P": NflxLUgrs2P,
            "NflxLUgrs2L": NflxLUgrs2L,
            "NflxLUgrs2S": NflxLUgrs2S,
            "NflxLUmin": NflxLUmin,
            "NflxAD": NflxAD,
            "NflxFT": NflxFT,
        }


@define
class NitrogenCycleModelResult:
    """Results returned by :meth:`NitrogenCycleModel.run`.

    Stores the time-aligned nitrogen pool states and the flux and effect series used
    during the simulation. Use :meth:`add_non_state_variables` to calculate derived
    fluxes and diagnostics and assemble the complete xarray dataset. Attribute
    descriptions below give the contents and units of the stored values.
    """

    n_state: Dict[str, pint.Quantity]
    """Nitrogen pool states over time [GtN].

    Dictionary containing time series of nitrogen pools:

    - 'NplsP': Plant nitrogen pool
    - 'NplsL': Litter nitrogen pool
    - 'NplsS': Soil nitrogen pool
    - 'NplsM': Mineral nitrogen pool
    """

    calc_n_turnover: NitrogenTurnoverCalculator
    """Calculator for nitrogen turnover processes.

    Instance of NitrogenTurnoverCalculator containing turnover time parameters
    and methods for calculating organic matter breakdown and mineral N loss fluxes
    (nLP, nLD, nSR, nLS).
    """

    calc_n_cycle: NitrogenCycleCalculator
    """Calculator for nitrogen cycle mass balance.

    Instance of NitrogenCycleCalculator containing allocation fractions and
    methods for calculating flux partitioning and pool dynamics.
    """

    time_axis: pint.Quantity
    """Time points for simulation [yr].

    Array of evenly spaced time points at which the model state is evaluated.
    Annual timesteps are used in the default examples; subannual time axes are also
    supported.
    """

    NflxPU_s: pint.Quantity
    """Plant nitrogen uptake flux series [GtN/yr].

    Series values are aligned with ``time_axis``.
    """

    NflxBNF_s: pint.Quantity
    """Biological nitrogen fixation flux series [GtN/yr].

    Series values are aligned with ``time_axis``.
    """

    NflxAD_s: pint.Quantity
    """Atmospheric nitrogen deposition flux series [GtN/yr].

    Series values are aligned with ``time_axis``.
    """

    NflxFT_s: pint.Quantity
    """Fertilizer application flux series [GtN/yr].

    Series values are aligned with ``time_axis``.
    """

    NflxLUgrs_s: pint.Quantity
    """Gross land use nitrogen emissions series [GtN/yr].

    Series values are aligned with ``time_axis``.
    """

    NflxLUmin_s: pint.Quantity
    """Land use mineral nitrogen loss series [GtN/yr].

    Series values are aligned with ``time_axis``.
    """

    eff_dT_nLP_s: pint.Quantity
    """Temperature effect on litter production nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_dT_nLD_s: pint.Quantity
    """Temperature effect on litter decomposition nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_dT_nSR_s: pint.Quantity
    """Temperature effect on soil respiration nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_dT_nLSgas_s: pint.Quantity
    """Temperature effect on gaseous mineral nitrogen loss [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_N_nLP_s: pint.Quantity
    """Nitrogen effect on litter production nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_N_nLD_s: pint.Quantity
    """Nitrogen effect on litter decomposition nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_N_nSR_s: pint.Quantity
    """Nitrogen effect on soil respiration nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_LU_nLP_s: pint.Quantity
    """Land use effect on litter production nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_LU_nLD_s: pint.Quantity
    """Land use effect on litter decomposition nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    eff_LU_nSR_s: pint.Quantity
    """Land use effect on soil respiration nitrogen turnover [dimensionless].

    Series values are aligned with ``time_axis``.
    """

    def add_non_state_variables(self) -> xr.Dataset:
        """
        Calculate derived variables and create xarray Dataset with complete results.

        This method computes all diagnostic fluxes and derived quantities from the
        model state variables and returns a complete xarray Dataset containing:

        - State variables: Nitrogen pools (NplsP, NplsL, NplsS, NplsM)
        - Turnover fluxes: Calculated from pools and environmental effects (nLP, nLD, nSR, nLS)
        - All partitioned fluxes: PU, BNF, and land use change distributed among pools
        - Derived quantities: Total organic nitrogen (NplsPLS), total terrestrial nitrogen
          (NplsPLSM), net terrestrial nitrogen flux (NflxNetPLSM)
        - Net mineralization: Total nitrogen release from organic matter (NflxNetMIN)

        Returns
        -------
        xr.Dataset
            Complete model results as xarray Dataset with time dimension and all
            variables labeled with descriptive names and units. The Dataset includes:

            **State variables:**

            - NplsP, NplsL, NplsS, NplsM: Individual pool sizes [GtN]
            - NplsPLS: Total organic nitrogen (plant + litter + soil) [GtN]
            - NplsPLSM: Total terrestrial nitrogen (organic + mineral) [GtN]

            **Primary fluxes:**

            - NflxPU: Plant nitrogen uptake [GtN/yr]
            - NflxBNF: Biological nitrogen fixation [GtN/yr]
            - NflxAD: Atmospheric deposition [GtN/yr]
            - NflxFT: Fertilizer application [GtN/yr]
            - NflxLP: Litter production [GtN/yr]
            - NflxLD: Litter decomposition [GtN/yr]
            - NflxSR: Soil respiration (soil turnover) [GtN/yr]
            - NflxLS: Mineral nitrogen losses [GtN/yr]
            - NflxLUgrs: Gross land use emissions [GtN/yr]
            - NflxLUmin: Land use mineral nitrogen losses [GtN/yr]

            **Partitioned fluxes:**

            - NflxPU2P, NflxPU2L, NflxPU2S: Plant uptake allocation to each pool
            - NflxBNF2P, NflxBNF2L, NflxBNF2S: BNF allocation to each pool
            - NflxLP2L, NflxLP2S: Litter production allocation
            - NflxLD2S, NflxLD2M: Litter decomposition to soil and mineral
            - NflxLUgrs2P, NflxLUgrs2L, NflxLUgrs2S: Land use emissions from each pool

            **Derived fluxes:**

            - NflxNetMIN: Total net mineralization (nLD2M + nSR) [GtN/yr]
            - NflxNetPLSM: Net change in total terrestrial nitrogen [GtN/yr]

        Notes
        -----
        The net terrestrial nitrogen flux is calculated using numerical differentiation:

        .. math::

            nNetPLSM = \\frac{dN_{PLSM}}{dt} = \\frac{d(N_P + N_L + N_S + N_M)}{dt}

        This represents the net nitrogen balance of the terrestrial biosphere, with
        positive values indicating nitrogen accumulation and negative values indicating
        nitrogen loss.

        The net mineralization is calculated as:

        .. math::

            NetMIN = nLD2M + nSR

        where:

        - :math:`nLD2M = nLD \\times (1 - f_{nLD2S})` is litter decomposition to mineral
        - :math:`nSR` is soil respiration (all assumed to mineralize)

        This represents the total flux of nitrogen from organic to mineral forms,
        which is the internal source of plant-available nitrogen in the system.
        """
        state = self.n_state
        time = self.time_axis

        # Calculate turnover
        turnover = self.calc_n_turnover.calculate_nLPLDSR(
            NplsP=state["NplsP"],
            NplsL=state["NplsL"],
            NplsS=state["NplsS"],
            eff_dT_nLP=self.eff_dT_nLP_s,
            eff_dT_nLD=self.eff_dT_nLD_s,
            eff_dT_nSR=self.eff_dT_nSR_s,
            eff_N_nLP=self.eff_N_nLP_s,
            eff_N_nLD=self.eff_N_nLD_s,
            eff_N_nSR=self.eff_N_nSR_s,
            eff_LU_nLP=self.eff_LU_nLP_s,
            eff_LU_nLD=self.eff_LU_nLD_s,
            eff_LU_nSR=self.eff_LU_nSR_s,
        ) | self.calc_n_turnover.calculate_nLS(
            NplsM=state["NplsM"],
            eff_dT_nLSgas=self.eff_dT_nLSgas_s,
        )

        # Calculate all fluxes
        flux = self.calc_n_cycle.calculate_Nflx_all(
            NflxPU=self.NflxPU_s,
            NflxBNF=self.NflxBNF_s,
            NflxAD=self.NflxAD_s,
            NflxFT=self.NflxFT_s,
            NflxLUgrs=self.NflxLUgrs_s,
            NflxLUmin=self.NflxLUmin_s,
            NflxLP=turnover["NflxLP"],
            NflxLD=turnover["NflxLD"],
            NflxSR=turnover["NflxSR"],
            NflxLS=turnover["NflxLS"],
        )

        # Calculate combined pools
        extra_var = {"NplsPLS": state["NplsP"] + state["NplsL"] + state["NplsS"]}
        extra_var["NplsPLSM"] = extra_var["NplsPLS"] + state["NplsM"]
        extra_var["NflxNetPLSM"] = Q(
            np.gradient(extra_var["NplsPLSM"].m, time.to("yr").m), "GtN/yr"
        )

        return make_dataset_from_var_dict({**state, **flux, **extra_var}, time)


@define
class NitrogenCycleModel:
    """ODE model for CNit's four terrestrial nitrogen pools.

    The model represents nitrogen in plant biomass (NplsP), litter (NplsL), soil
    organic matter (NplsS), and the mineral pool (NplsM). Biological fixation,
    atmospheric deposition, and fertilizer add nitrogen; plant uptake transfers
    mineral nitrogen into organic pools. Litter production, decomposition, and soil
    respiration transfer or release organic nitrogen. Mineralization returns nitrogen
    to the mineral pool, while gaseous losses, leaching, and land use remove it.
    Temperature, nitrogen availability, and land-use history modify the relevant
    process rates.

    The model solves pool dynamics from nitrogen flux and effect series supplied by
    the coupled model. Organic pools are solved first; the mineral pool is then solved
    using net mineralization from the organic-pool solution. Evenly spaced subannual
    time axes are supported; the default examples use annual timesteps, with
    allocation fractions applying within each timestep. See :meth:`run` for the
    required series and simulation behavior.
    """

    calc_n_turnover: NitrogenTurnoverCalculator
    """Calculator for nitrogen turnover processes.

    Instance of NitrogenTurnoverCalculator containing turnover time parameters
    (tau_NplsP, tau_NplsL, tau_NplsS, tau_NplsM) and methods for calculating
    organic matter breakdown and mineral N loss fluxes based on pool sizes and
    environmental effects.
    """

    calc_n_cycle: NitrogenCycleCalculator
    """Calculator for nitrogen cycle mass balance.

    Instance of NitrogenCycleCalculator containing allocation fractions
    (frc_BNF2P, frc_BNF2L, frc_PU2P, frc_PU2L, frc_nLP2L, frc_nLD2S,
    frc_nLUgrs2P, frc_nLUgrs2L) and methods for calculating
    flux partitioning and pool dynamics.
    """

    NplsP0: pint.Quantity = field(
        default=Q(5, "GtN"),
        validator=check_units("GtN"),
    )
    """Initial plant nitrogen pool size [GtN].

    Nitrogen contained in living plant biomass at the start of the simulation
    (time0).
    """

    NplsL0: pint.Quantity = field(
        default=Q(1, "GtN"),
        validator=check_units("GtN"),
    )
    """Initial litter nitrogen pool size [GtN].

    Nitrogen contained in dead plant material (litter) at the start of the simulation
    (time0).
    """

    NplsS0: pint.Quantity = field(
        default=Q(150, "GtN"),
        validator=check_units("GtN"),
    )
    """Initial soil nitrogen pool size [GtN].

    Nitrogen contained in soil organic matter at the start of the simulation (time0).
    """

    NplsM0: pint.Quantity = field(
        default=Q(1, "GtN"),
        validator=check_units("GtN"),
    )
    """Initial mineral nitrogen pool size [GtN].

    Plant-available inorganic nitrogen (primarily NH₄⁺ and NO₃⁻) at the start of
    the simulation (time0). This pool has much faster turnover than organic pools.
    """

    time0: pint.Quantity = field(
        default=Q(1850, "yr"),
        validator=check_units("yr"),
    )
    """Initialization time [yr].

    Time point at which the initial pool sizes apply. The default is 1850.
    """

    switch_Npls: tuple[int, ...] = field(
        factory=lambda: (1, 1, 1, 1),
        converter=tuple,
        validator=check_binary_switches(4, ordered=True),
    )
    """Nitrogen pool switches for [plant, litter, soil, mineral] [dimensionless].

    These switches are intended only for diagnostics and calibration during
    model development. For regular simulations, leave all pools enabled
    (the default).

    Use 1 to enable a pool or 0 to freeze it at its initial value. Enable
    pools in order from plant to litter, soil and mineral nitrogen. Lists
    are accepted and stored as immutable tuples.

    - switch_Npls[0]: Plant pool switch
    - switch_Npls[1]: Litter pool switch
    - switch_Npls[2]: Soil pool switch
    - switch_Npls[3]: Mineral pool switch
    """

    def run(
        self,
        time_axis: pint.Quantity,
        NflxPU_s: pint.Quantity,
        NflxBNF_s: pint.Quantity,
        NflxAD_s: pint.Quantity,
        NflxFT_s: pint.Quantity,
        NflxLUgrs_s: pint.Quantity,
        NflxLUmin_s: pint.Quantity,
        eff_dT_nLP_s: pint.Quantity,
        eff_dT_nLD_s: pint.Quantity,
        eff_dT_nSR_s: pint.Quantity,
        eff_dT_nLSgas_s: pint.Quantity,
        eff_N_nLP_s: pint.Quantity,
        eff_N_nLD_s: pint.Quantity,
        eff_N_nSR_s: pint.Quantity,
        eff_LU_nLP_s: pint.Quantity,
        eff_LU_nLD_s: pint.Quantity,
        eff_LU_nSR_s: pint.Quantity,
    ) -> NitrogenCycleModelResult:
        """
        Run the nitrogen cycle model simulation.

        Solve plant, litter, soil and mineral nitrogen in sequence on an
        evenly spaced time axis. Transfer interval-average turnover between
        pools and report instantaneous fluxes at the output timestamps.

        Parameters
        ----------
        time_axis
            Requested output times [yr], aligned with the flux and effect series.
            The first time must equal time0.
        NflxPU_s, NflxBNF_s, NflxAD_s, NflxFT_s, NflxLUgrs_s, NflxLUmin_s
            Nitrogen flux series [GtN/yr], aligned with ``time_axis``.
        eff_dT_*_s, eff_N_*_s, eff_LU_*_s
            Dimensionless temperature, nitrogen, and land use effect series.

        Returns
        -------
        NitrogenCycleModelResult
            Simulation results containing:

            - Nitrogen pool time series (NplsP, NplsL, NplsS, NplsM)
            - References to calculator instances
            - All flux and effect series
            - Methods to calculate derived fluxes and diagnostics

        Raises
        ------
        ValueError
            If the first timestamp differs from time0.

        Notes
        -----
        **Two-stage solution:**

        The nitrogen cycle is solved in two stages because the mineral pool depends
        on net mineralization from organic pools:

        1. **Stage 1 - organic pools (plant, litter, soil):**

        .. math::

            \\frac{dN_P}{dt} = BNF \\times f_{BNF2P} + PU \\times f_{PU2P} - nLP -
            nLUgrs \\times f_{nLUgrs2P}

            \\frac{dN_L}{dt} = BNF \\times f_{BNF2L} + PU \\times f_{PU2L} +
            nLP \\times f_{nLP2L} - nLD - nLUgrs \\times f_{nLUgrs2L}

            \\frac{dN_S}{dt} = BNF \\times f_{BNF2S} + PU \\times f_{PU2S} +
            nLP \\times f_{nLP2S} + nLD \\times f_{nLD2S} - nSR - nLUgrs \\times f_{nLUgrs2S}

        2. **Stage 2 - mineral pool:**

        After solving organic pools, net mineralization is calculated:

        .. math::

            NetMIN = nLD_{2M} + nSR

        where :math:`nLD_{2M} = nLD \\times (1 - f_{nLD2S})` is the mineralized
        fraction of litter decomposition.

        Then the mineral pool is solved:

        .. math::

            \\frac{dN_M}{dt} = AD + FT + NetMIN - PU - nLS - nLUmin

        where turnover fluxes (nLP, nLD, nSR, nLS) are calculated from pool sizes
        and environmental effects using first-order kinetics.

        **Numerical methods:**

        Non-turnover inputs vary linearly within each interval. Each pool
        uses the mean of its endpoint loss rates. Frozen pools retain their
        initial size and skip integration.
        """

        t_eval = time_axis.to("yr").m
        time0 = self.time0.to("yr").m
        if t_eval[0] != time0:
            raise ValueError(f"time_axis must start at time0: {t_eval[0]} != {time0}")

        time_step = t_eval[1] - t_eval[0]
        turnover = self.calc_n_turnover
        cycle = self.calc_n_cycle
        plant_active, litter_active, soil_active, mineral_active = self.switch_Npls
        frc_nLP2L = cycle.frc_nLP2L.to("1").m
        frc_nLD2S = cycle.frc_nLD2S.to("1").m

        # Influx excluding turnover [GtN/yr].
        NflxPU = NflxPU_s.to("GtN/yr").m
        NflxPU2P, NflxPU2L, NflxPU2S = calculate_allocation(
            NflxPU, cycle.frc_PU2P.to("1").m, cycle.frc_PU2L.to("1").m
        )
        NflxBNF = NflxBNF_s.to("GtN/yr").m
        NflxBNF2P, NflxBNF2L, NflxBNF2S = calculate_allocation(
            NflxBNF, cycle.frc_BNF2P.to("1").m, cycle.frc_BNF2L.to("1").m
        )
        NflxLUgrs = NflxLUgrs_s.to("GtN/yr").m
        NflxLUgrs2P, NflxLUgrs2L, NflxLUgrs2S = calculate_allocation(
            NflxLUgrs, cycle.frc_nLUgrs2P.to("1").m, cycle.frc_nLUgrs2L.to("1").m
        )

        NplsP0 = self.NplsP0.to("GtN").m
        # Turnover fluxes used for integration are interval averages.
        if plant_active:
            with np.errstate(divide="ignore"):
                tau_NplsP_eff = turnover.tau_NplsP.to("yr").m / (
                    eff_dT_nLP_s.to("1").m
                    * eff_N_nLP_s.to("1").m
                    * eff_LU_nLP_s.to("1").m
                )
            NplsP, NflxLP = solve_linear_pool(
                time_step,
                NplsP0,
                tau_NplsP_eff,
                influx_nonturnover=NflxPU2P + NflxBNF2P - NflxLUgrs2P,
            )
        else:
            NplsP = np.full(t_eval.shape, NplsP0, dtype=float)

        NplsL0 = self.NplsL0.to("GtN").m
        if litter_active:
            with np.errstate(divide="ignore"):
                tau_NplsL_eff = turnover.tau_NplsL.to("yr").m / (
                    eff_dT_nLD_s.to("1").m
                    * eff_N_nLD_s.to("1").m
                    * eff_LU_nLD_s.to("1").m
                )
            NplsL, NflxLD = solve_linear_pool(
                time_step,
                NplsL0,
                tau_NplsL_eff,
                influx_nonturnover=NflxPU2L + NflxBNF2L - NflxLUgrs2L,
                influx_turnover=NflxLP * frc_nLP2L,
            )
        else:
            NplsL = np.full(t_eval.shape, NplsL0, dtype=float)

        NplsS0 = self.NplsS0.to("GtN").m
        if soil_active:
            with np.errstate(divide="ignore"):
                tau_NplsS_eff = turnover.tau_NplsS.to("yr").m / (
                    eff_dT_nSR_s.to("1").m
                    * eff_N_nSR_s.to("1").m
                    * eff_LU_nSR_s.to("1").m
                )
            NplsS, NflxSR = solve_linear_pool(
                time_step,
                NplsS0,
                tau_NplsS_eff,
                influx_nonturnover=NflxPU2S + NflxBNF2S - NflxLUgrs2S,
                influx_turnover=NflxLP * (1 - frc_nLP2L) + NflxLD * frc_nLD2S,
            )
        else:
            NplsS = np.full(t_eval.shape, NplsS0, dtype=float)

        NplsM0 = self.NplsM0.to("GtN").m
        if mineral_active:
            frc_nLSgas = turnover.frc_nLSgas.to("1").m
            with np.errstate(divide="ignore"):
                tau_NplsM_eff = turnover.tau_NplsM.to("yr").m / (
                    frc_nLSgas * eff_dT_nLSgas_s.to("1").m + (1 - frc_nLSgas)
                )
            NplsM, _ = solve_linear_pool(
                time_step,
                NplsM0,
                tau_NplsM_eff,
                influx_nonturnover=NflxAD_s.to("GtN/yr").m
                + NflxFT_s.to("GtN/yr").m
                - NflxPU
                - NflxLUmin_s.to("GtN/yr").m,
                influx_turnover=NflxLD * (1 - frc_nLD2S) + NflxSR,
            )
        else:
            NplsM = np.full(t_eval.shape, NplsM0, dtype=float)

        return NitrogenCycleModelResult(
            n_state={
                "NplsP": Q(NplsP, "GtN"),
                "NplsL": Q(NplsL, "GtN"),
                "NplsS": Q(NplsS, "GtN"),
                "NplsM": Q(NplsM, "GtN"),
            },
            calc_n_turnover=self.calc_n_turnover,
            calc_n_cycle=self.calc_n_cycle,
            time_axis=time_axis,
            NflxPU_s=NflxPU_s,
            NflxBNF_s=NflxBNF_s,
            NflxAD_s=NflxAD_s,
            NflxFT_s=NflxFT_s,
            NflxLUgrs_s=NflxLUgrs_s,
            NflxLUmin_s=NflxLUmin_s,
            eff_dT_nLP_s=eff_dT_nLP_s,
            eff_dT_nLD_s=eff_dT_nLD_s,
            eff_dT_nSR_s=eff_dT_nSR_s,
            eff_dT_nLSgas_s=eff_dT_nLSgas_s,
            eff_N_nLP_s=eff_N_nLP_s,
            eff_N_nLD_s=eff_N_nLD_s,
            eff_N_nSR_s=eff_N_nSR_s,
            eff_LU_nLP_s=eff_LU_nLP_s,
            eff_LU_nLD_s=eff_LU_nLD_s,
            eff_LU_nSR_s=eff_LU_nSR_s,
        )
