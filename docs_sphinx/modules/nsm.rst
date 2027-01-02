Nutrient Simulation Module I (NSM1)
===================================

NSM1 calculates the cycling of nitrogen, phosphorus and carbon in water, with algae, dissolved oxygen, organic matter and pathogens. It is available in two packages:

- ``clearwater_modules_v3``, the Aquatic Processes Library, for new work. Each group of constituents is a process that can be used alone or with the others.
- ``clearwater_modules.nsm1`` (v1), one model class, ``NutrientBudget``.

``clearwater_modules_v2`` has algae and nitrogen.

Processes in clearwater_modules_v3
----------------------------------

.. list-table::
   :header-rows: 1

   * - Class
     - State variables in the registry
   * - ``FloatingAlgae``
     - ``algae_floating`` (ug-Chla/L)
   * - ``BenthicAlgae``
     - ``benthic_algae`` (g-D/m2)
   * - ``Nitrogen``
     - ``ammonium``, ``nitrate``, ``organic_nitrogen`` (mg-N/L)
   * - ``Phosphorus``
     - ``tip``, ``organic_phosphorus`` (mg-P/L)
   * - ``Carbon``
     - ``poc``, ``doc``, ``dic`` (mg-C/L)
   * - ``DOX``
     - ``oxygen_dissolved`` (mg-O2/L)
   * - ``CBOD``
     - ``cbod`` (mg-O2/L)
   * - ``POM``
     - ``pom`` (mg-D/L), in the sediment bed
   * - ``N2``
     - ``n2`` (mg-N/L)
   * - ``Pathogen``
     - ``pathogen`` (cfu/100mL)
   * - ``Alkalinity``
     - ``alkalinity`` (mg-CaCO3/L), with pH as an output

The parameters and their defaults are in ``clearwater_modules_v3.parameters``. An example configuration is ``src/clearwater_modules_v3/config/nsm1_default.yml``.

Reference
---------

Zhang, Z. and Johnson, B.E. (2016). Aquatic nutrient simulation modules (NSMs) developed for hydrologic and hydraulic models. ERDC/EL TR-16-1.
