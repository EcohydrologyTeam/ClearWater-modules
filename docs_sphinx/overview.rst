Overview
========

Introduction
------------

The ClearWater-modules package is a comprehensive suite of water quality and vegetation process simulation modules designed for flexible integration with various water transport models. Developed by the U.S. Army Engineer Research and Development Center (ERDC), Environmental Laboratory (EL), these modules provide state-of-the-art capabilities for water quality modeling.

Purpose
-------

The primary goals of the ClearWater system are:

1. **Coupling water quality simulation capabilities** to state-of-the-art hydrologic and hydraulic modeling tools such as HEC-RAS-2D, CE-Qual-W2, and GSSHA
2. **Enabling users to leverage existing models** for river, reservoir, and watershed water quality studies
3. **Providing modern Python tools** that build on community-developed scientific workflows, standards, and libraries

Available Modules
-----------------

Temperature Simulation Module (TSM)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The TSM (formerly TEMP) simulates water temperature dynamics in aquatic systems, accounting for various heat exchange processes including solar radiation, atmospheric heat exchange, and bed heat conduction.

Nutrient Simulation Module I (NSM1)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

NSM1 simulates the cycling of nitrogen, phosphorus and carbon in aquatic systems, with algae, dissolved oxygen, organic matter and pathogens.

General Constituent Simulation Module (GSM)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The GSM calculates decay (order 0, 1 or 2), release from the bed, and settling of a general constituent, for constituents that do not need the detail of the nutrient module.

Contaminant and Mercury Simulation Modules (CSM, MSM)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CSM and MSM are prototypes in ``clearwater_modules`` (v1).

Packages
--------

``clearwater_modules_v3``, the Aquatic Processes Library (APL), has TSM and NSM1 and is the package to use for new work. ``clearwater_modules_v2`` and ``clearwater_modules`` (v1) stay available for existing applications.

Architecture
------------

The ClearWater modules are designed with a modular architecture that allows:

- **Flexible coupling** with different hydrodynamic models
- **Independent module execution** for specific water quality constituents
- **Scalable computation** from small streams to large watersheds
- **Modern Python implementation** for ease of use and integration

Historical Background
---------------------

This Python library is a port and modernization of algorithms originally written in Fortran 95, released as version 1.0 in 2021. The original work is documented in several ERDC technical reports that provide detailed descriptions of the underlying science and algorithms.

Key Features
------------

- **Open-source implementation** in modern Python
- **Extensive documentation** and examples
- **Unit testing** for quality assurance
- **Integration with scientific Python ecosystem** (NumPy, pandas, xarray)
- **Jupyter notebook support** for interactive modeling
