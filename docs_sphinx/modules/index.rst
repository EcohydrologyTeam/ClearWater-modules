Water Quality Modules
=====================

This section provides detailed documentation for each water quality module in the ClearWater system.

.. toctree::
   :maxdepth: 2
   :caption: Available Modules:

   tsm
   nsm
   gsm
   csm
   msm

Module Overview
---------------

Each water quality module in ClearWater is designed to simulate specific aspects of aquatic systems:

**Temperature Simulation Module (TSM)**
   Simulates water temperature dynamics including heat exchange processes.

**Nutrient Simulation Module I (NSM1)**
   Models nutrient cycling (nitrogen, phosphorus, carbon) in aquatic systems.

**General Constituent Simulation Module (GSM)**
   Handles general water quality constituents.

**Contaminant Simulation Module (CSM)**
   Prototype of a module for contaminant fate and transport.

**Mercury Simulation Module (MSM)**
   Prototype of a module for mercury cycling.

Packages
--------

- ``clearwater_modules_v3``, the Aquatic Processes Library (APL), has TSM and NSM1 and is the package to use for new work.
- ``clearwater_modules_v2`` has water temperature, algae and nitrogen, and stays available for existing applications.
- ``clearwater_modules`` (v1) has TSM, NSM1 and GSM, and the prototypes.

Module Structure
----------------

In ``clearwater_modules`` (v1), TSM and NSM1 have the same structure:

- **Constants**: Physical and chemical constants used in calculations
- **State Variables**: Variables that change over time
- **Static Variables**: Parameters that remain constant during simulation
- **Dynamic Variables**: Intermediate variables calculated during simulation
- **Processes**: Functions that implement the scientific algorithms
- **Model**: Main interface for running the module

In ``clearwater_modules_v3``, each group of constituents is a subclass of ``Process``. A ``Model`` runs the processes in the order of the configuration file, and they exchange values through a registry of variables.

Integration
-----------

The modules are designed to work independently or in combination, allowing users to select only the components needed for their specific application.
