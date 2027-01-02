.. ClearWater Modules documentation master file

Welcome to ClearWater Modules Documentation
===========================================

The **ClearWater-modules** package is a collection of water quality and vegetation process simulation modules written in modern Python and designed to flexibly couple with a variety of water transport models. These modules have been developed by the U.S. Army Engineer Research and Development Center (ERDC), Environmental Laboratory (EL).

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   overview
   installation
   modules/index
   api/index
   examples
   contributing

Overview
--------

ClearWater Modules include:

* **TSM**: Temperature Simulation Module
* **NSM1**: Nutrient Simulation Module I
* **GSM**: General Constituent Simulation Module
* **CSM** and **MSM**: Contaminant and Mercury Simulation Modules (prototypes)

Use the package ``clearwater_modules_v3``, the Aquatic Processes Library, for new work. It has TSM and NSM1.

These water quality modules form the central capabilities of the ClearWater (Corps Library for Environmental Analysis and Restoration of Watersheds) software system.

Quick Start
-----------

Install from GitHub:

.. code-block:: bash

   pip install "clearwater_modules[pip-fallback] @ git+https://github.com/EcohydrologyTeam/ClearWater-modules.git"

See the :doc:`installation` guide for detailed instructions.

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
