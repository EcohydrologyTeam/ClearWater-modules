Installation Guide
==================

This guide will walk you through the installation process for ClearWater Modules.

Requirements
------------

- Python 3.11 or later
- `ClearWater-data <https://github.com/EcohydrologyTeam/ClearWater-data>`_
- `ClearWater-riverine <https://github.com/EcohydrologyTeam/ClearWater-riverine>`_, for runs coupled to HEC-RAS-2D transport

With pip
--------

.. code-block:: bash

   pip install "clearwater_modules[pip-fallback] @ git+https://github.com/EcohydrologyTeam/ClearWater-modules.git"

The ``pip-fallback`` group installs ClearWater-data and ClearWater-riverine from GitHub, because they are not on PyPI.

For development, with pixi
--------------------------

Install `pixi <https://pixi.prefix.dev/latest/installation/>`_ 0.68.0 or later. Clone the three repositories into the same folder and create the environment:

.. code-block:: bash

   git clone https://github.com/EcohydrologyTeam/ClearWater-data.git
   git clone https://github.com/EcohydrologyTeam/ClearWater-riverine.git
   git clone https://github.com/EcohydrologyTeam/ClearWater-modules.git
   cd ClearWater-modules
   pixi install -e dev
   pixi shell -e dev

Verifying the installation
--------------------------

.. code-block:: python

   import clearwater_modules
   import clearwater_modules_v2
   import clearwater_modules_v3

Troubleshooting
---------------

Common Issues
~~~~~~~~~~~~~

**No module named clearwater_data**: install ClearWater-data, with the ``pip-fallback`` group above or from a local clone.

Getting Help
~~~~~~~~~~~~

If you encounter issues not covered here:

1. Check the GitHub issues page
2. Create a new issue with details about your problem
3. Include your system information and error messages
