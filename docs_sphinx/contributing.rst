Contributing to ClearWater Modules
==================================

We welcome contributions to the ClearWater Modules project! This guide will help you get started with contributing to the codebase.

Getting Started
---------------

Development Setup
~~~~~~~~~~~~~~~~~

1. Fork the repository on GitHub
2. Clone your fork locally:

   .. code-block:: bash

      git clone https://github.com/YOUR_USERNAME/ClearWater-modules.git
      cd ClearWater-modules

3. Clone ClearWater-data and ClearWater-riverine into the same folder, and create the development environment:

   .. code-block:: bash

      pixi install -e dev
      pixi shell -e dev

4. Create a feature branch:

   .. code-block:: bash

      git checkout -b feature-name

Code Standards
--------------

Python Style
~~~~~~~~~~~~

We follow PEP 8 style guidelines with the following specifications:

- Line length: 88 characters (Black formatter default)
- Use type hints where appropriate
- Docstrings: the style of the file that you edit

Example:

.. code-block:: python

   def calculate_rate(
       concentration: float,
       temperature: float,
       rate_constant: float = 0.1
   ) -> float:
       """
       Calculate reaction rate using Arrhenius equation.
       
       Parameters
       ----------
       concentration : float
           Reactant concentration in mg/L
       temperature : float
           Water temperature in degrees Celsius
       rate_constant : float, optional
           Base rate constant at 20°C, by default 0.1
       
       Returns
       -------
       float
           Reaction rate in mg/L/day
       
       Notes
       -----
       Uses a temperature coefficient of 1.047
       """
       theta = 1.047
       rate = concentration * rate_constant * theta ** (temperature - 20)
       return rate

Code Organization
~~~~~~~~~~~~~~~~~

In ``clearwater_modules_v3``, each process is one file in ``processes``, with its default parameters in ``parameters``.

In ``clearwater_modules`` (v1), each module has its own directory, with these files:

- ``constants.py``: Physical constants
- ``state_variables.py``: Time-varying state
- ``static_variables.py``: Parameters
- ``processes.py``: Scientific calculations
- ``model.py``: Main interface

Testing
-------

Writing Tests
~~~~~~~~~~~~~

All new features should include tests. We use pytest for testing:

.. code-block:: python

   # test_my_feature.py
   import pytest
   from clearwater_modules.my_module import my_function
   
   def test_my_function_basic():
       """Test basic functionality."""
       result = my_function(10, 20)
       assert result == 30
   
   def test_my_function_edge_case():
       """Test edge cases."""
       with pytest.raises(ValueError):
           my_function(-1, 20)
   
   @pytest.mark.parametrize("input,expected", [
       (0, 0),
       (1, 1),
       (10, 100),
   ])
   def test_my_function_parametrized(input, expected):
       """Test with multiple inputs."""
       result = my_function(input, input)
       assert result == expected

Running Tests
~~~~~~~~~~~~~

Run the test suite:

.. code-block:: bash

   # Run the tests of clearwater_modules_v3
   pytest
   
   # Run specific test file
   pytest tests/v3/test_my_feature.py
   
   # Run the tests of the older packages
   pytest tests --ignore=tests/v3

Documentation
-------------

Docstrings
~~~~~~~~~~

All public functions and classes need docstrings:

.. code-block:: python

   class WaterQualityModel:
       """
       Base class for water quality models.
       
       This class provides the framework for implementing water quality
       simulation modules with consistent interfaces.
       
       Attributes
       ----------
       timestep : float
           Simulation timestep in seconds
       state : dict
           Current state variables
       
       Methods
       -------
       step(dt)
           Advance the model by one timestep
       get_state()
           Return current state dictionary
       """

Adding to Sphinx Docs
~~~~~~~~~~~~~~~~~~~~~

When adding new modules:

1. Create a new `.rst` file in `docs_sphinx/modules/`
2. Update the table of contents in `docs_sphinx/modules/index.rst`
3. Add API documentation in `docs_sphinx/api/`

Contribution Process
--------------------

Making Changes
~~~~~~~~~~~~~~

1. Make your changes in a feature branch
2. Add or update tests as needed
3. Update documentation
4. Run tests to ensure everything passes
5. Commit your changes with clear messages:

   .. code-block:: bash

      git add .
      git commit -m "Add feature: brief description
      
      Longer explanation of what changed and why"

Submitting Pull Requests
~~~~~~~~~~~~~~~~~~~~~~~~

1. Push your branch to your fork:

   .. code-block:: bash

      git push origin feature-name

2. Open a pull request on GitHub
3. Fill out the PR template with:
   
   - Description of changes
   - Related issues
   - Test results
   - Documentation updates

4. Address review comments
5. Once approved, we'll merge your contribution!

Code Review Process
~~~~~~~~~~~~~~~~~~~

All contributions go through code review. Reviewers will check for:

- Code quality and style
- Test coverage
- Documentation completeness
- Scientific accuracy
- Performance considerations

Types of Contributions
----------------------

Bug Reports
~~~~~~~~~~~

Report bugs at https://github.com/EcohydrologyTeam/ClearWater-modules/issues

Include:

- Your operating system
- Python version
- Detailed steps to reproduce
- Expected vs actual behavior
- Error messages and tracebacks

Feature Requests
~~~~~~~~~~~~~~~~

Submit feature requests as GitHub issues. Describe:

- The problem you're trying to solve
- How the feature would work
- Why it belongs in ClearWater

Documentation
~~~~~~~~~~~~~

Help improve documentation by:

- Fixing typos and clarifying text
- Adding examples
- Creating tutorials
- Improving API documentation

Scientific Contributions
~~~~~~~~~~~~~~~~~~~~~~~~

We especially welcome:

- New process algorithms
- Improved numerical methods
- Validation studies
- Case study examples

Development Guidelines
----------------------

Module Architecture
~~~~~~~~~~~~~~~~~~~

A process in ``clearwater_modules_v3`` is a subclass of ``Process``. It lists the variables that it reads and writes, and ``run`` advances its state by one time step:

.. code-block:: python

   from datetime import timedelta

   from clearwater_modules_v3.processes.base import Process, ProcessFactory

   class Decay(Process):
       """First-order decay of a tracer."""

       variables = ["tracer"]
       output_variables = ["tracer"]

       def __init__(self, rate=0.1, time_step=timedelta(minutes=5)):
           super().__init__(time_step)
           self.rate = rate  # 1/day

       def run(self, time, registry):
           tracer = registry.get_at_time("tracer", time)
           days = self.time_step_seconds / 86400.0
           registry.set_at_time("tracer", time, tracer * (1.0 - self.rate * days))

   @ProcessFactory.register("decay")
   def decay_from_config(config, registry):
       return Decay(**config)

The name given to ``ProcessFactory.register`` is the name of the process in the configuration file.

A model in ``clearwater_modules`` (v1) is a subclass of ``clearwater_modules.base.Model``. Its variables are registered with the decorator ``clearwater_modules.base.register_variable``.

Performance Considerations
~~~~~~~~~~~~~~~~~~~~~~~~~~

- Use NumPy for array operations
- Avoid unnecessary loops
- Profile code for bottlenecks
- Consider memory usage for large simulations

Version Control
~~~~~~~~~~~~~~~

- Keep commits focused and atomic
- Write clear commit messages
- Reference issues in commits
- Keep feature branches up to date with main

Community
---------

Communication Channels
~~~~~~~~~~~~~~~~~~~~~~

- GitHub Issues: Bug reports and feature requests
- GitHub Discussions: General questions and discussions
- Email: clearwater@erdc.usace.army.mil

Code of Conduct
~~~~~~~~~~~~~~~

We are committed to providing a welcoming and inclusive environment. Please:

- Be respectful and considerate
- Welcome newcomers
- Focus on constructive criticism
- Respect differing viewpoints

Recognition
-----------

Contributors will be recognized in:

- The project README
- Release notes
- Scientific publications (for substantial contributions)

Thank you for contributing to ClearWater Modules!