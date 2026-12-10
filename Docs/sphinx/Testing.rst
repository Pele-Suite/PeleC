#.. _Testing:

Testing and Verification
------------------------

Testing and verification of PeleC can be performed using CTest, which is included in the CMake build system. If one builds PeleC with CMake, the testing suite, and the verification suite, can be enabled during the CMake configure step. A nightly test is reflected on the dashboard `here <https://my.cdash.org/index.php?project=Pele>`_ .

An example ``cmake`` configure command performed in the ``Build`` directory in PeleC is shown below with options relevant to the testing suite:

::

  cmake -DCMAKE_BUILD_TYPE:STRING=Release \
        -DPELE_ENABLE_MPI:BOOL=ON \
        -DAMReX_TESTING:BOOL=ON \
        -DPELE_ENABLE_FCOMPARE_FOR_TESTS:BOOL=OFF \
        -DPELE_ENABLE_MASA:BOOL=ON \
        -DMASA_ROOT:STRING=/path/to/masa/dir \
        ..

While performing a ``cmake -LAH ..`` command will give descriptions of every option for the CMake project. Descriptions of particular options regarding the testing suite are listed below:

**AMReX_TESTING** -- builds AMReX for floating-point exception traps (and fills new data with signalling NaN), so that the tests run with the traps on; see ``PELE_ENABLE_FPE_TRAP_FOR_TESTS``

**PELE_ENABLE_FCOMPARE_FOR_TESTS** and **PELE_REFERENCE_GOLDS_DIRECTORY** -- each test also compares its final plot file with a "gold" file, using AMReX's ``fcompare``

**PELE_SAVE_GOLDS** and **PELE_SAVED_GOLDS_DIRECTORY** -- each test saves its final plot file as a gold file

**PELE_ENABLE_MASA** and **MASA_ROOT** -- enable the tests that use the method of manufactured solutions, among them the order-of-accuracy tests

**PELE_OMP_THREADS** -- in an OpenMP build, the OpenMP threads of each MPI rank in the tests


Building the Tests
~~~~~~~~~~~~~~~~~~

Once the user has performed the CMake configure step, the ``make`` command will build every executable required for each test. In this step, it is highly beneficial for the user to use the ``-j`` option for ``make`` to build source files in parallel. It is also beneficial if the user has access to the Ninja build system which is described in the section on building PeleC.

Running the Tests
~~~~~~~~~~~~~~~~~

Once the test executables are built, CTest also creates working directories for each test within the ``Build`` directory where plot files will be output, etc. This directory is analogous to the source location of the tests in ``Testing/test_files``.

To run the test suite, run ``ctest`` in the ``Build`` directory. CTest will run the tests and report their exit status. Useful options for CTest are ``-VV`` which runs in a verbose mode where the output of each test can be seen. ``-R`` where a regex string can be used to run specific sets of tests. ``-j`` where CTest will bin pack and run tests in parallel based on how many processes each test is specified to use and fit them into the amount of cores available on the machine. ``-L`` where the subset of tests containing a particular label will be run. Output for the last set of tests run is available in the ``Build`` directory in ``Testing/Temporary/LastTest.log``.

Adding Tests
~~~~~~~~~~~~

Developers are encouraged to add tests to PeleC. The tests are registered in ``Tests/CMakeLists.txt`` with PelePhysics' shared testing support (``Submodules/PelePhysics/Support/testing``, whose README describes every option), which PeleLMeX uses too. A test is a case: an input ``Exec/RegTests/<EXE_DIR>/<NAME>.inp``, run for 10 steps with the executable of ``Exec/RegTests/<EXE_DIR>``, and the checks it needs, for example:

::

  pele_add_case(NAME masscons-plm EXE_DIR MassCons CHECKS conservation)

The files next to the input (``*.dat``, ``*.py``, ``*.stl``) are linked into the test's working directory in the build directory. The checks read a summary of the run (volume integrals, extrema and norms at every step) that PelePhysics' ``DiagSummary`` writes; the case's input does not need to set it up. The checks are:

- ``conservation``: in a closed domain, the volume integrals of ``density`` and ``rho_E`` are constant;
- ``bounds``: density, temperature and the mass fractions are finite and physical at every step;
- ``value``: columns of the summary stay within the bounds given in a ``<NAME>.values`` file;
- ``restart``: a run restarted from a checkpoint matches an unbroken run exactly;
- ``ranks``: a run on one MPI rank matches the run on several;
- ``order``: the observed order of accuracy over several resolutions;
- ``script``: the case's own Python check, run with ``pytest``.

A case without checks must run to completion, and its plot file is compared with gold files when ``PELE_ENABLE_FCOMPARE_FOR_TESTS`` is on.
