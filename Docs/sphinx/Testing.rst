.. _Testing:

Testing and Verification
------------------------

PeleC is tested with CTest, which is part of the CMake build. Configuring PeleC with CMake always defines the test suite; the options below select which tests are included and whether results are compared with reference ("gold") plot files. The same suite runs in GitHub Actions on every pull request.

An example configure command, run from a build directory inside the PeleC checkout (``Build/cmake.sh`` is a fuller example):

::

  cmake -DCMAKE_BUILD_TYPE:STRING=Release \
        -DPELE_DIM:STRING=3 \
        -DPELE_ENABLE_MPI:BOOL=ON \
        -DCMAKE_CXX_COMPILER:STRING=mpicxx \
        -DCMAKE_C_COMPILER:STRING=mpicc \
        -DPELE_ENABLE_MASA:BOOL=OFF \
        ..

``cmake -LAH ..`` lists every option with its description. Those that concern testing are:

**PELE_DIM** -- the number of dimensions, 2 or 3. Some tests are registered for one of them only.

**PELE_ENABLE_FCOMPARE_FOR_TESTS** -- after each regression test, compare its plot file with a gold file using AMReX's ``fcompare``. Needs **PELE_REFERENCE_GOLDS_DIRECTORY**, an existing directory of gold files.

**PELE_SAVE_GOLDS** -- after each regression test, copy its plot file into **PELE_SAVED_GOLDS_DIRECTORY**, which must exist. This is how gold files are made. They are stored under ``<system>/<compiler>/<compiler version>``, because results are reproducible to the last bit only for one platform and compiler.

**PELE_ENABLE_FCOMPARE** -- build ``fcompare`` without comparing in the tests.

**PELE_ENABLE_MASA** -- include the tests that use the method of manufactured solutions. They need the MASA library (``-DMASA_DIR=/path/to/masa``), are not available with CUDA or in single precision, and the order-of-accuracy tests among them take a long time.

**PELE_ENABLE_FPE_TRAP_FOR_TESTS** -- run the tests with floating-point exception trapping where the build supports it (on by default).

**PELE_ENABLE_SANITIZE_FOR_TESTS** -- leave out some long MMS tests, for builds with sanitizers.

Several tests check their output with Python scripts run by ``nosetests`` (for example mass conservation and order of accuracy). Without it those tests report a failure even when the run itself succeeded; CI installs it with ``pip install pynose numpy pandas``.

Building the Tests
~~~~~~~~~~~~~~~~~~

After the configure step, ``make`` (or ``ninja``, if CMake was configured with ``-G Ninja``) builds one executable per case directory in ``Exec/RegTests``; several tests usually share an executable. Build in parallel with ``-j``.

Running the Tests
~~~~~~~~~~~~~~~~~

Run ``ctest`` in the build directory. Each test runs in its own working directory, ``Exec/RegTests/<case>/<test_name>`` under the build directory, to which the test's input file and the case's ``.dat``, ``.py`` and ``.stl`` files are copied at configure time. Regression tests run for 10 steps, on 4 MPI ranks when MPI is enabled (2 with CUDA).

Useful options are ``-VV`` for the output of each test, ``-R <regex>`` to select tests by name, ``-L <label>`` and ``-LE <label>`` to select or exclude by label, ``-j <n>`` to run tests in parallel within ``n`` cores, and ``--output-on-failure``. The labels are ``regression``, ``verification``, ``unit`` and ``no-ci``; the last marks tests too expensive for CI, which runs ``ctest -LE no-ci``. The output of the last run is in ``Testing/Temporary/LastTest.log``.

Comparing with a Reference
~~~~~~~~~~~~~~~~~~~~~~~~~~

No gold files are kept in the repository. To check that a change leaves results unchanged, make the gold files from the unmodified code and compare the modified code with them:

::

  # in a build of the reference version, for example development
  cmake -DPELE_SAVE_GOLDS:BOOL=ON -DPELE_SAVED_GOLDS_DIRECTORY:PATH=/path/to/golds <other options> ..
  make -j && ctest -L regression

  # in a build of the modified version, same compiler and options
  cmake -DPELE_ENABLE_FCOMPARE_FOR_TESTS:BOOL=ON -DPELE_REFERENCE_GOLDS_DIRECTORY:PATH=/path/to/golds <other options> ..
  make -j && ctest -L regression

The comparison is at zero tolerance on CPUs and at :math:`10^{-12}` with CUDA. Continuous integration does the same for every pull request, with the ``development`` branch as the other version, on Ubuntu in 2D and 3D. A change that alters results therefore fails that check by design, and the pull request should say which tests move and why.

Results that depend on the order of floating-point sums can differ between the two builds at round-off for reasons other than the arithmetic of the change. In particular, AMReX's assignment of boxes to MPI ranks depends on the memory in use, so a change in the memory footprint can alter tests that combine embedded boundaries, refinement and MPI. Running the two versions on one rank separates this from a real difference.

Continuous Integration
~~~~~~~~~~~~~~~~~~~~~~

The workflow in ``.github/workflows/ci.yml`` runs on every pull request and on pushes to ``development``:

* ``Formatting`` -- ``clang-format`` with the configuration of PelePhysics;
* ``CPU-GNUmake`` -- debug builds and short runs of several cases with GNU Make, including OpenMP, single precision, soot and spray;
* ``CPU-CMake`` -- the CTest suite on Ubuntu in 2D and 3D (Release, with the reference comparison above, and one Debug test), and builds on macOS;
* ``CPU-CMake-SINGLE`` -- single-precision builds;
* ``GPU-CUDA``, ``GPU-HIP``, ``GPU-SYCL`` -- GPU builds, which are compiled but not run;
* ``NSCBC-Driver`` -- the 1-D driver in ``Verification/NSCBC1D`` (see :ref:`NSCBC`);
* ``Lint-clang-tidy``, ``Lint-codeql``, ``Lint-codespell`` -- static analysis and spelling. The GCC debug builds treat compiler warnings as failures.

Results of nightly test runs have been posted to the CDash dashboard `here <https://my.cdash.org/index.php?project=Pele>`_ by ``Tests/CTestNightlyScript.cmake``.

Adding Tests
~~~~~~~~~~~~

A test is an input file for one of the cases in ``Exec/RegTests`` and one line in ``Tests/CMakeLists.txt``:

1. Put the input file in the case directory as ``Exec/RegTests/<case>/<test_name>.inp``. A new case directory also needs a ``CMakeLists.txt`` like those of the existing cases, and an entry in ``Exec/RegTests/CMakeLists.txt``.
2. Register the test in ``Tests/CMakeLists.txt`` with the function for its category, for example ``add_test_r(<test_name> <case>)``:

   * ``add_test_r`` -- regression test: run 10 steps and, when enabled, compare the plot file with the gold file;
   * ``add_test_rv`` -- the same, followed by the mass-conservation check of ``Tests/test_masscons.py``;
   * ``add_test_re`` -- regression test left out of CI (label ``no-ci``);
   * ``add_test_rf`` -- regression test expected to fail;
   * ``add_test_rn`` -- regression test run without floating-point exception trapping;
   * ``add_test_v1``, ``add_test_v2`` -- verification tests checked by a Python script, at one resolution or over a list of resolutions (order of accuracy);
   * ``add_test_u`` -- unit test.

   An optional last argument gives the test's cost, which CTest uses to start expensive tests first.
3. Configure again. The test is then part of the suite.

Keep a regression test short: it runs for 10 steps in CI, in 2D and 3D unless it is registered for one of them only.
