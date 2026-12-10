Installation
============

Building from source
--------------------

`flyft` currently can only be installed from source.

1. Install prerequisites.

   .. code:: bash

       conda install -c conda-forge python libpython cmake fftw openmpi numpy pybind11

   Note that you may want to use your own installations of some of these dependencies, for example,
   FFTW and MPI library.

   The minimum requirements are CMake ≥3.19 and FFTW ≥3. You will also need a C++ compiler that
   supports C++14.

2. Obtain the source code:

   .. code:: bash

       git clone git@github.com:mphowardlab/flyft.git

3. Change to the repository directory:

   .. code:: bash

       cd flyft

4. Configure the build:

   .. code:: bash

       cmake -B build -S .

5. Compile:

   .. code:: bash

       cd build
       make

6. Run tests (optional):

   .. code:: bash

       pytest python/

   Running the tests requires ``pytest`` and ``pytest-lazy-fixtures`` are installed, as well as
   ``FLYFT_TESTING=ON`` and ``FLYFT_PYTHON=ON`` during the build.

7. Install

   .. code:: bash

       make install

Configuration
-------------

The following compilation options are available:

- ``CMAKE_BUILD_TYPE``: CMake build type (default: ``Release``).
- ``FLYFT_OPENMP``: Use OpenMP threading (default: ``OFF``).
- ``FLYFT_MPI``: Build with MPI support (default: ``ON``).
- ``FLYFT_PYTHON``: Build Python package (default: ``ON``).
- ``FLYFT_TESTING``: Build testing (default: ``ON``).
