# operator_gb

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/ClemensHofstadler/operator_gb/HEAD?labpath=Tutorial.ipynb)

## Description

SageMath package for Gröbner basis computations in the free algebra, with dedicated methods for automatising the proofs of operator statements.
In particular, the package provides several methods for searching for elements of certain forms in noncommutative polynomial ideals, and it can 
certify non-membership in an ideal by computing matrix certificates.

## Try it online

Two notebooks can be run in the browser, without installing anything, by clicking the Binder badge
above or by following the links below.

- [`Tutorial.ipynb`](Tutorial.ipynb) is a hands-on introduction and the notebook the Binder badge opens.
  https://mybinder.org/v2/gh/ClemensHofstadler/operator_gb/HEAD?labpath=Tutorial.ipynb

- [`Case-Study.ipynb`](Case-Study.ipynb): about thirty statements about the
  Moore-Penrose inverse, from the Handbook of Linear Algebra to Hartwig's triple reverse order law,
  with all proofs carried out.
  https://mybinder.org/v2/gh/ClemensHofstadler/operator_gb/HEAD?labpath=Case-Study.ipynb

The Binder session provides SageMath with `operator_gb` already installed. Note that Binder offers
only limited resources (1-2 GB of memory, sessions are shut down after 10 minutes of inactivity),
so the larger computations of the case study may be slow there. The outputs of the case study are
stored in its notebook, so its results can also be read without re-running anything.

## License

Distributed under the terms of the GNU General Public License (GPL, see the
LICENSE file), either version 2 or (at your option) any later version

- http://www.gnu.org/licenses/

## Requirements

- SageMath 10.6 or later is recommended

## Dependencies

- The SAT solver `CaDiCaL` (https://github.com/arminbiere/cadical)
- The solver `galoissat` for systems of polynomial equations over small prime fields
  (https://github.com/ClemensHofstadler/galoissat), which is included as a git submodule
- The Python library `pyahocorasick` (https://pyahocorasick.readthedocs.io/en/latest/)


## Installation

### With SageMath built from source or binaries from sagemath.org

**Note**: This way of installing the package also automatically installs `CaDiCaL`, `galoissat` and `pyahocorasick`.
Thus, except executing the command below, no additional work is required.

Building `galoissat` requires CMake (version 3.21 or later) and a C++20 compiler. If it cannot be built,
the installation still succeeds, but matrix certificates can then only be computed modulo 2. In this case,
add the flag `-v` to the installation command to see the output of the build.

To download and install the latest version on a system where SageMath
was built from source or installed from official packages, run

    sage -pip install --no-build-isolation git+https://github.com/ClemensHofstadler/operator_gb.git
or

    sage -pip install --user --no-build-isolation git+https://github.com/ClemensHofstadler/operator_gb.git
    
The optional `--user` flag causes the package to be installed in your `.sage` directory instead of the Sage installation tree.

To update an existing installation, run the same command again. If this does not replace the installed
version, add the flags `--force-reinstall --no-deps`.

Alternatively, run (square brackets indicate optional flags)

    sage -pip install [--user] --no-build-isolation [--editable] .

from the root of a local git checkout. The `--editable` flag causes the
"installed" version to point to your local checkout, making it easier,
if you edit the code, to run the modified version. See the pip documentation
for more installation options.

A local checkout has to contain the submodule `galoissat`: clone the repository with
`git clone --recurse-submodules`, or run `git submodule update --init` in an existing checkout.

With the `--editable` flag, `CaDiCaL` and `galoissat` are not built. Their executables then have to be
placed in the folder `src/operator_gb`, as described below for using the package without installation.

Like in its own release build, `galoissat` is tuned for the machine on which it is built
(`-march=native`), so the binary may not run on a machine with a different processor.
To build a portable binary, set `CMAKE_ARGS="-DGALOISSAT_NATIVE_ARCH=OFF"` in the environment
of the installation command. Other options for CMake can be passed in the same way, for example
`-DCMAKE_CXX_COMPILER=g++` to choose the compiler.

Microsoft Windows users should run the above commands in a "SageMath shell", see

- https://wiki.sagemath.org/SageWindows

Apple macOS users may need additional steps before they are able to add external
packages to their Sage installations. See

- https://github.com/3-manifolds/fix_mac_sage/releases
- https://ask.sagemath.org/question/51130

for more information.

### Using the package without installation

**Note**: This way of using the package requires the library `pyahocorasick` to be
already installed (or at least visible to Sage) and the executables of `CaDiCaL` and
`galoissat` to be placed in the folder `src/operator_gb` (required for the computation of
matrix certificates).

To use operator_gb directly from a git checkout (without installation), run

    sage -python setup.py build_ext --inplace

from the checkout, and add the `src/` directory to your Python `sys.path`.

The two executables can be built and put in place by running

    (cd includes/cadical && ./configure && make && cp build/cadical ../../src/operator_gb/)
    (cd includes/galoissat && ./make_release.sh && cp build/galoissat ../../src/operator_gb/)

from the checkout.

The package contains compiled (Cython) modules which are automatically built as
part of the installation procedure. Installation will fail if they cannot be
built.


## Contact

Clemens Hofstadler (<clemens.hofstadler@jku.at>)