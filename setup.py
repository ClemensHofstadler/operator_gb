import os
import shlex
import subprocess
import shutil

from setuptools import setup
from setuptools import Command
from setuptools import Extension
from setuptools.command.build import build
from setuptools.command.install import install
from Cython.Build import cythonize

try:
    import sage.env
except ImportError:
    raise ValueError("this package requires SageMath")

class TestCommand(Command):
    user_options = []

    def initialize_options(self):
        pass

    def finalize_options(self):
        pass

    def run(self):
        if subprocess.call(['sage', '-tp', '--force-lib', 'src/']):
            raise SystemExit("Doctest failures")

GALOISSAT_WARNING = (
    "WARNING: {}\n"
    "         operator_gb is installed without galoissat. Matrix certificates can then\n"
    "         only be searched for modulo 2, i.e., with construct_counterexample(..., p=2)."
)

class BuildWithSolvers(build):
    """Build the solvers CaDiCaL (p = 2) and galoissat (p > 2) along with the package."""
    def run(self):
        self._build_cadical()
        self._build_galoissat()
        super().run()

    def _build_cadical(self):
        cadical_dir = os.path.join(
            os.path.dirname(__file__),
            "includes",
            "cadical",
        )

        # Run configure and make
        print("Configuring CaDiCaL...")
        subprocess.check_call(["./configure"], cwd=cadical_dir)
        print("Building CaDiCaL...")
        subprocess.check_call(["make"], cwd=cadical_dir)

    def _build_galoissat(self):
        # galoissat is a git submodule. It needs CMake and a C++20 compiler, which the
        # rest of the package does not, so a failure here does not stop the installation.
        root_dir = os.path.dirname(os.path.abspath(__file__))
        galoissat_dir = os.path.join(root_dir, "includes", "galoissat")
        build_dir = galoissat_build_dir(self)

        configure = [
            "cmake", "-S", galoissat_dir, "-B", build_dir,
            "-DCMAKE_BUILD_TYPE=Release", "-DGALOISSAT_BUILD_TESTS=OFF",
        ] + shlex.split(os.environ.get("CMAKE_ARGS", ""))

        try:
            if not os.path.isfile(os.path.join(galoissat_dir, "CMakeLists.txt")):
                print("Fetching the git submodule galoissat...")
                subprocess.check_call(
                    ["git", "submodule", "update", "--init", "includes/galoissat"], cwd=root_dir
                )
            print("Configuring galoissat...")
            try:
                subprocess.check_call(configure)
            except subprocess.CalledProcessError:
                # a build tree that was configured for another location of the sources
                # cannot be reused
                if not os.path.isdir(build_dir):
                    raise
                shutil.rmtree(build_dir)
                subprocess.check_call(configure)
            print("Building galoissat...")
            # The library is compiled with parallel jobs. The executable is linked by a
            # call of its own without parallel jobs: the link does link-time optimization,
            # and GCC can crash in it when it runs under the jobserver of make (seen with
            # GCC 13 in an emulated x86-64 container, where every process has the file
            # descriptors 3 and 4 open, which GCC then takes for those of the jobserver).
            subprocess.check_call([
                "cmake", "--build", build_dir, "--target", "galoissat",
                "--parallel", str(os.cpu_count() or 1),
            ])
            subprocess.check_call([
                "cmake", "--build", build_dir, "--target", "galoissat_exec", "--parallel", "1",
            ])
        except (OSError, subprocess.CalledProcessError) as e:
            print(GALOISSAT_WARNING.format(f"galoissat could not be built ({e})."))

def galoissat_build_dir(cmd):
    """The build tree of galoissat, inside the temporary build directory of the package."""
    return os.path.join(cmd.get_finalized_command("build").build_temp, "galoissat")
        
class InstallWithSolvers(install):
    """Copy the built CaDiCaL and galoissat binaries into the installed Python package."""
    def run(self):
        super().run()
        self._install_cadical()
        self._install_galoissat()

    def _install_cadical(self):
        cadical_bin = os.path.join(
            os.path.dirname(__file__),
            "includes",
            "cadical",
            "build",
            "cadical"
        )

        if not os.path.isfile(cadical_bin):
            raise RuntimeError("CaDiCaL binary not found; build might have failed")

        # Copy into the installed package directory
        package_dir = os.path.join(self.install_lib, "operator_gb")
        os.makedirs(package_dir, exist_ok=True)
        dst = os.path.join(package_dir, "cadical")
        shutil.copy2(cadical_bin, dst)
        os.chmod(dst, 0o755)

    def _install_galoissat(self):
        galoissat_bin = os.path.join(galoissat_build_dir(self), "galoissat")

        if not os.path.isfile(galoissat_bin):
            print(GALOISSAT_WARNING.format("galoissat binary not found; its build might have failed."))
            return

        # Copy into the installed package directory
        package_dir = os.path.join(self.install_lib, "operator_gb")
        os.makedirs(package_dir, exist_ok=True)
        dst = os.path.join(package_dir, "galoissat")
        shutil.copy2(galoissat_bin, dst)
        os.chmod(dst, 0o755)

def do_cythonize():
    return cythonize(
            [Extension(
                "*",
                ["src/operator_gb/*.pyx"],
            )],
            aliases = sage.env.cython_aliases(required_modules=(), optional_modules=()),
        )

try:
    from sage.misc.package_dir import cython_namespace_package_support
    with cython_namespace_package_support():
        extensions = do_cythonize()
except ImportError:
    extensions = do_cythonize()

with open('requirements.txt') as f:
    required = f.read().splitlines()

setup(
    name = "operator_gb",
    version = "1.2",
    author = "Clemens Hofstadler",
    author_email = "clemens.hofstadler@jku.at",
    license = "GPLv2",
    packages = [
        "operator_gb",
    ],
    install_requires = required,
    package_dir = {'': 'src/'},
    ext_modules = extensions,
    include_dirs=sage.env.sage_include_directories() + ["."],
  cmdclass={
    'test': TestCommand,
    'build': BuildWithSolvers,
    'install': InstallWithSolvers,
    },
    zip_safe=False,
)
