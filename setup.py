import os
import re

import numpy as np
from Cython.Build import cythonize
from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext

# AVX2 + FMA (x86-64-v3) is the floor: the neighbour kernel is written with its intrinsics. No -ffast-math, and no
# FMA contraction in C: the exact distances must round the same way on every machine.
march = os.environ.get("ECA_DOUBLET_MARCH", "-march=x86-64-v3")
args = ["-O3", "-fopenmp", "-ffp-contract=off", "-fno-math-errno"] + (
    [march] if march else []
)
version = re.search(r'^version = "(.*)"', open("pyproject.toml").read(), re.M).group(1)

ext = Extension(
    "eca_doublet._core",
    ["eca_doublet/_core.pyx"],
    include_dirs=[np.get_include(), "eca_doublet"],
    depends=["eca_doublet/prep.h"],
    define_macros=[("NPY_NO_DEPRECATED_API", "NPY_1_17_API_VERSION")],
    extra_compile_args=args,
    extra_link_args=["-fopenmp"],
)
# libeca_doublet.so, the C interface (eca_doublet.h): a plain shared library next to _core, with the same flags.
# tools/build-capi.sh builds the same library outside a wheel, its version carrying the commit.
capi = Extension(
    "eca_doublet.libeca_doublet",
    ["eca_doublet/capi.c"],
    include_dirs=["eca_doublet"],
    depends=["eca_doublet/prep.h", "eca_doublet/eca_doublet.h"],
    define_macros=[("ED_VERSION", f'"{version}"')],
    libraries=["m"],
    extra_compile_args=args + ["-Wno-unknown-pragmas", "-Wno-maybe-uninitialized"],
    extra_link_args=["-fopenmp"],
)


class BuildExt(build_ext):
    # called with the full name and, by get_ext_fullpath, with its last part alone
    def get_ext_filename(self, fullname):
        *pkg, base = fullname.split(".")
        if base == "libeca_doublet":
            return os.path.join(*pkg, "libeca_doublet.so")
        return super().get_ext_filename(fullname)


setup(
    ext_modules=cythonize(
        [ext],
        compiler_directives={
            "language_level": "3",
            "boundscheck": False,
            "wraparound": False,
            "cdivision": True,
        },
    )
    + [capi],
    cmdclass={"build_ext": BuildExt},
)
