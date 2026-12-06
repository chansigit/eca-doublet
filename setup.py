import os

import numpy as np
from Cython.Build import cythonize
from setuptools import Extension, setup

# AVX2 + FMA (x86-64-v3) is the floor: the neighbour kernel is written with its intrinsics. No -ffast-math, and no
# FMA contraction in C: the exact distances must round the same way on every machine.
march = os.environ.get("ECA_DOUBLET_MARCH", "-march=x86-64-v3")
args = ["-O3", "-fopenmp", "-ffp-contract=off", "-fno-math-errno"] + ([march] if march else [])
ext = Extension("eca_doublet._core", ["eca_doublet/_core.pyx"], include_dirs=[np.get_include(), "eca_doublet"],
                depends=["eca_doublet/knn_count.h", "eca_doublet/prep.h"], define_macros=[("NPY_NO_DEPRECATED_API", "NPY_1_17_API_VERSION")],
                extra_compile_args=args, extra_link_args=["-fopenmp"])
setup(ext_modules=cythonize([ext], compiler_directives={"language_level": "3", "boundscheck": False,
                                                        "wraparound": False, "cdivision": True}))
