from __future__ import annotations

from pathlib import Path

from setuptools import Extension, setup

try:
    import pybind11
except Exception as e:  # pragma: no cover
    raise SystemExit(
        "pybind11 is required to build the C++ beta engine. Install with: pip install pybind11"
    ) from e


def get_numpy_include():
    import numpy

    return numpy.get_include()


ext_modules = [
    Extension(
        name="cometh.scripts_beta.cpp_beta_engine._beta_engine",
        sources=["cometh/scripts_beta/cpp_beta_engine/beta_engine.cpp"],
        include_dirs=[pybind11.get_include(), get_numpy_include()],
        language="c++",
        extra_compile_args=["-O3", "-std=c++17"],
        libraries=["z"],
    )
]

readme = ""
readme_path = Path(__file__).parent / "README.md"
if readme_path.exists():
    readme = readme_path.read_text(encoding="utf-8")

setup(
    name="cometh-beta-engine",
    version="0.1.0",
    description="C++ accelerated beta-from-mHap engine for cometh/scripts_beta",
    long_description=readme,
    long_description_content_type="text/markdown",
    packages=["cometh", "cometh.scripts_beta", "cometh.scripts_beta.cpp_beta_engine"],
    package_dir={"": "."},
    ext_modules=ext_modules,
    zip_safe=False,
)
