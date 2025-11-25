from setuptools import setup, Extension
import numpy

ext = Extension(
    name="_brescount",
    sources=["brescount.c"],
    include_dirs=[numpy.get_include()],
)

setup(
    ext_modules=[ext]
)