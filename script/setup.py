from setuptools import setup
from Cython.Build import cythonize

setup(
    ext_modules = cythonize("nick_hash.pyx")
)
