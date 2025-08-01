from setuptools import setup, find_packages

setup(
    name="AquiPy",
    version="0.0.5",
    description="A python package to characterize aquifers with spectral analysis of hydrogeological time series.",
    author="Timo Houben",
    author_email="timo.houben@ufz.de",
    packages=find_packages(exclude=["tests*", "docs*"]),
    license="GPL3",
)
