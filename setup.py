#! /usr/bin/env python

from setuptools import setup

from pathlib import Path
this_directory = Path(__file__).parent
long_description = (this_directory / "README.md").read_text()

setup(name='linretrace',
      version='1.5',
      description='Linear Response Transport Centre',
      long_description=long_description,
      long_description_content_type='text/markdown',
      author='Matthias Pickem',
      author_email='matthias.pickem@gmail.com',
      license='GPLv3',
      packages=['postproc','scattering','structure','structure.generators','structure.symmetries','structure.symmetries.onedim','structure.symmetries.twodim','structure.symmetries.threedim',
                'scripts','scripts.ltb','scripts.lwann','scripts.linspect'],
      python_requires='>=3.10',
      # lower bounds: oldest versions the Python test suite passes with on
      # Python 3.10 and 3.12 (testsuite/constraints-oldest.txt); upper bounds:
      # next major release, untested
      install_requires=['numpy>=1.26,<3','scipy>=1.11.2,<2','h5py>=3.10,<4',
                        'matplotlib>=3.7.3,<4','ase>=3.22,<4','spglib>=2.4,<3'],
      extras_require={'interpolation': ['BoltzTraP2>=26.3,<27']},
      scripts=['laverage','lconfig','ldft','linspect','lprint','ltb','ltb-run','lscat','lwann','lepw']
     )
