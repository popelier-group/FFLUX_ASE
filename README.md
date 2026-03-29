# FFLUX interface for the Atomic Simulation Environment (ASE)

The repository includes a pre-compiled shared library, libfflux.so, a Calculator for ASE, fflux_calculator.py, and examples for running simulations.

The shared library was compiled using gfortran (GCC 13.3.0) with OpenMP support.

## Usage 

### Inputs

The required inputs are an xyz, the model files, and the FFLUX.in containing optional settings and the model assignment (required). The FFLUX.in can be written using the setup.py script based on the model files and the xyz.

### Running

To run, the shared library (libfflux.so) as well as the fflux_calculator.py need to be in the current working directory. Examples are given for running MD, metadynamics, geometry optimisation and vibrational frequency calculations.
