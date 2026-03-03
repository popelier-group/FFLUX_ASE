from ase.io import read, write
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from fflux_calculator import FFLUX

# Define the atomic structure
atoms = read("input.xyz")

# Assign calculator 
atoms.calc = FFLUX(atoms=atoms,model_path="model_krig")

# First, run an optimisation 
optimizer = BFGS(atoms, trajectory='opt.traj', logfile='opt.log')
optimizer.run(fmax=0.01)  # Stop when forces < 0.01 eV/Å

vib = Vibrations(atoms)
vib.run()
vib.summary()
