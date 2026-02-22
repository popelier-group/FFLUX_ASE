from ase.io import read, write
from ase.optimize import BFGS
from fflux_calculator import FFLUX

# Define the atomic structure
atoms = read("input.xyz")

# Assign calculator 
atoms.calc = FFLUX(atoms=atoms,model_path="model_krig")

# Run geometry optimization using BFGS algorithm
optimizer = BFGS(atoms, trajectory='opt.traj', logfile='opt.log')
optimizer.run(fmax=0.01)  # Stop when forces < 0.01 eV/Å

# Save optimized geometry
write('methanol_optimized.xyz', atoms)

# Print final energy and geometry
print("Final energy:", atoms.get_potential_energy())
print("Final positions:\n", atoms.get_positions())
