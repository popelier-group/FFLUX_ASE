from ase.io import read, write, Trajectory
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.md import MDLogger
import sys
from fflux_calculator import FFLUX
from ase import units

# Define system
atoms = read("input.xyz")
system = "WATER"

atoms.calc = FFLUX(atoms=atoms)
# To apply PBC (once available): 
# atoms.calc = FFLUX(atoms=atoms,imcon=1) where imcon=1 is cubic, others are according to DL_POLY 4 settings. 
# Default is imcon=0, no PBC applied.
# Optionally, the size of the cell can be changed. By default, it is 50x50x50. eg. FFLUX(atoms=atoms,imcom=1,cell=...)

# Initialize velocities at 300 K
temperature = 300  
MaxwellBoltzmannDistribution(atoms, temperature * units.kB)

# Set up Nose-Hoover thermostat (NVT)
timestep = 0.25 * units.fs  
tau = 100 * units.fs
dyn = NoseHooverChainNVT(atoms, timestep=timestep, temperature_K=temperature,tdamp=tau,tchain=3,tloop=1)

traj = Trajectory(filename=system+".traj",atoms=atoms, mode="w", properties=["energy","forces"])

# Print log file
def print_status():
    epot = atoms.get_potential_energy() 
    ekin = atoms.get_kinetic_energy() 
    temp = ekin / (1.5 * units.kB * len(atoms))
    print(f"Temperature: {temp:.1f} K, Potential Energy: {epot:.3f} eV")

dyn.attach(traj.write, interval=1)

dyn.attach(MDLogger(dyn, atoms, system + "-md.log",
                    header=True, stress=False, peratom=False, mode="w"), interval=1)

dyn.run(100)
traj.close()

# Write trajectory
traj_read = Trajectory(filename=system+".traj",mode="r",properties=["energy","forces"])
write(filename=system+"-md.xyz",format="xyz", images=traj_read, append=True)

