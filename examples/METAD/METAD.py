from ase import units
from ase.io import read,write,Trajectory
from xtb.ase.calculator import XTB
from ase.md.langevin import Langevin
from plumed_calculator import Plumed
from ase.parallel import world
from fflux_calculator import FFLUX

# Define system
atoms = read("methanol.xyz")
system = "METHANOL"

fflux_calc = FFLUX(atoms=atoms,model_path="model_krig")

timestep = 1.0 * units.fs
ps = 1000 * units.fs

# Plumed settings
setup = [f"UNITS LENGTH=A TIME={1/ps} ENERGY={units.mol/units.kJ}",
         "GROUP ATOMS=4,1,5,6 LABEL=g1",
         "t: TORSION ATOMS=g1",
         "METAD ARG=t SIGMA=0.20 PACE=250 HEIGHT=0.25 " +
         "BIASFACTOR=5 FILE=HILLS"]

# Define trajectory object
traj = Trajectory(filename=f"{system}.traj",atoms=atoms, mode="w", properties=["energy","forces"])

# Attach Plumed calculator to atoms object
atoms.calc = Plumed(calc=fflux_calc,
                    input=setup,
                    timestep=timestep,
                    atoms=atoms,
                    log=f"{system}-300K.log",
                    restart = False,
                    kT=0.043)

# Define dynamic object
dyn = Langevin(atoms=atoms, 
               timestep=1.0*units.fs, 
               temperature_K=300.0, 
               friction=0.01/units.fs,
               logfile = f"{system}-mtd-langevin-300K.log")

# Attach trajectory
dyn.attach(traj.write, interval=50)

# Run dynamic
dyn.run(1000000)
traj.close()

# Write trajectory
traj_read = Trajectory(filename=f"{system}.traj",mode="r",properties=["energy","forces"])
write(filename=f"{system}-mtd-langevin-300K.xyz",format="xyz", images=traj_read, append=True)
