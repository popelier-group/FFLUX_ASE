from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase.md.nose_hoover_chain import NoseHooverChainNVT
from ase.md.velocitydistribution import thermalize_momenta
from ase.md import MDLogger
from ase import units

from ase_fflux.calculator import FFLUX, FfluxProfile

# --- System ---
system = "WATER"
atoms = read("water.xyz")

# --- Calculator ---
calc = FFLUX(
    profile=FfluxProfile(),
    model_path='model_krig/',
    imcon=0,
)
atoms.calc = calc

# --- Initial velocities ---
thermalize_momenta(atoms, temperature_K=300)

# --- Dynamics ---
timestep = 0.25 * units.fs
dyn = NoseHooverChainNVT(
    atoms,
    timestep=timestep,
    temperature_K=300,
    tdamp=100 * units.fs,
    tchain=3,
    tloop=1,
)

# --- Output ---
traj = Trajectory(system + ".traj", mode="w", atoms=atoms,
                  properties=["energy", "forces"])
dyn.attach(traj.write, interval=1)
dyn.attach(
    MDLogger(dyn, atoms, system + "-md.log",
             header=True, stress=False, peratom=False, mode="w"),
    interval=1,
)

# --- Run ---
dyn.run(1000)
traj.close()

# --- Convert to xyz ---
traj_read = Trajectory(system + ".traj", mode="r")
write(system + "-md.xyz", list(traj_read), format="xyz")
