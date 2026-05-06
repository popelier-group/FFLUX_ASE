import numpy as np
import ctypes
import atexit
import glob
import os
from ase.units import Hartree, Bohr
from ase.calculators.calculator import Calculator, all_changes

Ha2eV = 1*Hartree #27.211386245988
Bohr2ANG = 1*Bohr #0.529177210903

# Load the shared library
lib = ctypes.CDLL("./libfflux.so")

# Initialise 
lib.fflux_initialisation_.argtypes = [ctypes.POINTER(ctypes.c_int), # natoms
                                      ctypes.POINTER(ctypes.c_int), # imcon
                                      ctypes.POINTER(ctypes.c_int), # lenght of model path
                                      ctypes.POINTER(ctypes.c_char)] # model path

lib.fflux_initialisation_.restype = None

# Pass the geometry, cell, energy and forces
lib.fflux_ase_wrapper_.argtypes = [
    ctypes.POINTER(ctypes.c_int),  # natoms 
    np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="F_CONTIGUOUS"),  # coords
    ctypes.POINTER(ctypes.c_double), # energy 
    np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="F_CONTIGUOUS"),   # forces 
    np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="F_CONTIGUOUS") #cell
]
lib.fflux_ase_wrapper_.restype = None

# Deallocate 
lib.fflux_finalise_.argtypes = []
lib.fflux_finalise_.restype = None

class FFLUX(Calculator):
    implemented_properties = ['energy', 'forces']

    def __init__(self, atoms=None, imcon=0, cell=None, model_path="model_krig", **kwargs):
        super().__init__(**kwargs)
        if atoms is None:
            raise ValueError("FFLUX needs an Atoms object at construction to initialise natoms.")

        if not model_path.endswith("/"):
            model_path = model_path + "/"

        # --- FIX 1: Update model files in the user-specified directory ---
        for filepath in glob.glob(os.path.join(model_path, "*.model")):
            with open(filepath, "r+", encoding="utf-8") as f:
                lines = f.read().splitlines()
                if not lines or lines[-1].strip() != "[end]":
                    f.write(("\n" if lines and lines[-1].strip() else "") + "[end]\n")

        self._natoms = ctypes.c_int(len(atoms))
        self._imcon = ctypes.c_int(imcon) 
        # model path 
        self.model_path_bytes = model_path.encode("utf-8")
        self.n_model_path = ctypes.c_int(len(self.model_path_bytes))

        ModelPathArray = ctypes.c_char * self.n_model_path.value
        self.model_path_c = ModelPathArray(*self.model_path_bytes)

        lib.fflux_initialisation_(ctypes.byref(self._natoms), ctypes.byref(self._imcon), ctypes.byref(self.n_model_path), self.model_path_c)

        atexit.register(lib.fflux_finalise_)

    def calculate(self, atoms=None, properties=['energy'], system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)

        coords = np.asfortranarray(atoms.get_positions().T / Bohr2ANG, dtype=np.float64)

        energy = ctypes.c_double()
        forces = np.empty((3, self._natoms.value), dtype=np.float64, order='F')

        cell = atoms.get_cell().array
        cell = np.asfortranarray(cell.T / Bohr2ANG, dtype=np.float64)
        cell = cell.reshape(9, order='F')
           
        lib.fflux_ase_wrapper_(ctypes.byref(self._natoms), coords, ctypes.byref(energy), forces, cell)

        self.results['energy'] = energy.value * Ha2eV
        self.results['forces'] = forces.T * (Ha2eV / Bohr2ANG)
