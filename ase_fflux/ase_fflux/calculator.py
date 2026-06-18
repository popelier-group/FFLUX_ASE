import atexit
import ctypes
import glob
import os

import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from ase.units import Bohr, Hartree
import importlib.resources as pkg_resources

def _default_lib_path():
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(pkg_dir, 'libfflux.so')

class FfluxProfile:
    """Holds the path to the libfflux.so shared library.

    Parameters
    ----------
    lib_path : str
        Absolute or relative path to ``libfflux.so``.
    """
    def __init__(self, lib_path=None):
        if lib_path is None:
            lib_path = _default_lib_path()
        self.lib_path = os.path.realpath(os.path.expanduser(lib_path))

    @classmethod
    def from_config(cls, cfg, section_name='fflux'):
        lib_path = cfg.get(section_name, 'lib_path', fallback=None)
        return cls(lib_path=lib_path)


class FFLUX(Calculator):
    """ASE calculator for FFLUX (IQA machine-learned force field).

    Uses ``libfflux.so`` via ctypes — no subprocess is spawned.
    ``FFLUX.in`` must be present in the current working directory.

    Parameters
    ----------
    profile : FfluxProfile, optional
        Provides the path to ``libfflux.so``.  Defaults to
        ``FfluxProfile('./libfflux.so')``.
    model_path : str
        Directory containing ``*.model`` kriging files.
    imcon : int
        Periodic-boundary-condition flag (DL_POLY 4 convention:
        0 = no PBC, 1 = cubic, …).
    """

    implemented_properties = ['energy', 'forces']

    def __init__(self, profile=None, model_path='model_krig', imcon=0, **kwargs):
        super().__init__(**kwargs)
        self.profile = profile if profile is not None else FfluxProfile()
        if not model_path.endswith('/'):
            model_path = model_path + '/'
        self.model_path = model_path
        self.imcon = imcon
        self._lib = None
        self._initialized = False
        self._natoms = None

    def _load_lib(self):
        lib = ctypes.CDLL(self.profile.lib_path)

        lib.fflux_initialisation_.argtypes = [
            ctypes.POINTER(ctypes.c_int),   # natoms
            ctypes.POINTER(ctypes.c_int),   # imcon
            ctypes.POINTER(ctypes.c_int),   # length of model path
            ctypes.POINTER(ctypes.c_char),  # model path
        ]
        lib.fflux_initialisation_.restype = None

        lib.fflux_ase_wrapper_.argtypes = [
            ctypes.POINTER(ctypes.c_int),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags='F_CONTIGUOUS'),
            ctypes.POINTER(ctypes.c_double),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags='F_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='F_CONTIGUOUS'),
        ]
        lib.fflux_ase_wrapper_.restype = None

        lib.fflux_finalise_.argtypes = []
        lib.fflux_finalise_.restype = None

        self._lib = lib

    def _initialise(self, atoms):
        if self._lib is None:
            self._load_lib()

        # Append [end] to any model file that is missing it (library parser fix)
        for filepath in glob.glob(os.path.join(self.model_path, '*.model')):
            with open(filepath, 'r+', encoding='utf-8') as f:
                lines = f.read().splitlines()
                if not lines or lines[-1].strip() != '[end]':
                    f.write(('\n' if lines and lines[-1].strip() else '') + '[end]\n')

        natoms = ctypes.c_int(len(atoms))
        imcon = ctypes.c_int(self.imcon)
        model_path_bytes = self.model_path.encode('utf-8')
        n_model_path = ctypes.c_int(len(model_path_bytes))
        ModelPathArray = ctypes.c_char * n_model_path.value
        model_path_c = ModelPathArray(*model_path_bytes)

        self._lib.fflux_initialisation_(
            ctypes.byref(natoms),
            ctypes.byref(imcon),
            ctypes.byref(n_model_path),
            model_path_c,
        )

        self._natoms = natoms
        self._initialized = True
        atexit.register(self._lib.fflux_finalise_)

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        if properties is None:
            properties = ['energy']
        super().calculate(atoms, properties, system_changes)

        if not self._initialized or len(self.atoms) != self._natoms.value:
            self._initialise(self.atoms)

        coords = np.asfortranarray(self.atoms.get_positions().T / Bohr, dtype=np.float64)
        energy = ctypes.c_double()
        forces = np.empty((3, self._natoms.value), dtype=np.float64, order='F')
        cell = np.asfortranarray(
            self.atoms.get_cell().array.T / Bohr, dtype=np.float64
        ).reshape(9, order='F')

        self._lib.fflux_ase_wrapper_(
            ctypes.byref(self._natoms), coords, ctypes.byref(energy), forces, cell
        )

        self.results['energy'] = energy.value * Hartree
        self.results['forces'] = forces.T * (Hartree / Bohr)
