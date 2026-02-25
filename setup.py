import glob
import re
from ase.io import read

atoms = read("water.xyz")

model_files = glob.glob("model_krig/*iqa*")
natoms = len(atoms)

systems = {}
pattern = re.compile(r"(.+)_iqa_(.+)\.model$", re.IGNORECASE)
for path in model_files:
    fname = path.split("/")[-1]
    m = pattern.match(fname)
    if not m:
        continue
    system = m.group(1)
    atom_label = m.group(2)
    systems.setdefault(system, []).append(atom_label)

label_pat = re.compile(r"^([A-Za-z]+)(\d+)$")
def sort_key_label(lbl):
    mm = label_pat.match(lbl)
    if mm:
        return (int(mm.group(2)), mm.group(1))
    return (10**9, lbl)

header = f"{system}"
header += "\n\n"
header += "# Write IQA_ENERGIES and IQA_FORCES files. Default: false\n"
header += "#print energy\n"
header += "#print force\n\n"
# Not yet implemented
#header += "# Ewald electrostatics L1-L5\n"
#header += "#ewald L3\n"
#header += "# Set electrostatics cutoff radius\n"
#header += "#cut dipole 12.0\n"
#header += "#cut quadrupole 12.0\n\n"

system_keys = sorted(systems.keys())

assign_lines = []
counter = 1
for system in system_keys:
    atom_labels = systems[system]

    # remove duplicates
    atom_labels = list(dict.fromkeys(atom_labels))

    atom_labels.sort(key=sort_key_label)

    stride = len(atom_labels)            # number of atoms per model for this system
    if stride == 0:
        continue
    n_molecules = natoms // stride
    for i, atom_label in enumerate(atom_labels, start=1):
        start = i
        end = start + stride * (n_molecules - 1)
        assign_lines.append(f"{counter} {system}_{atom_label} {start} {stride} {end}")
        counter += 1

with open("FFLUX.in", "w") as fh:
    fh.write(header)
    fh.write("[model assignment]\n")
    fh.write("\n".join(assign_lines) + "\n")

print("FFLUX.in written")
