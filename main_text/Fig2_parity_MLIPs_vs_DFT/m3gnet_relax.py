import glob
import numpy as np
from pymatgen.core import Structure

from m3gnet.models import Relaxer

np.set_printoptions(precision=4, suppress=True)
relaxer = Relaxer()  # default pre-trained model and optimizer (FIRE)

energy_lists = []
filenames = sorted(glob.glob("structures/*_initial.vasp"))
for filename in filenames:
  print(filename)
  structure = Structure.from_file(filename)
  result = relaxer.relax(structure, verbose=True, fmax = 0.01, steps=1000000)
  print("Relaxed structure:\n")
  print(result["final_structure"])
  last_energy = float(result["trajectory"].energies[-1])
  energy_lists.append(last_energy)
  relaxed_filename = filename.replace("_initial.vasp", "_M3GNet_relaxed.cif")
  result["final_structure"].to(filename=relaxed_filename)

energies_array = np.array(energy_lists)
energies_array = energies_array.reshape(-1,1)
print(energies_array)
print(energy_lists)

np.savetxt("M3GNet_energies.csv", energies_array, delimiter = ",")
