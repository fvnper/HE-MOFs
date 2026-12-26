import numpy as np
from pymatgen.core import Structure

from chgnet.model import CHGNet

np.set_printoptions(precision=4, suppress=True)
chgnet = CHGNet.load()

from chgnet.model import StructOptimizer
relaxer = StructOptimizer(optimizer_class="BFGS")

energy_lists = []
for i in range(1,121):
  filename = f"Structure_{i}.vasp"
  print(filename)
  structure = Structure.from_file(filename)
  #print(structure)
  result = relaxer.relax(structure, verbose=True,fmax = 0.01)
  print("Relaxed structure:\n")
  print(result["final_structure"])
  list = result['trajectory'].energies
  last_energy = list[-1]
  energy_lists.append(last_energy)
  relaxed_filename = f"Structure_{i}_CHGNETrelax.cif"
  result["final_structure"].to(filename=relaxed_filename)

energies_array = np.array(energy_lists)
energies_array = energies_array.reshape(-1,1)
print(energies_array)
print(energy_lists)

np.savetxt("Ce1Nd1Tb1Sm3.csv", energies_array, delimiter = ",")
