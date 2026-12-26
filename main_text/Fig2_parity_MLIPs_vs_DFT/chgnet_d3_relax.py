import torch
import numpy as np
from ase import Atoms
from ase.io import read,write
from chgnet.model import CHGNetCalculator
from ase.calculators.mixing import SumCalculator
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
from ase.optimize import BFGS

energy_lists = []
for i in range(1,27):
    filename = f"{i}_poscar.vasp"
    print(filename)
    atoms = read(filename)
    chgnet_calc = CHGNetCalculator()  # Instantiate your main calculator
    dftd_calc = TorchDFTD3Calculator(device="cpu", damping="bj")

    combined_calc = SumCalculator([chgnet_calc, dftd_calc])
    atoms.calc = combined_calc

    # Standard usage with ASE optimizers
    opt = BFGS(atoms,trajectory='opt.traj',logfile='-')
    opt.run(fmax=0.01,steps=5000)
    final_atoms = read('opt.traj', index=-1)
    relaxed_filename = f"Structure_{i}_CHGNETrelax.vasp"
    write(relaxed_filename, final_atoms,format='vasp')
    final_energy = final_atoms.get_potential_energy()
    print(final_energy)

energies_array = np.array(energy_lists)
energies_array = energies_array.reshape(-1,1)
print(energies_array)
print(energy_lists)
