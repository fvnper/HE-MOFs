from pymatgen.io.vasp import Vasprun

vasprun = Vasprun("vasprun.xml")
bandstructure = vasprun.get_band_structure()
gap = bandstructure.get_band_gap()["energy"]
print("Bandgap from vasprun:", gap)
