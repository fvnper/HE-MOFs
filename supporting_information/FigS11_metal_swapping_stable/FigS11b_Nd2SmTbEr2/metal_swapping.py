import os
import numpy as np
import pandas as pd
import csv
from ase import io
from pymatgen.core import Structure
from chgnet.model import CHGNet
from chgnet.model import StructOptimizer
from pymatgen.io.cif import CifParser
from pymatgen.io.vasp import Poscar

filename = "Structure_165_211_fromrelaxed.vasp"
initial_entries = []
with open(filename) as file:
    for line in file:
        print(line)
        initial_entries.append(line)
#print(len(initial_entries))

#print(initial_entries[5].split())
metal_names = initial_entries[5].split()
total_atoms = 0
total_metals = 0
total_metaltype = 4
number_list = initial_entries[6].split()
for i in range(len(number_list)):
    per_atom = int(number_list[i])
    total_atoms = total_atoms + per_atom 
    if ( i < total_metaltype):
        total_metals = total_metals + per_atom
#print(sum(float(initial_entries[6].split())))
print(total_atoms,total_metals)
names_list = []
for i in range(total_metaltype):
    metal_count = int(number_list[i])
    print(metal_count)
    for j in range(metal_count):
        name = metal_names[i] + str(j+1)
        names_list.append(name)
print(names_list)

# save the metal positions in an array 
substring = 'Cartesian'

for i in range(len(initial_entries)):
    if substring in initial_entries[i]:
        number = i  
        print(number)
        
coord_list = []

for i in range(number+1,number+1+total_metals):
    #print(initial_entries[i])
    split = initial_entries[i].split()
    #print(split)
    coord_list.append(split)
    print(coord_list)
    print(split[0],split[1],split[2])
    #new_line[0] = str(float(split[0]))
    #new_line[1] = split[1]
    #new_line[2] = split[2]
    #print(next_line)
    #coord_list.append(new_line)
    #print(coord_list)
print(coord_list)
dict_metals = dict(zip(names_list,coord_list))
print(dict_metals) 

# Mention the eV/unitcell for the homogeneous system
FullCe_energy = -1031.626786
FullNd_energy = -1025.608818
FullEr_energy = -1027.115181
FullTb_energy = -1027.069519
FullSm_energy = -1026.244858
MOF_energy = -1026.589554
Emix_original = MOF_energy - (2*FullNd_energy + 2*FullEr_energy + FullTb_energy + FullSm_energy)/6
Current_lowest_Emix = Emix_original
lowest_emix_filename = "Structure_165_211_fromrelaxed.vasp"
print(Current_lowest_Emix)

def swapping(names_list, filename, dict_metals, coord_list,cycle):
    # start with first metal and calculate its distance with all the other metals 
    metal_swap_strings = []
    emix_lists = []
    
    # create a metal swapping workflow
    #for i in range(2):
    for i in range(len(names_list)):
        central_metal = names_list[i]
        print(central_metal)
        neighbors = []
        for k in range(len(coord_list)):
            if k != i and k > i:
                second_metal = names_list[k]
                #print(second_metal)
                if(central_metal[:2] != second_metal[:2]):
                    #if(central_metal[-1] == second_metal[-1]):
                    list1 = dict_metals[central_metal]
                    list2 = dict_metals[second_metal]
                    array1 = np.zeros((3,),dtype=float)
                    array2 = np.zeros((3,),dtype=float)
                    for j in range(3):
                        array1[j] = float(list1[j])
                        array2[j] = float(list2[j])
                    #print(array1,array2)
                    distance = np.linalg.norm(array1 - array2)
                    #print(distance)
                    if(distance < 30):
                        neighbors.append(second_metal)
        print(neighbors)
        index1 = 8 + names_list.index(central_metal)
        #print(initial_entries[index1])
        #print(names_list.index(central_metal))
    
        # metal swapping the central metal with the neighbouring metals
        #for j in range(2):
        for j in range(len(neighbors)):
            #filename = "Structure_165_211_fromrelaxed.vasp"
            initial_entries = []
            with open(filename) as file:
                for line in file:
                #print(line)
                    initial_entries.append(line)
            swap_metal = neighbors[j]
            #index1 = 8 + names_list.index(central_metal)
            index2 = 8 + names_list.index(swap_metal) 
            initial_entries[index1], initial_entries[index2] = initial_entries[index2], initial_entries[index1]
            #for k in range(len(initial_entries)):
             #   print(initial_entries[k])
            string = central_metal + swap_metal
            print(string)
            file_path = 'Structure_165_211_' + string +'_swap_'+ str(cycle) +'.vasp'

            with open(file_path, 'w') as file:
                for item in initial_entries:
                    file.write(f"{item}")  # Write each item on a new line
    
            np.set_printoptions(precision=4, suppress=True)
            chgnet = CHGNet.load()
            relaxer = StructOptimizer(optimizer_class="BFGS")
            structure = Structure.from_file(file_path)
            #print(structure)
            result = relaxer.relax(structure, verbose=True,fmax = 0.01,relax_cell = False)
            print("Relaxed structure:\n")
            print(result["final_structure"])
            list = result['trajectory'].energies
            last_energy = list[-1]
            energy_unitcell = last_energy/2
            Emix_value = energy_unitcell - (2*FullNd_energy + 2*FullEr_energy + FullTb_energy + FullSm_energy)/6
            emix_lists.append(Emix_value)
            metal_swap_strings.append(string)
            relaxed_string = 'Structure_165_211_' + string + '_swap_' + str(cycle) + '_CHGNETrelax.cif'
            result["final_structure"].to(filename=relaxed_string)
            #parser = CifParser(relaxed_string)
            #structure = parser.parse_structures(primitive=False)[0]
            #poscar = Poscar(structure)
            atoms = io.read(relaxed_string)
            relaxed_string_vasp = 'Structure_165_211_' + string + '_swap_' + str(cycle) + '_CHGNETrelax.vasp'
            #poscar.write_file(relaxed_string_vasp)
            atoms.write(relaxed_string_vasp,format="vasp")
       
    return emix_lists,metal_swap_strings 

for iteration in range(10):
    emix_lists,metal_swap_strings = swapping(names_list,filename,dict_metals,coord_list,iteration)
    emix_array = np.array(emix_lists)
    emix_array = emix_array.reshape(-1,1)
    #print(emix_array)
    print(emix_lists)
    
    #write the two lists of names and emix values into a csv file
    output_file = 'output_' + str(iteration) + '.csv'
    with open(output_file,mode='w',newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['metal_swap_string','Emix_value'])
        for item1,item2 in zip(metal_swap_strings,emix_lists):
              writer.writerow([item1,item2])
 
    # check if any new_emix is lesser than the previous one
    count = 0
    difference = 0
    for i in range(len(emix_lists)):
        if(Current_lowest_Emix > emix_lists[i]):
            difference = abs(Current_lowest_Emix - emix_lists[i])
            Current_lowest_Emix = emix_lists[i]
            lowest_emix_filename = 'Structure_165_211_' + metal_swap_strings[i] + '_swap_' + str(iteration) + '_CHGNETrelax.vasp'
            filename = 'Structure_165_211_' + metal_swap_strings[i] + '_swap_' + str(iteration)+ '_CHGNETrelax.vasp'
            count = count + 1
     
    #if none of the new emix values are lower than the previous then just choose one configuration from the lot with
    #the lowest energy
    if (count == 0):
        lowest_value = min(emix_lists)
        index = emix_lists.index(lowest_value)
        filename = 'Structure_165_211_' + metal_swap_strings[index] + '_swap_' + str(iteration) + '_CHGNETrelax.vasp'
        
    print("The current iteration:",iteration)
    print("Lowest emix value: ", Current_lowest_Emix)
    print("Configuration with minimum emix: ", lowest_emix_filename)
    print("Difference in the old and new emix value: ", difference)
    print("Next configuration to be used for swapping: ",filename)
    
    # With the new file, update the names list and the coord list, also need to convert the direct coordinates to cartesian
    initial_entries = []
    with open(filename) as file:
        for line in file:
            initial_entries.append(line)
            
    metal_names = initial_entries[5].split()
    number_list = initial_entries[6].split()
    names_list = []
    for i in range(total_metaltype):
        metal_count = int(number_list[i])
        for j in range(metal_count):
              name =  metal_names[i] + str(j+1)
              names_list.append(name)
    #print(names_list)
    
    # get the lattice vectors
    x_lattice = initial_entries[2].split()
    y_lattice = initial_entries[3].split()
    z_lattice = initial_entries[4].split()
    x_vector = np.empty(3,dtype='float64')
    y_vector = np.empty(3,dtype='float64')
    z_vector = np.empty(3,dtype='float64')
    print(x_lattice,y_lattice,z_lattice)
    for i in range(3):
        x_vector[i] = x_lattice[i]
        y_vector[i] = y_lattice[i]
        z_vector[i] = z_lattice[i]
    print(x_vector,y_vector,z_vector)

    # save the metal positions in an array 
    substring = 'Cartesian'
    for i in range(len(initial_entries)):
        if substring in initial_entries[i]:
            number = i  
    coord_list = []

    for i in range(number+1,number+1+total_metals):
        #print(initial_entries[i])
        split = initial_entries[i].split()
        #split_vector = np.empty(3,dtype='float64')
        #for k in range(3):
        #    split_vector[k] = split[k]
        #cartesian_x = split_vector[0] * x_vector[0] + split_vector[1] * x_vector[1] + split_vector[2] * x_vector[2]
        #cartesian_y = split_vector[0] * y_vector[0] + split_vector[1] * y_vector[1] + split_vector[2] * y_vector[2]
        #cartesian_z = split_vector[0] * z_vector[0] + split_vector[1] * z_vector[1] + split_vector[2] * z_vector[2]
        #cart_list = [str(cartesian_x),str(cartesian_y),str(cartesian_z)]
        coord_list.append(split)
        #print(coord_list)
        #print(split[0],split[1],split[2])   
    #print(coord_list)
    dict_metals = dict(zip(names_list,coord_list))
    #print(dict_metals)

