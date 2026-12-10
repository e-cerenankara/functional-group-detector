def functional_groups(file):
    with open(file) as f:
        lines = f.readlines()
    
    molecules = []
    molecule_lines = []
    
    for line in lines:
        if line.strip() == "$$$$":
            if molecule_lines:
                molecules.append(molecule_lines)
            molecule_lines = []
        else:
            molecule_lines.append(line)
    
    for molecule in molecules:
        source_chem_name = ""
        for line_number, line in enumerate(molecule):
            if ">  <Source_ChemicalName" in line:
                source_chem_name = molecule[line_number + 1].strip()
                break
        
        n_atoms = int(molecule[3].split()[0])
        n_bonds = int(molecule[3].split()[1])

        atom_symbol = []
        index = 4
        for atom_index in range(n_atoms):
            parts = molecule[index].split()
            atom_symbol.append(parts[3])
            index += 1
        
        a_neighbours = []
        for number in range(n_atoms):
            a_neighbours.append([])
        bond = []
        for number in range(n_atoms):
            row = []
            for number2 in range(n_atoms):
                row.append(0)
            bond.append(row)
        for b_index in range(n_bonds):
            line = molecule[index + b_index]
            items = line.split()
            atom1 = int(items[0]) - 1
            atom2 = int(items[1]) - 1
            b_order = int(items[2])
            a_neighbours[atom1].append(atom2)
            a_neighbours[atom2].append(atom1)
            bond[atom1][atom2] = b_order
            bond[atom2][atom1] = b_order
        
        group_oh = []
        for oh in range(n_atoms):
            atom = atom_symbol[oh]
            
            if atom == "O":
                if len(a_neighbours[oh]) == 1:
                    neighbour = a_neighbours[oh][0]
                    if bond[oh][neighbour] == 1:
                        group_oh.append(oh)
        
        group_so = []
        for so in range(n_atoms):
            atom = atom_symbol[so]
            
            if atom == "S":
                for neighbour in a_neighbours[so]:
                    if atom_symbol[neighbour] == "O":
                        if bond[so][neighbour] == 2:
                            group_so.append(so)
                            break
        
        group_nco = []
        for nco in range(n_atoms):
            atom = atom_symbol[nco]
            
            if atom == "N":
                non_h_neighbours = []
                for neighbour in a_neighbours[nco]:
                    if atom_symbol[neighbour] != "H":
                        non_h_neighbours.append(neighbour)
                
                if len(non_h_neighbours) == 3:
                    for c_neighbour in non_h_neighbours:
                        if atom_symbol[c_neighbour] == "C":
                            for o_neighbour in a_neighbours[c_neighbour]:
                                if atom_symbol[o_neighbour] == "O":
                                    if bond[c_neighbour][o_neighbour] == 2:
                                        group_nco.append(nco)
                                        break
        
        group_nhco = []
        for nhco in range(n_atoms):
            atom = atom_symbol[nhco]
            
            if atom == "N":
                non_h_neighbours = []
                for neighbour in a_neighbours[nhco]:
                    if atom_symbol[neighbour] != "H":
                        non_h_neighbours.append(neighbour)
                
                if len(non_h_neighbours) == 2:
                    for c_neighbour in non_h_neighbours:
                        if atom_symbol[c_neighbour] == "C":
                            for o_neighbour in a_neighbours[c_neighbour]:
                                if atom_symbol[o_neighbour] == "O":
                                    if bond[c_neighbour][o_neighbour] == 2:
                                        group_nhco.append(nhco)
                                        break
        
        group_nh2 = []
        for nh2 in range(n_atoms):
            atom = atom_symbol[nh2]
            
            if atom == "N":
                non_h_count = 0
                for neighbour in a_neighbours[nh2]:
                    if atom_symbol[neighbour] != "H":
                        non_h_count += 1
                
                if non_h_count == 1:
                    group_nh2.append(nh2)
        
        group_o = []
        for o in range(n_atoms):
            atom = atom_symbol[o]
            
            if atom == "O":
                non_h_count = 0
                for neighbour in a_neighbours[o]:
                    if atom_symbol[neighbour] != "H":
                        non_h_count += 1
                if non_h_count == 2:
                    group_o.append(o)
        
        print("*" * 30)
        print(f"{source_chem_name}:")
        print(f" -OH: {len(group_oh)}")
        print(f" -S=O: {len(group_so)}")
        print(f" -N-C=O: {len(group_nco)}")
        print(f" -NH-C=O: {len(group_nhco)}")
        print(f" -NH2: {len(group_nh2)}")
        print(f" -O-: {len(group_o)}")
        print(" ")

if __name__ == "__main__":
    functional_groups("sample.sdf")