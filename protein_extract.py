def protein_extract(codons, startcodon, stopcodon):
    protein = []

    for i in range(len(codons)):
        if codons[i] in startcodon:
            for j in range(i, len(codons)):
                protein.append(codons[j])
                if codons[j] in stopcodon:
                    return protein
            return []

    return []
        
print(protein_extract(['ATT','ATG','GCA','CTG','TAA','CTA'],['ATG'],['TAA','TAG']))
print(protein_extract(['TGG','TTG','CCT','TAG','CAG','TGA'],['ATG','TTG'],['TAA','TAG','TGA']))
print(protein_extract(['GAA','TGG','TGG','TCA','TGA','ATT','AGA'],['ATG'],['TAA','TAG','TGA'])) 
print(protein_extract(['CTA','ATG','GTG','GTC','ATG','AAT','TAG','GGT'],['GTG','ATG'],['TAG','TGA']))               
print(protein_extract(['GTT','ATG','TCC','GTA','ACT'],['ATG'],['TAA','TAG','TGA']))
print(protein_extract(['TGC','CAT','TGA','ATT'],['GTG'],['TAA','TAG','TGA']))
print(protein_extract(['TAA','CTT','GTG','GCT','TGC'],['GTG'],['TAA','TAG','TGA']))


'''def protein_extract(codons, startcodon, stopcodon):
    protein = []

    for i in range(len(codons)):
        if codons[i] in startcodon:   # found start
            for j in range(i, len(codons)):
                protein.append(codons[j])

                if codons[j] in stopcodon:  # found stop
                    return protein

            return []  # no stop found

    return []  # no start found'''

'''def composition():
    codons = condons_extract('ATTATGGCACTGTAAGT',0)
    startcodon = 'ATG'
    stopcodon = ['TAA','TAG','TGA']
    return (protein_extrac
t(codons,startcodon,stopcodon))
'''

