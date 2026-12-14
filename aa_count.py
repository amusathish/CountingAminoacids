#from amino import *
def aa_count(codons_list,genetic_code):
    aacountlist = {}
    for i in range(len(codons_list)):
        if codons_list[i] in genetic_code:
            getgeneticvalue = genetic_code[codons_list[i]]
            if getgeneticvalue in aacountlist:
                aacountlist[getgeneticvalue] += 1
            else:
                aacountlist[getgeneticvalue] = 1

    return aacountlist

       
print(aa_count(['ATG','GTG','GTC','TAG'], {'ATG':'M','TTT':'F','TTC':'F','GTC':'V','GTG':'V','AAC':'N','TAT':'Y'}))
print(aa_count(['ATG','GTG','GTC','TAG'], {'ATG':'M','TTT':'F','TTC':'F','GTG':'V','AAC':'N','TAT':'Y'})  )
print(aa_count(['ATG','TAG','GTC','TTT','TAG'], {'ATG':'M','TTT':'F','TTC':'F','GTC':'V','AAT':'N','AAC':'N','TAT':'Y'}))
print(aa_count(['ATG','TAG','GTC','TTT','TAG'], {'TTC':'F','GTG':'V','AAT':'N','AAC':'N','TAT':'Y'}))
