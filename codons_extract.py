
def codons_extract(dnasequence,frame):
    codons = []
    i = frame
    while i + 3 <= len(dnasequence):
        codons.append(dnasequence[i:i+3])
        i += 3
    '''for i in dnasequence:
        codons.append(dnasequence[i:i+3])
        i += 3
        if len(codons) == 3:
            codons.append(codons)'''
    return codons

print(codons_extract('ATTATGGCACTGTAAGT',0))
print(codons_extract('ATGGTTGCCTTAGCAGTGAG',1))
print(codons_extract('GAATGGTGGTCATGAATTAGA',2))
