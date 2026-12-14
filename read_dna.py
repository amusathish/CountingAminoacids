'''def read_dna(seq,filepath):
    FASTAfile = open(filepath,"r")
    fastadata= FASTAfile.read().split(">")
    dnaseq =""
    for line in fastadata:         
         if line.startswith(seq):
             dnaseq = line[len(seq):].replace("\n", "")
             #print(dnaseq)   
    FASTAfile.close()    
    #print("here final ",dnaseq)   
    return dnaseq.upper()     
    
        
'''   

def read_dna(seq,filepath):
    myfile = open(filepath,"r")
    #lines = myfile.readline()
    result = ""
    seqFound = False
    found = False
    
    for line in myfile:
        line = line.strip()
        
        if line.startswith('>'):
            if line[1:].strip() == seq:
                found = True 
                if (found == True and seqFound == True):
                    break
                else:
                    seqFound = True             
            else:
                found = False
                if (found == False and result != ""):
                    break
        elif found:
           result += line.strip().upper() 
        
    myfile.close()
    return result


'''
def read_dna(identifier: str, file_path: str):
    with open(file_path, 'r') as fasta_file:
        file_data = fasta_file.read()
    split_data = file_data.split('>')
    dna_seq = ""
    for entry in split_data:
        if entry.startswith(identifier):
            dna_seq = entry[len(identifier):].replace("\n", "")
    print(dna_seq.upper())
    return dna_seq.upper()
'''


print(read_dna('SEQUENCE_22',r'C:\\examples\\example2.fna'))
print(read_dna('first sequence','examples/example1.fna'))
print(read_dna('second sequence','examples/example1.fna'))
print(read_dna('third sequence','examples/example1.fna'))
print(read_dna('SEQUENCE_1','examples/example2.fna'))
print(read_dna('SEQUENCE_1','examples/example3.fna'))
print(read_dna('SEQUENCE_2','examples/example2.fna'))
print(read_dna('SEQUENCE_2','examples/example3.fna'))
print(read_dna('SEQUENCE_3','examples/example3.fna'))
print(read_dna('seq','examples/gibberish.fna'))