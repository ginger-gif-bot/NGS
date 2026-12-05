import os
from Bio import SeqIO
from glob import glob

# Three sequential checks on the extracted CDS files:
#   1. Reading frame check — flags and moves sequences not divisible by 3
#   2. Duplicate file check — confirms no sample appears twice per gene
#   3. Group identification — reports whether excluded samples were sensitive or resistant

gene_list = ["rpoB","katG","gyrA"]

# --- 1. Reading frame check ---
count = 0
excluded = {}
for gene in gene_list:
    path = glob(os.path.join("results","cds_seq",gene,"*.fasta"))
    for files in path:
        record = SeqIO.read(files,"fasta")
        if len(record.seq)%3 != 0:
            print(f"Frame Issue: {files}")
            if gene not in excluded:
                excluded[gene] = []
            excluded[gene].append(files)
        else:
            count +=1
print(f"{count} files OK")

# To move the files with sequence length not divisible by 3 into another folder

for gene,file_list in excluded.items():
    excluded_dir = os.path.join("results","cds_seq",gene,f"excluded_{gene}")
    os.makedirs(excluded_dir,exist_ok=True)
    for files in file_list:
        filename = os.path.basename(files)
        destination = os.path.join(excluded_dir,filename)
        os.rename(files,destination)
        print(f"Moved {filename} -> {excluded_dir}")


# --- 2. Duplicate file check ---
id_list = {}
for gene in gene_list:
    path = glob(os.path.join("results","cds_seq",gene,"*.fasta"))
    for files in path:
        id = os.path.basename(files)
        id = id.replace(f"_{gene}","")
        if gene not in id_list:
            id_list[gene] = []
        id_list[gene].append(id)

for gene, ids in id_list.items():
    if len(ids) == len(set(ids)):
        print(f"{gene}: no duplicates found")
    else:
        duplicates = [x for x in ids if ids.count(x) > 1]
        print(f"{gene}: duplicates found -> {duplicates}")

# --- 3. Group identification for excluded samples ---
with open(os.path.join("metadata","sensitive_ids.txt"),"r") as f:
    sensitive_ids = set(f.read().splitlines())

with open(os.path.join("metadata","resistant_ids.txt"),"r") as f:
    resistant_ids =  set(f.read().splitlines())

excluded_grp = []
for gene in gene_list:
    path = glob(os.path.join("results","cds_seq",gene,f"excluded_{gene}","*.fasta"))
    for files in path:
        id = os.path.basename(files)
        id = id.replace(f"_{gene}","")
        id = id.replace(f".fasta","")
        if id in sensitive_ids:          
            excluded_grp.append({gene:{"sensitive":id}})
        else:
            excluded_grp.append({gene:{"resistant":id}})
            
print(excluded_grp)