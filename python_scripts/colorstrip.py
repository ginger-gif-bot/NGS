import os
from Bio import SeqIO

header = "DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tResistance Status\nCOLOR\t#ff0000\n\nDATA\n"


gene_list = ["rpoB","katG","gyrA"]
os.makedirs(os.path.join("results","itol"),exist_ok=True)
for gene in gene_list:
    path = os.path.join("results","itol",f"{gene}_colorstrip.txt")
    seq_path = os.path.join("results","cds_seq","combined_files",f"{gene}_combined.fasta")
    with open(path,"w") as f:
        f.write(header)
        for rec in SeqIO.parse(seq_path,"fasta"):
            if rec.id.startswith("S_"):
                color = "#ee1dc4"
            elif rec.id.startswith("R_"):
                color = "#e1c62f"
            else:
                color = "#000000"
            f.write(f"{rec.id}\t{color}\n")