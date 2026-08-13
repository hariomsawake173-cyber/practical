from Bio import SeqIO
genome1= SeqIO.read(r"C:\Users\hp\OneDrive\Desktop\sequence1.gb","genbank")
genome2= SeqIO.read(r"C:\Users\hp\OneDrive\Desktop\sequence2.gb","genbank")
length1 = len(genome1.seq)
length2 = len(genome2.seq)

print("Genome 1:", length1)
print("Genome 2:", length2)
print("Difference:", abs(length1 - length2))
def gc_content(sequence):
    sequence = sequence.upper()
    g = sequence.count("G")
    c = sequence.count("C")
    return ((g + c) / len(sequence)) * 100

gc1 = gc_content(genome1.seq)
gc2 = gc_content(genome2.seq)

print("gc1",gc1)
print("gc2",gc2)

#Count Genes
def gene_count(record):
    count = 0

    for feature in record.features:
        if feature.type == "gene":
            count += 1

    return count
print(gene_count(genome1))
print(gene_count(genome2))

#To print gene name location and strand
for feature in genome1.features:
    if feature.type == "gene":
        gene = feature.qualifiers.get("gene", ["Unknown"])[0]
        #This line extracts the gene name.
        #A dictionary of additional information about the feature.
        #.get() searches for the key "gene".
        #Using .get() prevents a KeyError if the "gene" key is missing.

        start = int(feature.location.start)

        end = int(feature.location.end)

        strand = feature.location.strand

        print(gene, start, end, strand) 

#To print gene name location and strand
for feature in genome2.features:
    if feature.type == "gene":
        gene = feature.qualifiers.get("gene", ["Unknown"])[0]
        #This line extracts the gene name.
        #A dictionary of additional information about the feature.
        #.get() searches for the key "gene".
        #Using .get() prevents a KeyError if the "gene" key is missing.

        start = int(feature.location.start)

        end = int(feature.location.end)

        strand = feature.location.strand

        print(gene, start, end, strand) 

#Extract Gene Names
def get_gene_names(record):

    genes = set()

    for feature in record.features:

        if feature.type == "gene":

            gene = feature.qualifiers.get("gene", ["Unknown"])[0]

            genes.add(gene)

    return genes

#compare gene list
genes1 = get_gene_names(genome1)
genes2 = get_gene_names(genome2)

common = genes1.intersection(genes2)
unique1 = genes1 - genes2
unique2 = genes2 - genes1
print(common)

#compare DNA Sequences
#Biopython Align is a Module provides sequence alignment tools.

from Bio import Align

aligner = Align.PairwiseAligner()

score = aligner.score(genome1.seq, genome2.seq)

print(score)

#Find Differences (Simple Example)
#This reports positions where the nucleotides differ. 
# Note that this simple approach only works well 
# when the sequences are already aligned and have the same length.


for i, (a, b) in enumerate(zip(genome1.seq, genome2.seq)):

    if a != b:

        print(i + 1, a, "→", b)

#Save Results to CSV

import pandas as pd

results = {

    "Genome": ["Genome1", "Genome2"],

    "Length": [length1, length2],

    "GC%": [gc1, gc2],

    "Genes": [gene_count(genome1), gene_count(genome2)]

}

df = pd.DataFrame(results)

df.to_csv("report.csv", index=False)
print("Generated CSV")

#Display a Summary

print("========== Genome Comparison ==========")

print("Length Difference:", abs(length1 - length2))

print("GC Difference:", abs(gc1 - gc2))

print("Common Genes:", len(common))

print("Unique Genome1:", len(unique1))

print("Unique Genome2:", len(unique2))

print("Alignment Score:", score)
