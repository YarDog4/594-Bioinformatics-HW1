#This code file calculates nucleotide and dinucleotide frequencies

from collections import defaultdict #stack overflow: https://stackoverflow.com/questions/39503039/dinucleotide-count-and-frequency

#reads the lambda file
with open('lambda.fasta', 'r') as file:
    lines = file.readlines()[1:]

#creates the dna array
lines = [line.strip() for line in lines]
dna_lines = "".join(lines)

length_of_seq = len(dna_lines)

#counts the individual nucleotides
num_of_A = dna_lines.count('A')
num_of_T = dna_lines.count('T')
num_of_C = dna_lines.count('C')
num_of_G = dna_lines.count('G')

#calculate the frequencies of each nucleotide
freq_of_A = num_of_A / length_of_seq
freq_of_T = num_of_T / length_of_seq
freq_of_C = num_of_C / length_of_seq
freq_of_G = num_of_G / length_of_seq

#dinucleotide calculations
dinucleotide_counts = defaultdict(int)

for i in range(length_of_seq - 1):
    dinucleotide_counts[dna_lines[i:i + 2]] += 1

#printing
print("Nucleotide Frequency")
print("Frequency of A: " , round(freq_of_A, 15))
print("Frequency of C: " , round(freq_of_C, 15))
print("Frequency of G: " , round(freq_of_G, 15))
print("Frequency of T: " , round(freq_of_T, 15))
print("\n")
print("Dinucleotide Frequency")

for key, value in sorted(dinucleotide_counts.items()):
    results = f"The frequency of {key} is {(value/length_of_seq):.15f}"
    print(results)


