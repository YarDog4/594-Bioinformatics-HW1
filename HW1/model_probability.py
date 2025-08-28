#This file will attempt sequence probability modeling
import math
from collections import defaultdict #stack overflow: https://stackoverflow.com/questions/39503039/dinucleotide-count-and-frequency

# training a multinomail model for each individual nucleotide probabilities

#reads the lambda file
with open('human_mito.fasta', 'r') as h_file:
    human_lines = h_file.readlines()[1:]

#creates the dna array
human_lines = [line.strip() for line in human_lines]
h_dna_lines = "".join(human_lines)

for i, char in enumerate(h_dna_lines):
    h_dna_lines = h_dna_lines.replace('N', 'A')

#length of human genome
length_of_human_seq = len(h_dna_lines)

with open('neander_sample.fasta', 'r') as n_file:
    nea_lines = n_file.readlines()[1:]

#creates the dna array
nea_lines = [line.strip() for line in nea_lines]
n_dna_lines = "".join(nea_lines)

#length of nea genome
length_of_nea_seq = len(n_dna_lines)

# log(probably of A in human genome) times (number of times A appears in Neanderthal genome) +… etc
prob_of_A = h_dna_lines.count('A') / length_of_human_seq
prob_of_T = h_dna_lines.count('T') / length_of_human_seq
prob_of_C = h_dna_lines.count('C') / length_of_human_seq
prob_of_G = h_dna_lines.count('G') / length_of_human_seq

#Log probability (multinomial)
multinomial = (math.log(prob_of_A) * n_dna_lines.count('A')) + (math.log(prob_of_T) * n_dna_lines.count('T')) + (math.log(prob_of_C) * n_dna_lines.count('C')) + (math.log(prob_of_G) * n_dna_lines.count('G'))
print("Log probability of the Neanderthal sequence using the multinomial model: ", round(multinomial, 10))

# training a third-order Markov model
triplet_counts_human = defaultdict(int)
quadruplet_counts_human = defaultdict(int)

#calcualte markov prob for human genome
for i in range(length_of_human_seq - 3):
    triplet_counts_human[h_dna_lines[i:i+3]] += 1
    quadruplet_counts_human[h_dna_lines[i:i+4]] += 1

transitions = {}
for key, value in sorted(triplet_counts_human.items()):
    if value > 0:
        transitions[key] = {}
        for j in 'ACGT':
            quad = key + j
            prob_of_nucleotide = quadruplet_counts_human[quad] / value
            transitions[key][j] = prob_of_nucleotide

#calculate count for neanderthal genome
triplet_counts_nea = defaultdict(int)
quadruplet_counts_nea = defaultdict(int)

for i in range(length_of_nea_seq - 3):
    triplet_counts_nea[n_dna_lines[i:i+3]] += 1
    quadruplet_counts_nea[n_dna_lines[i:i+4]] += 1

nea_counts = {}
for tri, count in sorted(triplet_counts_nea.items()):
    nea_counts[tri] = {}
    for j in 'ACGT':
        quad = tri + j
        num_of_nucleotide = quadruplet_counts_nea[quad] 
        nea_counts[tri][j] = num_of_nucleotide

#calculating the log prob with markov
#do the multinomial probability of the first 3 Neanderthal sequence
multi_markov = math.log((h_dna_lines.count("C") / length_of_human_seq)) + math.log((h_dna_lines.count("C") / length_of_human_seq)) + math.log((h_dna_lines.count("A") / length_of_human_seq))

markov = 0
for key, value in nea_counts.items():
    for j in 'ACGT':
        markov += (math.log(transitions[key][j]) * nea_counts[key][j])

total_for_markov = multi_markov + markov

print("Log probability of the Neanderthal sequence using third-order Markov: " , round(total_for_markov, 10))
