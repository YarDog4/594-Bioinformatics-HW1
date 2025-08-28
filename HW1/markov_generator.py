#This code will generate a synthetic DNA sequence of 20000 bases

import numpy as np
from collections import defaultdict #stack overflow: https://stackoverflow.com/questions/39503039/dinucleotide-count-and-frequency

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

# log(probably of A in human genome) times (number of times A appears in Neanderthal genome) +… etc
prob_of_A = h_dna_lines.count('A') / length_of_human_seq
prob_of_T = h_dna_lines.count('T') / length_of_human_seq
prob_of_C = h_dna_lines.count('C') / length_of_human_seq
prob_of_G = h_dna_lines.count('G') / length_of_human_seq

#TESTING OUT THE DINUCLEOTIDE FRQUENCIES
#I want to see how the frequency of dinucleotides match
#dinucleotide calculations
dinucleotide_counts = defaultdict(int)

for i in range(length_of_human_seq - 1):
    dinucleotide_counts[h_dna_lines[i:i + 2]] += 1

for key, value in sorted(dinucleotide_counts.items()):
    results = f"The frequency of {key} is {(value/length_of_human_seq):.15f}"
    # print(results)

#generate first three with multinomial model
dna_nucleotides = ['A', 'C', 'G', 'T']
weights = [prob_of_A, prob_of_C, prob_of_G, prob_of_T]

dna_string = []

for _ in range(3):
    dna_string.append(np.random.choice(dna_nucleotides, p=weights))

# cleaning up the array
dna_string = [i.strip(' ') for i in dna_string ]

#now generate the rest of the string with the markov model
# training a third-order Markov model
triplet_counts_human = defaultdict(int)
quadruplet_counts_human = defaultdict(int)

#calcualte markov prob for human genome
for i in range(length_of_human_seq - 3):
    triplet_counts_human[h_dna_lines[i:i+3]] += 1
    quadruplet_counts_human[h_dna_lines[i:i+4]] += 1

transitions = {}
for tri, count in sorted(triplet_counts_human.items()):
    if count > 0:
        transitions[tri] = {}
        for j in 'ACGT':
            quad = tri + j
            prob_of_nucleotide = quadruplet_counts_human[quad] / count
            transitions[tri][j] = prob_of_nucleotide

total_sequence = 20000
while len(dna_string) < total_sequence:
    last_three = "".join(dna_string[-3:])
    probabilities = transitions.get(last_three)
    #if the three doesn't exsist, then I use the multinomial percentages to guess the next value
    if probabilities is None:
        dna_string.append(np.random.choice(dna_nucleotides, p=weights))
    m_weights = [probabilities[b] for b in 'ACGT']
    dna_string.append(np.random.choice(dna_nucleotides, p=m_weights))

#TESTING DINUCLEOTIDE FRQUENCIES... 
#I want to see how the frequency of dinucleotides match
#dinucleotide calculations
dna_string_test= ''.join(dna_string) if isinstance(dna_string, list) else dna_string #chatgpt to make the list standard

dinucleotide_counts_test = defaultdict(int)

# print(dna_string_test)
for i in range(len(dna_string_test) - 1):
    dinucleotide_counts_test[dna_string_test[i:i + 2]] += 1

for key, value in sorted(dinucleotide_counts_test.items()):
    results = f"The frequency of {key} is {(value/len(dna_string_test)):.15f}"
    # print(results)

#now, write to a file
#wanted to match the file with the previously downloaded genomes
#used ChatGPT to figure out how to splice the array into 70 characters
with open('markov_simulated.fasta', 'w') as file:
    for i in range(0, len(dna_string), 70):
        line = ''.join(dna_string[i:i+70])
        file.write(line + '\n')


