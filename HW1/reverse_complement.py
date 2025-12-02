#This file computes the reverse complement of the lambda.fasta file

with open('lambda.fasta', 'r') as file:
    lines = file.readlines()

    header = lines[0].strip()
    sequence = "".join(lines[1:])
    sequence = sequence.replace("\n", "") #remove line breaks
    
    old_chars = "ACTG"
    new_chars = "TGAC"
    tab = str.maketrans(old_chars, new_chars)
    reverse_compliment = sequence.translate(tab)[::-1]


    with open('lambda.rev.fasta', 'w') as file:
        file.write('>reversed ' + header + '\n')
        for i in range(0, len(reverse_compliment), 70):
            file.write(reverse_compliment[i: i + 70] + '\n')
        

        