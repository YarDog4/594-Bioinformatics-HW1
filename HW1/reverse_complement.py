#This file computes the reverse complement of the lambda.fasta file

with open('lambda.fasta', 'r') as file:
    lines = file.readlines()[1:]
    with open('lambda.rev.fasta', 'w') as file:
        file.write('>reversed')
        for i in lines:
            old_chars = "ACTG"
            new_chars = "TGAC"
            tab = str.maketrans(old_chars, new_chars)
            reverse_compliment = (i.translate(tab)[::-1])
            file.write(reverse_compliment)
        

        