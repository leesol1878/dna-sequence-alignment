def read_fasta(file_path):
    sequences = {}
    current_name = None

    with open(file_path, "r") as file:
        for line in file:
            line = line.strip()

            if line.startswith(">"):
                current_name = line[1:]
                sequences[current_name] = ""
            elif line:
                sequences[current_name] += line

    return sequences


if __name__ == "__main__":
    sequences = read_fasta("data/crops_dna_sequence.fasta")

    print("Total sequences:", len(sequences))

    for name, sequence in sequences.items():
        print(name, "- Length:", len(sequence))