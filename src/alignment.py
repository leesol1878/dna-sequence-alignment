
import csv

from scoring import MATCH, MISMATCH, GAP
from dataset import read_fasta


def create_matrix(seq1, seq2):
    rows = len(seq1) + 1
    cols = len(seq2) + 1

    matrix = [[0] * cols for _ in range(rows)]

    # Initialize the first column
    for i in range(1, rows):
        matrix[i][0] = i * GAP

    # Initialize the first row
    for j in range(1, cols):
        matrix[0][j] = j * GAP

    # Fill the dynamic programming matrix
    for i in range(1, rows):
        for j in range(1, cols):
            if seq1[i - 1] == seq2[j - 1]:
                diagonal = matrix[i - 1][j - 1] + MATCH
            else:
                diagonal = matrix[i - 1][j - 1] + MISMATCH

            up = matrix[i - 1][j] + GAP
            left = matrix[i][j - 1] + GAP

            matrix[i][j] = max(diagonal, up, left)

    return matrix


def backtrack(seq1, seq2, matrix):
    i = len(seq1)
    j = len(seq2)

    aligned1 = []
    aligned2 = []

    while i > 0 or j > 0:
        if i > 0 and j > 0:
            if seq1[i - 1] == seq2[j - 1]:
                score = MATCH
            else:
                score = MISMATCH
        else:
            score = None

        if (
            i > 0
            and j > 0
            and matrix[i][j] == matrix[i - 1][j - 1] + score
        ):
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1

        elif i > 0 and matrix[i][j] == matrix[i - 1][j] + GAP:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1

        elif j > 0 and matrix[i][j] == matrix[i][j - 1] + GAP:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    return "".join(reversed(aligned1)), "".join(reversed(aligned2))


def calculate_statistics(aligned1, aligned2):
    markers = ""
    matches = 0
    mismatches = 0
    gaps = 0

    for base1, base2 in zip(aligned1, aligned2):
        if base1 == base2:
            markers += "|"
            matches += 1

        elif base1 != "-" and base2 != "-":
            markers += " "
            mismatches += 1

        else:
            markers += " "
            gaps += 1

    total_positions = matches + mismatches + gaps

    if total_positions > 0:
        identity = (matches / total_positions) * 100
    else:
        identity = 0.0

    return markers, matches, mismatches, gaps, identity


if __name__ == "__main__":
    sequences = read_fasta("data/crops_dna_sequence.fasta")

    names = list(sequences.keys())
    results = []

    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            name1 = names[i]
            name2 = names[j]

            sequence1 = sequences[name1]
            sequence2 = sequences[name2]

            # Build the alignment matrix
            matrix = create_matrix(sequence1, sequence2)

            # Reconstruct the aligned sequences
            aligned1, aligned2 = backtrack(
                sequence1, sequence2, matrix
            )

            # Verify the reconstructed alignment
            assert len(aligned1) == len(aligned2)

            assert aligned1.replace("-", "") == sequence1
            assert aligned2.replace("-", "") == sequence2

            # Get the final alignment score
            score = matrix[-1][-1]

            # Calculate alignment statistics
            markers, matches, mismatches, gaps, identity = (
                calculate_statistics(aligned1, aligned2)
            )

            # Verify the alignment score
            calculated_score = (
                matches * MATCH
                + mismatches * MISMATCH
                + gaps * GAP
            )

            assert calculated_score == score

            # Display the alignment for the selected pair
            if name1 == "Teff_Kuncho" and name2 == "Teff_new_species":
                print("\n--- Detailed Alignment ---")
                print(name1 + ":")
                print(aligned1)
                print("     " + markers)
                print(name2 + ":")
                print(aligned2)

            # Store the comparison results
            results.append({
                "Sequence 1": name1,
                "Sequence 2": name2,
                "Alignment Score": score,
                "Matches": matches,
                "Mismatches": mismatches,
                "Gaps": gaps,
                "Percentage Identity": round(identity, 2)
            })

            print(f"\n{name1} vs {name2}")
            print("Alignment score:", score)
            print("Number of matches:", matches)
            print("Number of mismatches:", mismatches)
            print("Number of gaps:", gaps)
            print(f"Percentage identity: {identity:.2f}%")

    # Save all comparison results to a CSV file
    with open("alignment_results.csv", "w", newline="") as file:
        fieldnames = [
            "Sequence 1",
            "Sequence 2",
            "Alignment Score",
            "Matches",
            "Mismatches",
            "Gaps",
            "Percentage Identity"
        ]

        writer = csv.DictWriter(file, fieldnames=fieldnames)

        writer.writeheader()
        writer.writerows(results)

    print("\nAll comparison results saved to alignment_results.csv")
