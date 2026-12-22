MATCH = 2
MISMATCH = -1
GAP = -2


def score_alignment(seq1, seq2):
    if len(seq1) != len(seq2):
        raise ValueError("Aligned sequences must have equal lengths")

    score = 0

    for base1, base2 in zip(seq1, seq2):
        if base1 == "-" or base2 == "-":
            score += GAP
        elif base1 == base2:
            score += MATCH
        else:
            score += MISMATCH

    return score


if __name__ == "__main__":
    print("Match score:", score_alignment("A", "A"))
    print("Mismatch score:", score_alignment("A", "T"))
    print("Gap score:", score_alignment("G", "-"))
    print("Alignment score:", score_alignment("ACGT", "AC-T"))