from collections import Counter
from math import log2

def sp_score(alignment, match=2, mismatch=-1, gap=-2):
    """Sum-of-pairs score. alignment = list of equal-length strings."""
    total = 0
    n = len(alignment)
    for col in range(len(alignment[0])):
        for i in range(n):
            for j in range(i + 1, n):
                a, b = alignment[i][col], alignment[j][col]
                if a == '-' and b == '-':
                    continue              # gap vs gap scores 0
                elif a == '-' or b == '-':
                    total += gap
                elif a == b:
                    total += match
                else:
                    total += mismatch
    return total


def column_entropy(column):
    """Entropy in bits of one column, ignoring gaps."""
    residues = [c for c in column if c != '-']
    if not residues:
        return 0.0
    n = len(residues)
    return -sum((c / n) * log2(c / n) for c in Counter(residues).values())

from math import log2

MAX_ENTROPY = log2(20)   # about 4.32 bits

def conservation_score(alignment, max_gap_fraction=0.5):
    """Mean of (log2(20) - entropy) over columns with at most 50% gaps."""
    n = len(alignment)
    scores = []
    for col in range(len(alignment[0])):
        column = [seq[col] for seq in alignment]
        gap_fraction = column.count('-') / n
        if gap_fraction <= max_gap_fraction:
            scores.append(MAX_ENTROPY - column_entropy(column))
    if not scores:
        return 0.0
    return sum(scores) / len(scores)

if __name__ == "__main__":
    print(sp_score(["GA-TT", "GACTT", "GA-TA"]))   # expect 14
    print(column_entropy(["K", "K", "V", "E"]))    # expect 1.5
    print(conservation_score(["AAAA", "AAAA", "AAAA"]))   # expect about 4.32
    print(conservation_score(["AC", "AG", "AT"]))         # lower, because column 2 is mixed