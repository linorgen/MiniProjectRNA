
import numpy as np


def can_pair(base1, base2):
    valid_pairs = {"AU", "UA", "GC", "CG"}
    return base1 + base2 in valid_pairs


def get_score(dp, start, end):
    if start >= end:
        return 0

    return dp[start, end]


def build_matrix(sequence):
    n = len(sequence)
    dp = np.zeros((n, n), dtype=int)

    # Fill the matrix from shorter to longer subsequences
    for size in range(2, n + 1):
        for start in range(n - size + 1):
            end = start + size - 1

            # Leave the last nucleotide unpaired
            best_score = get_score(dp, start, end - 1)

            # Check all possible partners for the last nucleotide
            for pos in range(start, end):
                if can_pair(sequence[pos], sequence[end]):

                    left = get_score(dp, start, pos - 1)
                    inside = get_score(dp, pos + 1, end - 1)

                    score = left + inside + 1
                    best_score = max(best_score, score)

            dp[start, end] = best_score

    return dp


def traceback(sequence, dp, start, end):
    if start >= end:
        return []

    # Check whether the last nucleotide is unpaired
    if dp[start, end] == get_score(dp, start, end - 1):
        return traceback(sequence, dp, start, end - 1)

    # Find a pairing that produces the optimal score
    for pos in range(start, end):
        if can_pair(sequence[pos], sequence[end]):

            left = get_score(dp, start, pos - 1)
            inside = get_score(dp, pos + 1, end - 1)

            if dp[start, end] == left + inside + 1:
                return (
                    [(pos + 1, end + 1)]
                    + traceback(sequence, dp, start, pos - 1)
                    + traceback(sequence, dp, pos + 1, end - 1)
                )


def dot_bracket(sequence, pairs):
    # Initialize all nucleotides as unpaired
    structure = ["."] * len(sequence)

    # Mark paired nucleotides
    for i, j in pairs:
        structure[i - 1] = "("
        structure[j - 1] = ")"

    return "".join(structure)


def main():
    sequence = input("Enter RNA sequence: ").strip().upper()

    if not sequence or any(base not in "ACGU" for base in sequence):
        print("Invalid RNA sequence")
        return

    # Build the dynamic programming matrix
    dp = build_matrix(sequence)

    # Reconstruct one optimal secondary structure
    pairs = sorted(traceback(sequence, dp, 0, len(sequence) - 1))

    # Print the maximum number of base pairs
    print("\nMaximum number of base pairs:", len(pairs))

    # Print all base pairs in the selected structure
    print("\nBase pairs:")
    for first, second in pairs:
        print(f"({first}, {second})")

    # Print dot-bracket representation
    print("\nDot-bracket representation:")
    print(sequence)
    print(dot_bracket(sequence, pairs))


if __name__ == "__main__":
    main()
