
import numpy as np


def can_pair(base1, base2):
    # allow only Watson-Crick base pairs
    valid_pairs = {"AU", "UA", "GC", "CG"}
    return base1 + base2 in valid_pairs


def get_score(dp, start, end):
    # empty subsequences and single nucleotides cannot contain base pairs
    if start >= end:
        return 0

    return dp[start, end]


def build_matrix(sequence):
    n = len(sequence)

    # dp[i, j] matrix stores the maximum number of non crossing base pairs between indices i and j
    dp = np.zeros((n, n), dtype=int)

    # fill the matrix, going from shorter to longer subsequences
    for size in range(2, n + 1):
        for i in range(n - size + 1):
            j = i + size - 1
            best_score = 0

            # Case 1: i and j are paired
            # S(i+1, j-1) + 1

            # check if they can form a valid base pair
            if can_pair(sequence[i], sequence[j]):
                # calculate the score of subsequence
                best_score = get_score(dp, i + 1, j - 1) + 1

            # Case 2: Split the subsequence into two parts
            # S(i, k) + S(k+1, j)

            # Check all possible values of k
            for k in range(i, j):
                left = get_score(dp, i, k)
                right = get_score(dp, k + 1, j)

                # Calculate the score of the split subsequence
                score = left + right
                best_score = max(best_score, score)

            # Store the maximum score among all possibilities
            dp[i, j] = best_score

    return dp

# traceback function to reconstruct the optimal secondary structure
def traceback(sequence, dp, i, j):
    # Base case: Empty subsequence or a one nucleotide
    if i >= j:
        return []

    # If optimal score is zero, there are no pairs
    if dp[i, j] == 0:
        return []

    # Case 1: Check if pairing i and j produces the optimal score stored in the matrix
    if can_pair(sequence[i], sequence[j]):
        if dp[i, j] == get_score(dp, i + 1, j - 1) + 1:

            # Reconstruct the pairs in the subsequence
            return (
                [(i + 1, j + 1)]
                + traceback(sequence, dp, i + 1, j - 1)
            )

    # Case 2: Find a split that produces the optimal score
    for k in range(i, j):
        left = get_score(dp, i, k)
        right = get_score(dp, k + 1, j)

        if dp[i, j] == left + right:

            # Reconstruct the pairs in both subsequences
            return (
                traceback(sequence, dp, i, k)
                + traceback(sequence, dp, k + 1, j)
            )

    raise RuntimeError(
        "Traceback could not reconstruct the optimal score"
    )

# Convert the list of base pairs into a dot-bracket notation
def dot_bracket(sequence, pairs):
    # Initially mark all nucleotides as unpaired
    structure = ["."] * len(sequence)

    # Mark paired nucleotides using opening and closing parentheses
    for i, j in pairs:
        structure[i - 1] = "("
        structure[j - 1] = ")"

    return "".join(structure)


def main():
    # Read the RNA sequence from the user
    sequence = input("Enter RNA sequence: ").strip().upper()

    # Validate that the sequence contains only RNA nucleotides
    if not sequence or any(base not in "ACGU" for base in sequence):
        print("Invalid RNA sequence")
        return

    # Build the dynamic programming matrix
    dp = build_matrix(sequence)

    # Reconstruct one optimal secondary structure
    pairs = sorted(traceback(sequence, dp, 0, len(sequence) - 1))

    # Print the maximum number of base pairs
    print("\nMaximum number of base pairs:", dp[0, len(sequence) - 1])

    # Print the positions of all base pairs
    print("\nBase pairs:")
    for i, j in pairs:
        print(f"({i}, {j})")

    # Print the dot-bracket representation
    print("\nDot-bracket representation:")
    print(sequence)
    print(dot_bracket(sequence, pairs))


if __name__ == "__main__":
    main()
