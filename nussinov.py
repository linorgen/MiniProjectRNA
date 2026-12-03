import subprocess
from hashlib import sha256
from pathlib import Path
from shutil import which
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
VARNA_JAR = SCRIPT_DIR / "VARNAv3-93.jar"
VARNA_URL = "https://varna.lisn.upsaclay.fr/bin/VARNAv3-93.jar"
VARNA_SHA256 = "276996b0eb54ab7bdbf92a113f0c23d8d3ed8e497d85b6577b3f2065a0dbcf87"
P5ABC = "GGCAGUACCAAGUCGCGAAAGCGAUGGCCUUGCAAAGGGUAUGGUAAUAAGCUGCC"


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
            # Eddy, Figure 1: maximize over the four cases.
            # Case 1: pair i with j if the bases are complementary.
            paired_ends = 0
            if can_pair(sequence[i], sequence[j]):
                paired_ends = get_score(dp, i + 1, j - 1) + 1

            # Case 2: i is unpaired. 
            unpaired_i = get_score(dp, i + 1, j)

            # Case 3: j is unpaired.
            unpaired_j = get_score(dp, i, j - 1)

            best_score = max(paired_ends, unpaired_i, unpaired_j)

            # Case 4: bifurcation into [i, k] and [k+1, j].
            for k in range(i + 1, j):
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
    # Return one optimal structure, trying tied cases in Eddy's order.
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

    # Case 2: leave i unpaired.
    if dp[i, j] == get_score(dp, i + 1, j):
        return traceback(sequence, dp, i + 1, j)

    # Case 3: leave j unpaired.
    if dp[i, j] == get_score(dp, i, j - 1):
        return traceback(sequence, dp, i, j - 1)

    # Case 4: find a split that produces the optimal score.
    for k in range(i + 1, j):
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


# Download and verify the VARNA JAR file for rendering RNA structures
def get_varna_jar():
    """Download the official VARNA release once and reuse the verified JAR."""
    if VARNA_JAR.is_file() and sha256(VARNA_JAR.read_bytes()).hexdigest() == VARNA_SHA256:
        return VARNA_JAR

    print("Downloading VARNA for the first run...")
    with urlopen(VARNA_URL, timeout=30) as response:
        jar_bytes = response.read(1024 * 1024)
    if sha256(jar_bytes).hexdigest() != VARNA_SHA256:
        raise RuntimeError("The VARNA download did not match the expected release.")

    with TemporaryDirectory(dir=VARNA_JAR.parent) as temp_dir:
        downloaded = Path(temp_dir) / VARNA_JAR.name
        downloaded.write_bytes(jar_bytes)
        downloaded.replace(VARNA_JAR)
    return VARNA_JAR

# Render the RNA secondary structure using VARNA
def draw_structure(sequence, pairs, filename):
    """Render the exact traceback structure with VARNA's radial layout."""
    java = which("java")
    if java is None:
        raise RuntimeError("VARNA needs Java to draw the PNG. Install Java and reopen your terminal.")
    jar = get_varna_jar()

    # VARNA reads dot-bracket as input and writes the actual drawing as PNG.
    # Publish the image only after VARNA has generated it successfully.
    with TemporaryDirectory(dir=filename.parent) as temp_dir:
        rendered = Path(temp_dir) / filename.name
        command = [
            java, "-Djava.awt.headless=true", "-cp", str(jar),
            "fr.orsay.lri.varna.applications.VARNAcmd",
            "-sequenceDBN", sequence,
            "-structureDBN", dot_bracket(sequence, pairs),
            "-algorithm", "radiate",
            "-bpStyle", "simple",
            "-bp", "#157873",
            "-periodNum", "5",
            "-resolution", "2",
            "-o", str(rendered),
        ]

        result = subprocess.run(command, capture_output=True, text=True)

        if result.returncode != 0 or not rendered.is_file() or not rendered.stat().st_size:
            detail = (result.stderr or result.stdout).strip()
            raise RuntimeError(f"VARNA could not generate the drawing. {detail}".strip())

        rendered.replace(filename)


def main():
    # Press Enter to run the sequence assigned for the mini-project.
    sequence = input("Enter RNA sequence [Enter for P5abc]: ").strip().upper() or P5ABC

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

    filename = SCRIPT_DIR / ("p5abc_structure.png" if sequence == P5ABC else "rna_structure.png")
    try:
        draw_structure(sequence, pairs, filename)
    except (OSError, RuntimeError) as exc:
        raise SystemExit(f"Could not save the secondary-structure drawing. {exc}") from exc
    print("\nSecondary-structure drawing:", filename.resolve())


if __name__ == "__main__":
    main()



