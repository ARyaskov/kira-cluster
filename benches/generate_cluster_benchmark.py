"""Generate labeled synthetic FASTA inputs for the cluster comparison."""

import argparse
import random
from pathlib import Path


def write_dataset(output, name, alphabet, seed):
    rng = random.Random(seed)
    with (output / f"{name}.fasta").open("w", encoding="ascii", newline="\n") as fasta:
        with (output / f"{name}.tsv").open("w", encoding="ascii", newline="\n") as truth:
            for family in range(1000):
                prototype = rng.choices(alphabet, k=240)
                for member in range(10):
                    residues = prototype.copy()
                    for pos in rng.sample(range(len(residues)), 4):
                        residues[pos] = rng.choice(alphabet.replace(residues[pos], ""))
                    seq_id = f"seq_{family:04d}_{member:02d}"
                    fasta.write(f">{seq_id}\n{''.join(residues)}\n")
                    truth.write(f"family_{family:04d}\t{seq_id}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    write_dataset(output, "protein", "ACDEFGHIKLMNPQRSTVWY", 713)
    write_dataset(output, "nucleotide", "ACGT", 1847)


if __name__ == "__main__":
    main()
