"""Generates sample.fasta: a synthetic 12 kb sequence with known ORFs and EcoRI sites."""
import random
from analyzer import CODON_TABLE

random.seed(42)
NON_STOP = [c for c, aa in CODON_TABLE.items() if aa != "*" and c != "ATG"]


def rand_dna(n, gc):
    return "".join(random.choices("GCAT", weights=[gc/2, gc/2, (1-gc)/2, (1-gc)/2], k=n))


def make_orf(n_codons):
    return "ATG" + "".join(random.choice(NON_STOP) for _ in range(n_codons)) + "TAA"


parts = [rand_dna(2000, 0.40), make_orf(150), rand_dna(1500, 0.60), "GAATTC",
         rand_dna(1000, 0.35), make_orf(200), rand_dna(2000, 0.55), "GAATTC",
         rand_dna(1500, 0.45), "ATATAT", rand_dna(1000, 0.50)]
seq = "".join(parts)
with open("sample.fasta", "w") as f:
    f.write(">SAMPLE_001 synthetic test sequence with planted ORFs and EcoRI sites\n")
    for i in range(0, len(seq), 70):
        f.write(seq[i:i + 70] + "\n")
print("wrote sample.fasta", len(seq), "bp")
