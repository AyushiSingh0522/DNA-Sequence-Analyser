"""Compares your analyzer against Biopython on the same FASTA file."""
import sys
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
import analyzer

path = sys.argv[1] if len(sys.argv) > 1 else "sample.fasta"
rec = next(SeqIO.parse(path, "fasta"))
bio_seq = rec.seq.upper()
_, mine = analyzer.read_fasta(path)

print("GC match:      ", abs(gc_fraction(bio_seq) * 100 - analyzer.gc_content(mine)) < 1e-6)
print("RevComp match: ", str(bio_seq.reverse_complement()) == analyzer.reverse_complement(mine))
trim = len(mine) - len(mine) % 3
print("Translate match:", str(bio_seq[:trim].translate()) == analyzer.translate(mine[:trim]))
