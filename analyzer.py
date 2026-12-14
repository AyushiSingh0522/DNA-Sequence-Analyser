"""DNA Sequence Analyzer: FASTA parsing, stats, ORFs, motifs, GC plot."""
import argparse
import sys

VALID_BASES = set("ACGTN")
COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}

# Standard genetic code, codons built in TCAG order
_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: _AMINO[i]
    for i, (a, b, c) in enumerate((a, b, c) for a in _BASES for b in _BASES for c in _BASES)
}


def read_fasta(path):
    """Return (header, sequence) of the first record in a FASTA file."""
    header, parts = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    break  # only first record
                header = line[1:]
            else:
                parts.append(line)
    if header is None:
        raise ValueError("No FASTA header ('>') found")
    return header, validate("".join(parts))


def validate(seq):
    """Uppercase and ensure only A, C, G, T, N."""
    seq = seq.upper()
    bad = set(seq) - VALID_BASES
    if bad:
        raise ValueError(f"Invalid characters in sequence: {sorted(bad)}")
    return seq


def base_counts(seq):
    return {b: seq.count(b) for b in "ACGTN"}


def gc_content(seq):
    """GC percentage (N excluded from the denominator)."""
    valid = len(seq) - seq.count("N")
    if valid == 0:
        return 0.0
    return 100.0 * (seq.count("G") + seq.count("C")) / valid


def reverse_complement(seq):
    return "".join(COMPLEMENT[b] for b in reversed(seq))


def transcribe(seq):
    return seq.replace("T", "U")


def translate(seq):
    """Translate DNA to protein; stops at nothing, '*' marks stop codons."""
    return "".join(CODON_TABLE.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def find_orfs(seq, min_aa=100):
    """Scan 6 frames for ATG...stop. Positions are 1-based on the forward strand."""
    orfs = []
    n = len(seq)
    for strand, s in (("+", seq), ("-", reverse_complement(seq))):
        for frame in range(3):
            i = frame
            while i + 3 <= len(s):
                if s[i:i + 3] == "ATG":
                    j = i
                    while j + 3 <= len(s) and CODON_TABLE.get(s[j:j + 3], "X") != "*":
                        j += 3
                    if j + 3 <= len(s):  # found a stop codon
                        protein = translate(s[i:j])
                        if len(protein) >= min_aa:
                            if strand == "+":
                                start, end = i + 1, j + 3
                            else:
                                start, end = n - (j + 3) + 1, n - i
                            orfs.append({"strand": strand, "frame": frame + 1,
                                         "start": start, "end": end,
                                         "length_aa": len(protein), "protein": protein})
                        i = j + 3
                        continue
                    break  # no stop until end of sequence
                i += 3
    return sorted(orfs, key=lambda o: o["start"])


def find_motif(seq, motif):
    """All 0-based start positions, overlapping matches included."""
    motif = motif.upper()
    if not motif:
        raise ValueError("Motif is empty")
    positions, start = [], seq.find(motif)
    while start != -1:
        positions.append(start)
        start = seq.find(motif, start + 1)
    return positions


def gc_windows(seq, window=1000, step=500):
    """Return (centers, gc_values) for a sliding window."""
    centers, values = [], []
    for i in range(0, len(seq) - window + 1, step):
        centers.append(i + window // 2)
        values.append(gc_content(seq[i:i + window]))
    return centers, values


def plot_gc(seq, out_path, window=1000, step=500, title="GC content"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x, y = gc_windows(seq, window, step)
    plt.figure(figsize=(10, 4))
    plt.plot(x, y, linewidth=1)
    plt.axhline(gc_content(seq), color="red", linestyle="--", label="Overall GC")
    plt.xlabel("Position (bp)")
    plt.ylabel("GC content (%)")
    plt.title(f"{title} (window={window}, step={step})")
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def main(argv=None):
    p = argparse.ArgumentParser(description="DNA sequence analyzer")
    p.add_argument("fasta", help="Path to FASTA file")
    p.add_argument("--stats", action="store_true", help="Length, base counts, GC%%")
    p.add_argument("--gc", action="store_true", help="GC content %%")
    p.add_argument("--revcomp", action="store_true", help="Print reverse complement")
    p.add_argument("--rna", action="store_true", help="Print transcribed RNA")
    p.add_argument("--orf", action="store_true", help="Find ORFs in all 6 frames")
    p.add_argument("--min-aa", type=int, default=100, help="Min ORF length in amino acids")
    p.add_argument("--motif", help="Motif to search, e.g. GAATTC")
    p.add_argument("--plot", metavar="PNG", help="Save sliding-window GC plot")
    p.add_argument("--window", type=int, default=1000)
    p.add_argument("--step", type=int, default=500)
    a = p.parse_args(argv)

    try:
        header, seq = read_fasta(a.fasta)
    except (ValueError, OSError) as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    print(f"Header: {header}\nLength: {len(seq)} bp")
    if a.stats:
        print("Base counts:", base_counts(seq))
    if a.stats or a.gc:
        print(f"GC content: {gc_content(seq):.2f}%")
    if a.revcomp:
        print("Reverse complement:", reverse_complement(seq))
    if a.rna:
        print("RNA:", transcribe(seq))
    if a.orf:
        orfs = find_orfs(seq, a.min_aa)
        print(f"ORFs >= {a.min_aa} aa: {len(orfs)}")
        for o in orfs:
            print(f"  strand {o['strand']} frame {o['frame']}  {o['start']}-{o['end']}  {o['length_aa']} aa")
    if a.motif:
        pos = find_motif(seq, a.motif)
        print(f"Motif {a.motif.upper()}: {len(pos)} hit(s) at 0-based positions {pos}")
    if a.plot:
        plot_gc(seq, a.plot, a.window, a.step, title=header[:50])
        print(f"Saved plot to {a.plot}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
