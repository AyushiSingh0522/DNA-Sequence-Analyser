import pytest
from analyzer import (read_fasta, validate, base_counts, gc_content, reverse_complement,
                      transcribe, translate, find_orfs, find_motif, gc_windows, CODON_TABLE)


def test_codon_table_complete():
    assert len(CODON_TABLE) == 64
    assert CODON_TABLE["ATG"] == "M" and CODON_TABLE["TAA"] == "*" and CODON_TABLE["TGG"] == "W"


def test_read_fasta(tmp_path):
    f = tmp_path / "t.fasta"
    f.write_text(">seq1 test\nacgt\nACGT\n")
    header, seq = read_fasta(str(f))
    assert header == "seq1 test" and seq == "ACGTACGT"


def test_validate_rejects_bad_char():
    with pytest.raises(ValueError):
        validate("ACGXT")


def test_base_counts_and_gc():
    assert base_counts("AACGTN")["A"] == 2
    assert gc_content("GGCC") == 100.0
    assert gc_content("ATGC") == 50.0


def test_reverse_complement_rosalind():
    assert reverse_complement("AAAACCCGGT") == "ACCGGGTTTT"


def test_transcribe():
    assert transcribe("GATGGAACTTGACTACGTAAATT") == "GAUGGAACUUGACUACGUAAAUU"


def test_translate():
    assert translate("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG") == "MAIVMGR*KGAR*"


def test_find_orfs_forward_and_reverse():
    orf = "ATG" + "GCT" * 10 + "TAA"
    seq = "CCCC" + orf + "CCCC"
    f = find_orfs(seq, min_aa=5)
    assert len(f) == 1 and f[0]["strand"] == "+" and f[0]["length_aa"] == 11
    r = find_orfs(reverse_complement(seq), min_aa=5)
    assert len(r) == 1 and r[0]["strand"] == "-"


def test_find_motif_overlapping():
    assert find_motif("ATATAT", "ATAT") == [0, 2]
    assert find_motif("GGGAATTCGG", "GAATTC") == [2]


def test_gc_windows():
    c, v = gc_windows("A" * 10 + "G" * 10, window=10, step=10)
    assert v == [0.0, 100.0]
