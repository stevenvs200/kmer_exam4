import pathlib
from kmer_analyzer import (
    validate_sequence,
    count_kmers_with_context,
    analyze_file,
)

def test_validate_sequence():
    assert validate_sequence("ACGT", 3)
    assert not validate_sequence("ACG1", 3)
    assert not validate_sequence("AC", 3)

def test_count_kmers():
    stats = count_kmers_with_context("ACGTA", 2)
    assert stats["AC"]["next_chars"]["G"] == 1
    assert stats["CG"]["count"] == 1

def test_analyze_file(tmp_path: pathlib.Path):
    (tmp_path / "seqs.txt").write_text("ACGTA\nACGTA\n")
    result = analyze_file(tmp_path / "seqs.txt", 3)
    assert result["ACG"]["count"] == 2
    assert result["ACG"]["next_chars"]["T"] == 2
