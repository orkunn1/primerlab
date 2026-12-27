#!/usr/bin/env python3
"""Bagimsiz dogrulama scripti (pytest gerektirmez)."""

from __future__ import annotations

from pathlib import Path

from design import design_pairs, load_fasta_first
from thermo import (
    calc_tm,
    check_cross_dimer,
    check_hairpin,
    check_self_dimer,
    gc_pct,
    max_homopolymer,
    revcomp,
)


def main() -> None:
    assert revcomp("ATGCNN".replace("N", "A")) == "TTGCAT"
    assert gc_pct("GCGCATAT") == 50.0
    assert max_homopolymer("AAGGGGT") == 4

    # 20 nt dengeli primer icin 50 mM Na+'ta tipik SantaLucia Tm 54-62 C bandinda olmali
    tm_50 = calc_tm("ATGGCTCACCGATTTCCAGC", na_mM=50.0)
    tm_100 = calc_tm("ATGGCTCACCGATTTCCAGC", na_mM=100.0)
    assert 52.0 <= tm_50 <= 66.0, f"beklenmedik Tm: {tm_50}"
    assert tm_100 > tm_50, "tuz artinca Tm yukselmeli"

    # palindromik dizi self-dimer olarak yakalanmali
    sd = check_self_dimer("ATGCGAATTCGCAT")
    assert sd["risky"], sd

    # guclu hairpin govdesi tespit edilmeli
    hp = check_hairpin("CGCGCGAAAACGCGCG")
    assert hp["max_stem"] >= 6 and hp["risky"], hp

    # 3' uclari birbirini tamamlayan cift cross-dimer riski vermeli
    cd = check_cross_dimer("AAAAATTTTGGGGCC", "CCCCAAAAGGGCCCC")
    assert cd["score"] >= 8, cd

    fa = Path(__file__).parent / "example_locus.fa"
    _, seq = load_fasta_first(fa)
    pairs = design_pairs(seq, 220, 320, top_n=3)
    assert pairs, "example_locus.fa icin primer cifti uretilmeli"
    for pp in pairs:
        assert pp.fwd.start + pp.fwd.length <= 220
        assert pp.rev.start >= 320
        assert 150 <= pp.product_size <= 450
        assert pp.delta_tm <= 2.5

    print(f"all checks passed (Tm_50={tm_50} C, Tm_100={tm_100} C, pairs={len(pairs)})")


if __name__ == "__main__":
    main()
