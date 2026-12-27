#!/usr/bin/env python3
"""primerlab CLI — bagimliliksiz PCR / Sanger primer tasarimcisi."""

from __future__ import annotations

import argparse
import csv
from collections.abc import Sequence
from pathlib import Path

from design import design_pairs, load_fasta_first


def main(argv: Sequence[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="SantaLucia NN Tm tabanli primer tasarim araci")
    p.add_argument("--fasta", required=True, help="Kalip DNA FASTA dosyasi")
    p.add_argument("--target", nargs=2, type=int, required=True, metavar=("START", "END"), help="Hedef bolge (0 tabanli)")
    p.add_argument("--min-product", type=int, default=150)
    p.add_argument("--max-product", type=int, default=450)
    p.add_argument("--na", type=float, default=50.0, help="[Na+] mM")
    p.add_argument("--top", type=int, default=5)
    p.add_argument("--tsv", default=None, help="Sonuclari TSV olarak kaydet")
    args = p.parse_args(argv)

    name, seq = load_fasta_first(args.fasta)
    t_start, t_end = args.target
    pairs = design_pairs(
        seq, t_start, t_end,
        min_product=args.min_product,
        max_product=args.max_product,
        na_mM=args.na,
        top_n=args.top,
    )

    print(f"kalip: {name} ({len(seq)} bp) | hedef: {t_start}..{t_end} | [Na+]={args.na} mM")
    if not pairs:
        print("kriterlere uyan primer cifti bulunamadi")
        return 1

    for i, pp in enumerate(pairs, start=1):
        print(
            f"\n[{i}] urun={pp.product_size} bp | dTm={pp.delta_tm:.2f} C | "
            f"capraz_dimer={pp.cross_score} | ceza={pp.penalty:.2f}"
        )
        print(
            f"  FWD ({pp.fwd.start}..{pp.fwd.start + pp.fwd.length}, {pp.fwd.length} nt, "
            f"Tm={pp.fwd.tm} C, GC={pp.fwd.gc}%, hp={pp.fwd.hairpin_stem}): {pp.fwd.seq}"
        )
        print(
            f"  REV ({pp.rev.start}..{pp.rev.start + pp.rev.length}, {pp.rev.length} nt, "
            f"Tm={pp.rev.tm} C, GC={pp.rev.gc}%, hp={pp.rev.hairpin_stem}): {pp.rev.seq}"
        )

    if args.tsv:
        out = Path(args.tsv)
        with out.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow([
                "rank", "product_bp", "delta_tm", "cross_dimer_score", "penalty",
                "fwd_start", "fwd_seq", "fwd_tm", "fwd_gc",
                "rev_start", "rev_seq", "rev_tm", "rev_gc",
            ])
            for i, pp in enumerate(pairs, start=1):
                w.writerow([
                    i, pp.product_size, pp.delta_tm, pp.cross_score, pp.penalty,
                    pp.fwd.start, pp.fwd.seq, pp.fwd.tm, pp.fwd.gc,
                    pp.rev.start, pp.rev.seq, pp.rev.tm, pp.rev.gc,
                ])
        print(f"\ntsv yazildi -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
