"""Hedef bolgeyi kapsayan ileri/geri primer ciftlerini tarayip puanlar."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from thermo import (
    calc_tm,
    check_cross_dimer,
    check_hairpin,
    check_self_dimer,
    gc_clamp_count,
    gc_pct,
    max_homopolymer,
    revcomp,
)


@dataclass
class Primer:
    seq: str
    strand: str
    start: int  # 0 tabanli + zincir baslangici
    length: int
    tm: float
    gc: float
    gc_clamp: int
    self_score: int
    hairpin_stem: int


@dataclass
class PrimerPair:
    fwd: Primer
    rev: Primer
    product_size: int
    delta_tm: float
    cross_score: int
    cross_art: str
    penalty: float


def load_fasta_first(path: Path | str) -> tuple[str, str]:
    name, chunks = "", []
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        ln = raw.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            if name:
                break
            name = ln[1:].split()[0]
        else:
            chunks.append(ln.upper())
    seq = "".join(chunks)
    if not seq or set(seq) - set("ACGT"):
        raise ValueError(f"gecerli DNA fasta bulunamadi: {path}")
    return name or "template", seq


def _screen_primer(seq: str, strand: str, start: int, na_mM: float = 50.0) -> Primer | None:
    gc = gc_pct(seq)
    if not (40.0 <= gc <= 62.0):
        return None
    if max_homopolymer(seq) > 4:
        return None
    clamp = gc_clamp_count(seq, tail=5)
    if clamp == 0 or clamp > 4:
        return None
    tm = calc_tm(seq, na_mM=na_mM)
    if not (55.0 <= tm <= 65.0):
        return None

    sd = check_self_dimer(seq)
    hp = check_hairpin(seq)
    if sd["risky"] or hp["risky"]:
        return None

    return Primer(
        seq=seq, strand=strand, start=start, length=len(seq),
        tm=tm, gc=round(gc, 1), gc_clamp=clamp,
        self_score=int(sd["score"]), hairpin_stem=int(hp["max_stem"]),
    )


def design_pairs(
    template: str,
    target_start: int,
    target_end: int,
    min_len: int = 18,
    max_len: int = 24,
    min_product: int = 150,
    max_product: int = 450,
    max_delta_tm: float = 2.5,
    top_n: int = 5,
    na_mM: float = 50.0,
) -> list[PrimerPair]:
    seq = template.upper()
    n = len(seq)
    fwd_cands: list[Primer] = []
    rev_cands: list[Primer] = []

    for ln in range(min_len, max_len + 1):
        for s in range(0, max(0, target_start - ln + 1)):
            p = _screen_primer(seq[s : s + ln], "+", s, na_mM=na_mM)
            if p:
                fwd_cands.append(p)
        for s in range(max(0, target_end), n - ln + 1):
            p = _screen_primer(revcomp(seq[s : s + ln]), "-", s, na_mM=na_mM)
            if p:
                rev_cands.append(p)

    # hiz icin en iyi 40 fwd ve 40 rev adayi caprazla (Tm=60 ve GC=50 civari)
    fwd_cands.sort(key=lambda p: (abs(p.tm - 60.0) + abs(p.gc - 50.0) * 0.1 + p.self_score * 0.2))
    rev_cands.sort(key=lambda p: (abs(p.tm - 60.0) + abs(p.gc - 50.0) * 0.1 + p.self_score * 0.2))
    fwd_cands = fwd_cands[:40]
    rev_cands = rev_cands[:40]

    pairs: list[PrimerPair] = []
    for f in fwd_cands:
        for r in rev_cands:
            prod = (r.start + r.length) - f.start
            if not (min_product <= prod <= max_product):
                continue
            dtm = abs(f.tm - r.tm)
            if dtm > max_delta_tm:
                continue
            cd = check_cross_dimer(f.seq, r.seq)
            if cd["risky"]:
                continue
            pen = (
                abs(f.tm - 60.0) + abs(r.tm - 60.0)
                + dtm * 1.5
                + (f.self_score + r.self_score + int(cd["score"])) * 0.15
                + abs(f.gc - 50.0) * 0.05 + abs(r.gc - 50.0) * 0.05
            )
            pairs.append(PrimerPair(f, r, prod, round(dtm, 2), int(cd["score"]), str(cd["alignment"]), round(pen, 2)))

    pairs.sort(key=lambda pp: pp.penalty)

    # ayni noktadan 1-2 bp kaymis kopya ciftleri bastir
    selected: list[PrimerPair] = []
    for pp in pairs:
        if all(abs(pp.fwd.start - s.fwd.start) >= 6 or abs(pp.rev.start - s.rev.start) >= 6 for s in selected):
            selected.append(pp)
        if len(selected) >= top_n:
            break
    return selected
