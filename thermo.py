"""SantaLucia (1998) en yakin komsu (NN) Tm, dimer ve hairpin hesaplari."""

from __future__ import annotations

import math

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")

# SantaLucia (1998) birlesik DNA/DNA parametreleri: dH (kcal/mol), dS (cal/mol*K)
_NN = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
_R = 1.987  # cal / (mol*K)


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def gc_pct(seq: str) -> float:
    s = seq.upper()
    return 100.0 * (s.count("G") + s.count("C")) / len(s) if s else 0.0


def max_homopolymer(seq: str) -> int:
    s = seq.upper()
    if not s:
        return 0
    best = cur = 1
    for i in range(1, len(s)):
        cur = cur + 1 if s[i] == s[i - 1] else 1
        if cur > best:
            best = cur
    return best


def gc_clamp_count(seq: str, tail: int = 5) -> int:
    end = seq.upper()[-tail:]
    return end.count("G") + end.count("C")


def calc_tm(seq: str, na_mM: float = 50.0, primer_nM: float = 250.0) -> float:
    """SantaLucia (1998) NN Tm + tek degerlikli tuz [Na+] duzeltmesi (C)."""
    s = seq.upper()
    if len(s) < 2 or set(s) - set("ACGT"):
        raise ValueError(f"gecersiz primer dizisi: {seq}")

    # uc baslangic duzeltmeleri (G/C vs A/T)
    dh = 0.0
    ds = 0.0
    for end_b in (s[0], s[-1]):
        if end_b in ("G", "C"):
            dh += 0.1
            ds += -2.8
        else:
            dh += 2.3
            ds += 4.1

    for i in range(len(s) - 1):
        h, sv = _NN[s[i : i + 2]]
        dh += h
        ds += sv

    # SantaLucia (1998) monovalent tuz duzeltmesi dogrudan dS uzerine uygulanir
    na_m = max(na_mM, 1.0) * 1e-3
    ds += 0.368 * (len(s) - 1) * math.log(na_m)

    # kendi kendine tamamlayici olmayan primer icin Ct/4
    ct = primer_nM * 1e-9
    tm_k = (dh * 1000.0) / (ds + _R * math.log(ct / 4.0))
    return round(tm_k - 273.15, 2)


def _pair_score(a: str, b_rc: str) -> tuple[int, int, str]:
    """Iki dizi arasindaki en iyi komsu-eslesme (dimer) skorunu ve ASCII gosterimini doner.

    3' ucundaki eslesmelere ekstra agirlik verilir (polimeraz uzama riski).
    """
    la, lb = len(a), len(b_rc)
    best_score = 0
    best_end_run = 0
    best_art = ""

    for shift in range(-(lb - 1), la):
        start_a = max(0, shift)
        start_b = max(0, -shift)
        overlap = min(la - start_a, lb - start_b)
        if overlap < 3:
            continue

        matches = []
        run = max_run = 0
        end_3p = 0
        for k in range(overlap):
            ia = start_a + k
            ib = start_b + k
            ok = a[ia] == b_rc[ib]
            matches.append("|" if ok else " ")
            if ok:
                run += 1
                max_run = max(max_run, run)
            else:
                run = 0

        # primer a'nin 3' ucu overlap sonunda ise ardisik eslesmeyi olc
        if start_a + overlap == la:
            for m in reversed(matches):
                if m == "|":
                    end_3p += 1
                else:
                    break

        score = max_run * 2 + end_3p * 3
        if score > best_score:
            best_score = score
            best_end_run = end_3p
            seg_a = a[start_a : start_a + overlap]
            seg_b = b_rc[start_b : start_b + overlap]
            best_art = f"5'-{seg_a}-3'\n   {''.join(matches)}\n3'-{revcomp(seg_b)}-5'"

    return best_score, best_end_run, best_art


def check_self_dimer(seq: str) -> dict[str, object]:
    s = seq.upper()
    score, end_run, art = _pair_score(s, revcomp(s))
    return {"score": score, "three_prime_run": end_run, "risky": end_run >= 4 or score >= 14, "alignment": art}


def check_cross_dimer(fwd: str, rev: str) -> dict[str, object]:
    score, end_run, art = _pair_score(fwd.upper(), revcomp(rev.upper()))
    return {"score": score, "three_prime_run": end_run, "risky": end_run >= 4 or score >= 14, "alignment": art}


def check_hairpin(seq: str, min_stem: int = 4, min_loop: int = 3) -> dict[str, object]:
    s = seq.upper()
    n = len(s)
    best_stem = 0
    best_pos = (-1, -1)
    for i in range(n):
        for j in range(i + min_stem + min_loop, n):
            k = 0
            while i + k < n and j - k >= i + min_loop + k and s[i + k] == revcomp(s[j - k]):
                k += 1
            if k > best_stem:
                best_stem = k
                best_pos = (i, j)
    return {
        "max_stem": best_stem,
        "coords": best_pos if best_stem >= min_stem else None,
        "risky": best_stem >= 5,
    }
