"""Debug: raw read views around VAR0327 (chr5:77993444 C>G).
Scratch script in this run's private workdir.
"""
import os
import sys

_WORKDIR = os.path.dirname(os.path.abspath(__file__))
_SCRIPTS = os.path.abspath(os.path.join(_WORKDIR, "..", "..", "scripts"))
sys.path.insert(0, _SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM = "chr5"
P0 = 77993444 - 1  # 0-based variant position


def md_of(r):
    try:
        return r.get_tag("MD")
    except KeyError:
        return None


def show(f, name, n=8):
    print(f"===== {name} =====")
    for r in f.fetch(CHROM, P0 - 5, P0 + 6):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        pairs = r.get_aligned_pairs(matches_only=True, with_seq=False)
        seq = r.query_sequence
        seg = []
        for qp, refp in pairs:
            if P0 - 4 <= refp <= P0 + 4:
                seg.append(f"{refp - P0}:{seq[qp]}")
        print("start1=", r.reference_start + 1, "strand=", "-" if r.is_reverse else "+",
              "cigar=", r.cigarstring, "NM=", r.get_tag("NM") if r.has_tag("NM") else "-",
              "MD=", md_of(r), "len=", r.query_length, "pair_len=", r.query_alignment_length,
              "mappability_pos=", "|".join(seg))
        n -= 1
        if n <= 0:
            break
    f.close()


def md_refmap(f, name):
    # parse MD of reads to infer reference bases around P0
    from collections import Counter
    ref = {}
    for r in f.fetch(CHROM, P0 - 60, P0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        md = md_of(r)
        if md is None:
            continue
        refp = r.reference_start
        i = 0
        num = ""
        while i < len(md):
            ch = md[i]
            if ch.isdigit():
                num += ch
            else:
                if num:
                    refp += int(num)
                    num = ""
                if ch == "^":
                    i += 1
                    while i < len(md) and md[i].isalpha():
                        refp += 1
                        i += 1
                    continue
                if ch.isalpha():
                    ref.setdefault(refp, Counter())[ch.upper()] += 1
                    refp += 1
            i += 1
    f.close()
    print(f"--- {name}: MD-inferred ref bases near P0 (0-based offset, letter, count) ---")
    for p in sorted(ref):
        if -4 <= p - P0 <= 4:
            print(f"  off={p - P0:+d}: {dict(ref[p])}")


show(open_tumor(), "TUMOR")
show(open_normal(), "NORMAL")
md_refmap(open_tumor(), "TUMOR")
md_refmap(open_normal(), "NORMAL")