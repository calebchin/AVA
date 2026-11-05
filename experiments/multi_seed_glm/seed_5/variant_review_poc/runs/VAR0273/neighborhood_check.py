"""Corrected neighborhood verification for VAR0273.

Establish, for rp in {23237609, 23237667, candidate}:
  - read-base distribution (tumor AND normal) via pileup
  - MD letters on a sample of reads (to identify reference base per this file's MD)
  - for alt vs ref reads: per-read substitution count EXCLUDING shared positions
    (background misalignment comparison between alt- and ref-supporting reads)
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr22"; POS0 = 23237702
SHARED = {23237609, 23237667, POS0}

def parse_md_letters(md, ref_start=0):
    """Return {rp: letter} substitutions per this file's MD (true ref coords)."""
    subs = {}
    import re
    i, rp = 0, 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit(): j += 1
            rp += int(md[i:j]); i = j
        elif c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha(): j += 1
            rp += (j - i - 1); i = j
        elif c.isalpha():
            subs[ref_start + rp] = c; rp += 1; i += 1
        else:
            i += 1
    return subs

def main():
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()

    # 1) read-base pileup at the three positions, tumor and normal
    for tag, bam in (("TUMOR ", bt), ("NORMAL", bn)):
        for rp_of_interest in (23237609, POS0 - 35, 23237650, 23237726, POS0 - 1 + 1):
            pass
        for rp in (23237609, 23237667, POS0):
            counts = collections.Counter(); revsplit = collections.Counter()
            for col in bam.pileup(CHROM, rp, rp + 1, truncate=True, stepper="nofilter",
                                  max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != rp: continue
                for pr in col.pileups:
                    aln = pr.alignment; qp = pr.query_position
                    if qp is None or aln.query_sequence is None: continue
                    if aln.is_secondary or aln.is_supplementary: continue
                    b = aln.query_sequence[qp].upper()
                    counts[b] += 1; revsplit[(b, aln.is_reverse)] += 1
            print(f"{tag} rp={rp} (1-based {rp+1}): bases={dict(counts)} strand={dict(revsplit)}")

    # 2) MD letters seen at 23237609 / 23237667 across reads (what is the reference base per MD?)
    for rp in (23237609, 23237667):
        letters = collections.Counter()
        nspan = 0
        for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                             max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0: continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary: continue
                if not (aln.reference_start <= rp < aln.reference_end): continue
                nspan += 1
                md = aln.get_tag("MD") if aln.has_tag("MD") else None
                if md is None: letters[None] += 1; continue
                subs = parse_md_letters(md, aln.reference_start)
                letters[subs.get(rp, "-nomatch-")] += 1
        print(f"MD letters at rp={rp}: reads spanning={nspan}, letters={dict(letters)}")

    # 3) background: per-read MD substitution count excluding the 3 shared positions,
    #    split by candidate base (A vs G at tumor)
    bg = {"A": [], "G": []}
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment; qp = pr.query_position
            if qp is None or aln.query_sequence is None: continue
            if aln.is_secondary or aln.is_supplementary: continue
            b = aln.query_sequence[qp].upper()
            if b not in bg: continue
            md = aln.get_tag("MD") if aln.has_tag("MD") else None
            if md is None: continue
            subs = parse_md_letters(md, aln.reference_start)
            bg_mm = sum(1 for p, letter in subs.items() if p not in SHARED)
            # count indels in cigar as well
            indel = sum(l for op, l in aln.cigartuples if op in (1, 2))
            bg[b].append(bg_mm + indel)
    for b, v in bg.items():
        if v:
            sv = sorted(v)
            print(f"background mismatches (excl shared+indels) for candidate-base {b}: "
                  f"n={len(v)} med={sv[len(sv)//2]} mean={sum(v)/len(v):.2f} max={max(v)}")

    bt.close(); bn.close()

if __name__ == "__main__":
    main()