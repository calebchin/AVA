"""Correct window mismatch analysis for VAR0339 using MD tags."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr17", 40294636, "G", "A"
LO, HI = POS - 10, POS + 10  # 1-based window

def parse_md(md):
    """Yield (refpos1, refbase) for each mismatch in the MD string."""
    refpos, i, out = 0, 0, []
    while i < len(md):
        if md[i].isdigit():
            j = i
            while j < len(md) and md[j].isdigit():
                j += 1
            refpos += int(md[i:j]); i = j
        elif md[i] == '^':
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            refpos += j - i - 1; i = j  # deleted bases consumed
        else:
            out.append(refpos + 1, md[i]) if False else out.append((refpos + 1, md[i]))
            refpos += 1; i += 1
    return out

def analysis(bam, name):
    depth = collections.Counter()
    alt_by_pos = collections.Counter()
    other_by_pos = collections.Counter()
    other_refbase = collections.defaultdict(str)
    total_reads = 0
    for read in bam.fetch(CHROM, LO - 1, HI):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        total_reads += 1
        md = read.get_tag("MD") if read.has_tag("MD") else None
        mismatches = []
        if md:
            mismatches = parse_md(md)
        covered = set(range(max(read.reference_start + 1, LO), read.reference_end + 1))
        for p1 in sorted(covered & set(range(LO, HI + 1))):
            depth[p1] += 1
        start1 = read.reference_start + 1
        for rpos1, rb in mismatches:
            if LO <= rpos1 <= HI:
                # query position = rpos1 - start1 (no indels upstream? check cigar)
                only_m = all(op == 0 for op, _ in read.cigartuples)
                if not only_m:
                    continue  # complex read; skip for position attribution
                q = rpos1 - start1  # 0-based query index (matches pysam convention for M-only)
                base = read.query_sequence[q]
                if base == ALT:
                    alt_by_pos[rpos1] += 1
                    other_refbase[rpos1] = rb
                else:
                    other_by_pos[rpos1] += 1
                    other_refbase[rpos1] = rb
    print(f"--- {name} --- reads={total_reads}")
    for p1 in range(LO, HI + 1):
        d = depth.get(p1, 0)
        a = alt_by_pos.get(p1, 0)
        o = other_by_pos.get(p1, 0)
        rb = other_refbase.get(p1, "")
        tag = " <-- VARIANT SITE" if p1 == POS else ""
        print(f"  {p1}: depth={d} altA={a} other={o} refbase(other)={rb}{tag}")

t = open_tumor(); n = open_normal()
analysis(t, "TUMOR")
analysis(n, "NORMAL")
t.close(); n.close()