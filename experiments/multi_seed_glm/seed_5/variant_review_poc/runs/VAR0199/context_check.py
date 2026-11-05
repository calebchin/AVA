#!/usr/bin/env python
# Fast fetch-based contextual check: use fetch() over a +/-100bp window instead of pileup,
# verify the alt base at the site and, via MD tags, where each alt read's mismatches sit.
import sys, collections
SCR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
if SCR not in sys.path:
    sys.path.insert(0, SCR)
import bam_access

CHROM, POS1, REF, ALT = "chr9", 85410136, "G", "A"
POS0 = POS1 - 1
START, END = POS0 - 100, POS0 + 100

def md_mismatch_positions(aln):
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    refpos = aln.reference_start
    out = []
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
        elif c in "^":
            j = i + 1
            while j < len(md) and md[j] in "ACGTN":
                j += 1
            refpos += (j - i - 1)
            i = j
            continue
        else:
            if num:
                refpos += int(num)
                num = ""
            if c.isalpha():
                out.append(refpos)
                refpos += 1
        i += 1
    return out

def observe(bam, label):
    print("==", label, "==", flush=True)
    n_ref = n_alt = 0
    other = collections.Counter()
    alt_rel_mm = []
    site_mm_all = collections.Counter()
    for aln in bam.fetch(CHROM, START, END):
        if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        # find query pos of our site
        qpos = aln.get_reference_positions().index(POS0) if POS0 in aln.get_reference_positions() else None
        if qpos is None:
            continue
        base = aln.query_sequence[qpos].upper()
        if base == REF:
            n_ref += 1
        elif base == ALT:
            n_alt += 1
            mm = md_mismatch_positions(aln)
            if mm is not None:
                alt_rel_mm.append(["+" + str(p - POS0) if p != POS0 else "SITE" for p in mm])
        else:
            other[base] += 1
        mm = md_mismatch_positions(aln)
        if mm:
            for p in mm:
                site_mm_all["+" + str(p - POS0) if p != POS0 else "SITE"] += 1
    print(label, "ref=", n_ref, "alt=", n_alt, "other=", dict(other), flush=True)
    print(label, "ALT-read mismatch offsets rel site:", alt_rel_mm, flush=True)
    print(label, "all-read mismatch offsets top15:", site_mm_all.most_common(15), flush=True)

t = bam_access.open_tumor()
observe(t, "TUMOR")
t.close()
print("TUMOR_DONE", flush=True)
n = bam_access.open_normal()
observe(n, "NORMAL")
n.close()
print("ALL_DONE", flush=True)