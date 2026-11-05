#!/usr/bin/env python
"""VAR0313 probe #2: enumerate reference-mismatch positions (via MD/NM tags)
for all reads spanning the locus, in tumor and normal. Distinguishes a single
isolated base change from a block of mismatches (diverged haplotype / wrong
haplotype mapping / contamination). Read-only via bam_access."""
import sys, re, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 66816933
POS0 = POS1 - 1


def md_mismatch_positions(aln, md):
    """Return list of 0-based reference positions (genome 0-based) of mismatches
    encoded in the MD tag."""
    a = aln
    out = []
    rpos = a.reference_start
    # walk MD: numbers = matches, letters = mismatch, ^X = deletion
    i = 0
    for token in re.findall(r"\d+|\^[A-Za-z]+|[A-Za-z]", md):
        if token.isdigit():
            rpos += int(token)
        elif token.startswith("^"):
            for ch in token[1:]:
                out.append((rpos, "DEL:" + ch))
                rpos += 1
        else:
            out.append((rpos, token))
            rpos += 1
    return out


def scan(bam, name):
    nm_hist = collections.Counter()
    mismatch_offset_hist = collections.Counter()   # offset from POS1 (bp)
    per_read = []
    reads = list(bam.fetch(CHROM, POS0 - 5, POS0 + 6))
    spanning = [r for r in reads if r.reference_start <= POS0 <
                (r.reference_end or 0)]
    for r in spanning:
        if r.is_secondary or r.is_supplementary:
            continue
        try:
            nm = int(r.get_tag("NM"))
        except KeyError:
            nm = None
        md = r.get_tag("MD") if r.has_tag("MD") else None
        mm = md_mismatch_positions(r, md) if md else None
        nm_hist[nm] += 1
        rel = []
        if mm is not None:
            for p, ch in mm:
                mismatch_offset_hist[p - POS0] += 1
                rel.append(p - POS0)
        per_read.append(dict(name=r.query_name, nm=nm, md=md,
                             rel_mism=rel,
                             dup=r.is_duplicate,
                             ref_start=int(r.reference_start),
                             strand="-" if r.is_reverse else "+"))
    return dict(sample=name, n_spanning=len(spanning), nm_hist=dict(nm_hist),
                mismatch_offsets=dict(sorted(mismatch_offset_hist.items())),
                per_read=per_read)


t = bam_access.open_tumor(); n = bam_access.open_normal()
rep = dict(tumor=scan(t, "tumor"), normal=scan(n, "normal"))
t.close(); n.close()
for s in ("tumor", "normal"):
    d = rep[s]
    print(f"== {s}: spanning reads={d['n_spanning']}  NM hist={d['nm_hist']}")
    print("   mismatch offsets vs POS1 (0 = variant site):",
          d["mismatch_offsets"])
with open("md_probe.json", "w") as fh:
    json.dump(rep, fh, indent=2)
print("saved md_probe.json")