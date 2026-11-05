"""Deeper MD-based mismatch analysis for VAR0250 neighborhood (VPOS0=22192341 0-based).
Neighbor mismatch site seen in alt reads: ref 0-based 22192313 (=1-based 22192314, ref base T)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import re

VPOS0 = 22192341
NEIGH = 22192313  # 0-based
CHROM = "chr14"
MD_RE = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")

def md_positions(r):
    """Yield (refpos, ref_base, read_base) for substitutions and deletions from MD."""
    md = r.get_tag("MD")
    ref = r.reference_start
    # walk aligned pairs to get read base at each ref position
    refpos2qidx = {p: qi for p, qi in r.get_aligned_pairs(matches_only=True)}
    qidx2ref = {qi: p for p, qi in refpos2qidx.items()}
    matches = 0
    for tok in MD_RE.finditer(md):
        if tok.group(1):
            matches += int(tok.group(1))
            ref += matches
            matches = 0
        elif tok.group(2):
            n = len(tok.group(2)) - 1
            for i in range(n):
                yield (ref + i, tok.group(2)[1 + i], None)  # deletion
            ref += n
        else:
            rb = tok.group(0)
            qi = refpos2qidx.get(ref)
            qb = r.query_sequence[qi] if qi is not None else "?"
            yield (ref, rb, qb)
            ref += 1

def mismatch_profile(fh, label):
    reads = list(fh.fetch(CHROM, VPOS0 - 35, VPOS0 + 36))
    per_site = collections.defaultdict(lambda: collections.Counter())
    nm_hist = collections.Counter()
    read_bases_at_neighbor = collections.Counter()
    ref_reads_neighbor = collections.Counter()
    read4 = None
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        md = r.get_tag("MD") if r.has_tag("MD") else None
        nm_hist[nm] += 1
        if md:
            for p, rb, qb in md_positions(r):
                per_site[p][(rb, qb)] += 1
        if r.has_tag("MD"):
            refpos2qidx = {p: qi for p, qi in r.get_aligned_pairs(matches_only=True)}
            if NEIGH in refpos2qidx:
                qb = r.query_sequence[refpos2qidx[NEIGH]]
                entry = (qb, "-" if r.is_reverse else "+", nm, r.query_qualities[refpos2qidx[NEIGH]])
            else:
                entry = ("nocov", None, nm, None)
        else:
            entry = ("nomd", None, nm, None)
        read_bases_at_neighbor[entry] += 1
        if r.reference_start == VPOS0:
            read4 = (str(r.cigarstring), md, r.get_tags(), r.query_sequence)
    print(f"== {label} ==")
    print(f"  NM histogram: {dict(sorted(nm_hist.items(), key=lambda x: (x[0] is None, x[0])))}")
    print(f"  per-site substitutions (ref->read) within +/-35bp (any):")
    for p in sorted(per_site):
        c = per_site[p]
        tot = sum(c.values())
        tag = ""
        if p == NEIGH: tag = "  <== NEIGHBOR SITE"
        if p == VPOS0: tag = "  <== CANDIDATE"
        print(f"    {CHROM} {p + 1} ({p - VPOS0:+4d}): " + ", ".join(f"{rb}->{qb}:{n}" for (rb, qb), n in sorted(c.items())) + f" (tot={tot}){tag}")
    print("  read base at neighbor site 1-based 22192314 (base,strand,NM,BQ):")
    for k, n in read_bases_at_neighbor.most_common():
        print(f"    {k}: {n}")
    if read4:
        print(f"  READ AT VARIANT START: cigar={read4[0]} md={read4[1]} tags={read4[2]}")

print("TUMOR")
mismatch_profile(open_tumor(), "tumor")
print()
print("NORMAL")
mismatch_profile(open_normal(), "normal")