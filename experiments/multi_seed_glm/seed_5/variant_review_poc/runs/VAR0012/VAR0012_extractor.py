import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos1, ref, alt = "chr4", 8147215, "A", "C"
pos0 = pos1 - 1
win = 60

out = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    alt_reads, ref_reads = [], []
    for r in f.fetch(chrom, pos0, pos0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # align ref position -> query index via get_blocks
        qi = None
        rp = r.reference_start
        qi_local = 0
        for (bstart, bend) in r.get_blocks():
            if bstart <= pos0 < bend:
                qi_local += (pos0 - bstart)
                qi = qi_local
                break
            qi_local += (bend - bstart)
        base = seq[qi] if qi is not None and qi < len(seq) else None
        rec = {"base": base, "start": r.reference_start, "reverse": r.is_reverse, "mq": r.mapping_quality}
        if base == alt:
            # count mismatches vs reference over a local window by comparing to ref sequence via the pileup is heavy;
            # instead count non-matching bases among the read's aligned pairs within +/-20bp using a lightweight approach: NM tag
            rec["nm"] = r.get_tag("NM") if r.has_tag("NM") else None
            alt_reads.append(rec)
    f.close()
    out[name] = {"alt_reads": alt_reads}

# neighboring-base context: per-base pileup of non-ref bases within +/-30bp among tumor reads
f = open_tumor()
from collections import defaultdict
mismatch_by_pos = defaultdict(int)
for r in f.fetch(chrom, pos0 - 30, pos0 + 31):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    rp = r.reference_start
    qi = 0
    aligned = []
    for (bstart, bend) in r.get_blocks():
        aligned.append((bstart, bend, qi))
        qi += (bend - bstart)
    seq = r.query_sequence
    for (bstart, bend, qstart) in aligned:
        for p in range(max(bstart, pos0 - 30), min(bend, pos0 + 31)):
            b = seq[qstart + (p - bstart)]
            mismatch_by_pos[p + 1] += (b != refA[p - pos0 + 30]) if False else 0
f.close()

# simpler: use pileup to count non-ref bases near site
f = open_tumor()
near = {}
for col in f.pileup(chrom, pos0 - 30, pos0 + 30, truncate=True, stepper="nofilter", min_base_quality=0):
    p = col.reference_pos + 1
    if not (pos0 - 29 <= col.reference_pos <= pos0 + 29):
        continue
    from collections import Counter
    c = Counter()
    for pread in col.pileups:
        if pread.is_refskip or pread.is_del:
            c["-"] += 1
            continue
        b = pread.alignment.query_sequence[pread.query_position]
        c[b] += 1
    nonref = sum(v for k, v in c.items() if k not in ("A", "T", "C", "G"))
    if col.reference_pos != pos0 and nonref > 0:
        near[p] = dict(c)
f.close()
out["tumor"]["other_nonref_positions_within_30bp"] = near
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0012/custom_check.json", "w"), indent=2)
print(json.dumps(out, indent=2))
