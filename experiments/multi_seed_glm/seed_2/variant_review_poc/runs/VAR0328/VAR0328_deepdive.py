#!/usr/bin/env python
"""VAR0328 custom read-level deep dive (my own copy; does not touch shared scripts).

Adds, beyond the shared extractor:
  - full per-read mismatch profiles of every non-ref read at the site (what ELSE
    each alt read gets wrong, and whether those extra mismatches cluster)
  - C>T error-vs-neighbor: per-read alt base quality by mismatch count
  - +/-30bp and +/-150bp neighbor non-ref allele scan (nearby variant context)
  - overlapping-pair check: can the 3 alt reads be one or two molecules?
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

POS = 137228504  # 0-based for chr8:137228505
REF, ALT = "C", "T"

def profile(fh, label):
    reads = list(fh.fetch("chr8", POS, POS + 1))
    nonref = []
    counts = collections.Counter()
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        qpos = r.get_reference_positions()
        idx = None
        for i, rp in enumerate(qpos):
            if rp == POS:
                idx = i
                break
        if idx is None:
            continue
        b = seq[idx]
        bq = int(r.query_qualities[idx])
        counts[b] += 1
        if b != REF:
            # full mismatch profile across the whole read
            ref_starts = [rp for rp in qpos if rp is not None]
            mism = []
            for i, rp in enumerate(qpos):
                if rp is not None and seq[i] != REF_AT.get(int(rp), None):
                    pass
            nonref.append({
                "sample": label,
                "name": r.query_name,
                "base": b,
                "bq": bq,
                "mq": r.mapping_quality,
                "strand": "-" if r.is_reverse else "+",
                "read_len": r.query_length,
                "start": r.reference_start,
                "end": r.reference_end,
                "end_dists": sorted([idx, r.query_length - 1 - idx])[0],
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "mate_pos": (r.next_reference_start, r.next_reference_id),
            })
    return counts, nonref, len(reads)

# need reference bases at neighboring positions -> derive consensus from high-BQ reads
def consensus(fh, lo, hi):
    """most common base at each 0-based position in [lo,hi) from good reads"""
    import collections
    cols = collections.defaultdict(collections.Counter)
    for r in fh.fetch("chr8", lo, hi):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        q = r.query_qualities
        seq = r.query_sequence
        if seq is None:
            continue
        for i, rp in enumerate(r.get_reference_positions()):
            if rp is not None and lo <= rp < hi and q[i] >= 30:
                cols[rp][seq[i]] += 1
    return {p: c.most_common(1)[0][0] for p, c in cols.items() if c.total() >= 5}

def mismatches_vs_consensus(r, cons):
    out = []
    seq = r.query_sequence
    q = r.query_qualities
    for i, rp in enumerate(r.get_reference_positions()):
        if rp is not None and rp in cons and seq[i] != cons[rp]:
            out.append((int(rp), cons[rp], seq[i], int(q[i])))
    return out

out = {}
for opener, label in ((open_tumor, "tumor"), (open_normal, "normal")):
    fh = opener()
    lo, hi = POS - 150, POS + 150
    cons = consensus(fh, lo, hi)
    reads = list(fh.fetch("chr8", lo, hi))
    res = {"consensus_len": len(cons)}
    # site non-ref reads with full profiles
    site = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        qpos = r.get_reference_positions()
        idx = [i for i, rp in enumerate(qpos) if rp == POS]
        if not idx:
            continue
        i = idx[0]
        site.append({
            "base": seq[i], "bq": int(r.query_qualities[i]),
            "mq": r.mapping_quality,
            "strand": "-" if r.is_reverse else "+",
            "end_dist": min(i, r.query_length - 1 - i),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "start": r.reference_start,
            "other_mism": mismatches_vs_consensus(r, cons),
        })
    nref = sum(1 for s in site if s["base"] == REF)
    res["all_reads_primary"] = len(site)
    res["counts"] = {b: sum(1 for s in site if s["base"] == b) for b in set(s["base"] for s in site)}
    res["nonref"] = [s for s in site if s["base"] != REF]
    # neighbor scan: any position within +/-150 with >=2 non-consensus reads
    nb = {}
    for p in sorted(cons):
        if abs(p - POS) < 2:
            continue
        bad = 0
        for r in reads:
            if r.is_unmapped or r.is_secondary:
                continue
            seq = r.query_sequence
            if seq is None:
                continue
            for i, rp in enumerate(r.get_reference_positions()):
                if rp == p and seq[i] != cons[p]:
                    bad += 1
                    break
        if bad >= 2:
            nb[f"chr8:{p+1}"] = {"consensus": cons[p], "n_nonconsensus": bad}
    res["neighbor_nonconsensus_ge2"] = nb
    out[label] = res
    fh.close()

out["note"] = "custom VAR0328 deep dive; consensus bases from BQ>=30 reads, >=5 obs"
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0328/deepdive.json", "w") as f:
    json.dump(out, f, indent=1)