#!/usr/bin/env python
"""Custom derived analysis for VAR0213 chr14:31824554 C>T.

Based on the shared extractor (copied locally, then reduced + extended). It opens
the two alignment files via bam_access and computes, at read level:
  1. Local background substitution profile: over +/- 60 bp around the locus, the
     per-strand mismatch (non-ref base) rate classified by ref->obs substitution,
     to see if a C>T error on forward-strand reads is part of the local error
     background (many singletons) at comparable rate.
  2. Count of distinct positions in that window showing >=2 alt-like reads with
     distinct fragment starts (i.e., is 3 supporting reads unusual here?).
  3. Fragments supporting the alt at the locus: read/mate pair agreement (do both
     mates of the same fragment show T = independent-ish support, or is support
     from a single noisy read?).
Only alignment-file evidence; no labels, annotations, callsets, VAFs.
"""
import sys, os, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 31824554, "C", "T"
POS0 = POS1 - 1
FLANK = 60

out = {"variant_id": "VAR0213", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}


def sample_profile(bam, sample):
    # Fetch the reference sequence used by reads: take consensus of forward reads
    # per window position (proxy for ref base since ref fraction is ~100%).
    # Simpler: pull ref bases from reads themselves; collect per position the most
    # common base among high-BQ forward reads, then tally mismatches per strand.
    win_reads = []
    for read in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        if read.is_unmapped or read.query_sequence is None:
            continue
        win_reads.append(read)

    # position -> list of (base, bq, strand)
    col = collections.defaultdict(list)
    for read in win_reads:
        seq = read.query_sequence
        qual = read.query_qualities
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            if POS0 - FLANK <= rp <= POS0 + FLANK:
                bq = int(qual[qp]) if qual is not None else None
                col[rp].append((seq[qp].upper(), bq, "+" if not read.is_reverse else "-"))

    # reference consensus per position (majority among BQ>=25)
    refbase = {}
    for rp, obs in col.items():
        high = [b for b, bq, s in obs if bq is not None and bq >= 25]
        if high:
            refbase[rp] = collections.Counter(high).most_common(1)[0][0]

    # substitution tally per (refbase, obs) per strand, BQ>=20 only
    subs = collections.Counter()
    cov = collections.Counter()
    for rp, obs in col.items():
        rb = refbase.get(rp)
        if rb is None:
            continue
        for b, bq, s in obs:
            if bq is None or bq < 20:
                continue
            cov[(rb, s)] += 1
            if b != rb:
                subs[(rb, b, s)] += 1

    pos0subs = []  # per nonconsensus count per position (BQ>=20), excluding the locus
    for rp in sorted(refbase):
        rb = refbase[rp]
        n = sum(1 for b, bq, s in col[rp] if b != rb and bq is not None and bq >= 20)
        pos0subs.append((rp + 1, rb, n))

    res = {
        "window_reads": len(win_reads),
        "locus_refbase": refbase.get(POS0),
        "top_substitutions_sample": {
            f"{rb}>{ob}|strand{s}": {"count": c, "cov_at_pos": cov[(rb, s)]}
            for (rb, ob, s), c in subs.most_common(8)
        },
        "positions_with_ge2_nonconsensus_reads": sum(1 for _, _, n in pos0subs if n >= 2),
        "positions_with_ge1_nonconsensus_reads": sum(1 for _, _, n in pos0subs if n >= 1),
        "positions_scored": len(pos0subs),
        "c_to_locus_alt_per_strand_cov": {("F" if s == "+" else "R"): cov.get((REF, s), 0) for s in "+-"},
    }

    # fragment-level detail for alt reads at the locus
    frags = []
    seen = set()
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        qpos = read.query_position if False else None
        # locate base at POS0
        qp = None
        for p, r in read.get_aligned_pairs(matches_only=True):
            if r == POS0:
                qp = p
                break
        if qp is None:
            continue
        b = read.query_sequence[qp].upper()
        bq = int(read.query_qualities[qp]) if read.query_qualities is not None else None
        name = read.query_name
        frag_key = ("M" if read.is_read1 else "m") if False else (read.is_read1, name)
        if name in seen:
            rec = [f for f in frags if f["qname"] == name]
            if rec:
                rec0 = rec[0]
        else:
            seen.add(name)
            frags.append(dict(qname=name, rg=read.reference_start + 1,
                              frag_start=min(read.reference_start + 1,
                                             (read.next_reference_start or -1) + 1) if read.next_reference_start is not None else None,
                              is_read1=bool(read.is_read1)))
        rec0 = [f for f in frags if f["qname"] == name][0]
        rec0.setdefault("obs", []).append(dict(
            read=(1 if read.is_read1 else 2), base=b, bq=bq,
            strand=("-" if read.is_reverse else "+"),
            qpos=qp, qlen=read.query_length, nm=read.get_tag("NM") if read.has_tag("NM") else None,
            mapq=int(read.mapping_quality)))
    res["alt_fragments"] = [f for f in frags if any(o["base"] == ALT for o in f["obs"])]
    res["fragments_spanning_locus_with_both_mates"] = sum(1 for f in frags if len(f["obs"]) == 2)
    return res


bt = bam_access.open_tumor()
out["tumor"] = sample_profile(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
out["normal"] = sample_profile(bn, "normal"); bn.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0213/derived_features.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))