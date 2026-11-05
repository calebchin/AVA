#!/usr/bin/env python
"""Custom follow-up for VAR0215 (chr16:35201211 T>C): why are all 7 alt reverse-strand?

Modified copy of extract_pileup_features.py diagnostics, run only as a scratch
analysis (not replacing the main evidence.json). Added features:
  - neighborhood window pileup (ref/consensus vs observed, by strand) to detect a
    localized strand-specific mismatch pattern around the locus
  - per-alt-read: full read-level view (mate mapq/pos, cigar of mismatch, read length,
    position of site within read, neighboring bases at qpos-1/qpos+1)
  - normal-side check at same window for reverse-strand mismatch rate
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr16", 35201211
POS0 = POS1 - 1
REF, ALT = "T", "C"
WIN = 100  # +/- bp window for neighborhood profile

def profile_window(bam, label):
    # per-position base counts by strand across window
    counts = collections.defaultdict(lambda: collections.defaultdict(
        lambda: collections.Counter({"f": 0, "r": 0})))  # pos -> base -> {'f':n,'r':n}
    depth = collections.Counter()
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=100000,
                          min_base_quality=0, ignore_overlaps=False):
        p0 = col.reference_pos
        depth[p0 + 1] = 0  # init
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            side = "r" if aln.is_reverse else "f"
            counts[p0 + 1][base][side] += 1
        depth[p0 + 1] = len(col.pileups)
    return counts, depth

def consensus_and_mismatches(counts):
    """For each position: consensus = most common base. Mismatch rate for each strand,
    and list of non-consensus base counts by strand. Returns list of records."""
    recs = []
    for p, per_base in sorted(counts.items()):
        tot = collections.Counter()
        for b, s in per_base.items():
            tot[b] += s["f"] + s["r"]
        if not tot or sum(tot.values()) < 10:
            continue
        cons = tot.most_common(1)[0][0]
        rec = {"pos": p, "cons": cons, "depth": sum(tot.values())}
        for b, s in per_base.items():
            if b != cons:
                rec[f"mm_{b}_f"] = s["f"]
                rec[f"mm_{b}_r"] = s["r"]
        recs.append(rec)
    return recs

bt = bam_access.open_tumor()
counts_t, depth_t = profile_window(bt, "tumor")
print("== TUMOR neighborhood (positions with any non-consensus base, +/-100bp) ==")
for r in consensus_and_mismatches(counts_t):
    mms = {k: v for k, v in r.items() if k.startswith("mm_") and v > 0}
    tag = " <<< POS" if r["pos"] == POS1 else ""
    if mms or tag:
        print(f"  pos={r['pos']} cons={r['cons']} depth={r['depth']} mism_by_strand={mms}{tag}")

# alt reads detail: mate info + context bases
print("\n== TUMOR alt reads: detail ==")
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=100000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        if base != ALT:
            continue
        seq, qual = aln.query_sequence, aln.query_qualities
        bq = qual[qpos]
        side = "r" if aln.is_reverse else "f"
        ctx = seq[max(0, qpos - 4):qpos] + "/" + seq[qpos] + "/" + seq[qpos + 1:qpos + 5]
        mate_chrom = None if aln.mate_is_unmapped else "same" if aln.next_reference_id == aln.reference_id else "diff"
        mpos = aln.next_reference_start + 1
        mq = aln.mate_is_reverse
        # distance of site from both ends explicitly
        qlen = aln.query_length
        print(f"  start={aln.reference_start+1} end={aln.reference_end+1} qlen={qlen} strand={side} "
              f"qpos={qpos} dist_l={qpos+1} dist_r={qlen-qpos} bq={bq} mapq={aln.mapping_quality} "
              f"NM={aln.get_tag('NM')} mate={'unmapped' if aln.mate_is_unmapped else f'{mate_chrom}@{mpos}' } "
              f"mrevgap={aln.next_reference_id} ctx(4/site/4)={ctx}")

# alt-read mates: do their mates overlap this locus? (fragment double-support check)
print("\n== TUMOR: per-position mismatch profile aggregated by strand across window ==")
tot_f = tot_r = 0
mm_f = mm_r = 0
for r in consensus_and_mismatches(counts_t):
    for k in list(r):
        if k.startswith("mm_"):
            if k.endswith("_f"):
                tot_f += r["depth"]; mm_f += r[k]
            else:
                tot_r += r["depth"]; mm_r += r[k]
print(f"  strand-aware base-slots window: fwd={tot_f} rev={tot_r}; non-consensus fwd={mm_f} rev={mm_r}")

# C>T / G>A signature in raw read space by strand? Check mismatch type distribution
print("\n== TUMOR: mismatch type by strand (window) ==")
typ_f = collections.Counter(); typ_r = collections.Counter()
for p, per_base in counts_t.items():
    tot = collections.Counter()
    for b, s in per_base.items():
        tot[b] += s["f"] + s["r"]
    if not tot or sum(tot.values()) < 10:
        continue
    cons = tot.most_common(1)[0][0]
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    for b, s in per_base.items():
        if b == cons:
            continue
        # read-space substitution cons>b on that raw-read side
        typ_f[(cons, b)] += s["f"]; typ_r[(comp.get(cons, "?"), comp.get(b, "?"))] += s["r"]
print("  forward-space:", dict(typ_f))
print("  reverse-space (orig fragment after revcomp):", dict(typ_r))
bt.close()

bn = bam_access.open_normal()
print("\n== NORMAL neighborhood mismatches (any) ==")
counts_n, _ = profile_window(bn, "normal")
n_any = consensus_and_mismatches(counts_n)
mm_rows = [r for r in n_any if any(v > 0 for k, v in r.items() if k.startswith("mm_"))]
print(f"  positions with mismatches in +/-100bp: {len(mm_rows)}")
for r in mm_rows[:12]:
    mms = {k.strip('mm_'): v for k, v in r.items() if k.startswith('mm_') and v > 0}
    print(f"  pos={r['pos']} cons={r['cons']} depth={r['depth']} {mms}")
bn.close()
print("\nOK")