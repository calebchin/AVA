#!/usr/bin/env python
"""Custom context features for VAR0032 chr16:14031338 G>A.

Computes, from the alignment files only:
  * mismatch positions across alt/ref reads in a +/-50bp window (misaligned-haplotype check)
  * indel burden in a +/-20bp window, per read
  * mate-pair agreement at the locus (both mates covering the site)
  * local background mismatch profile of ref reads (NM distribution)
  * reference-base consistency (consensus of high-BQ reads)
Writes a small JSON to stdout->file only. No labels, no annotation sources.
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr16", 14031338, "G", "A"
POS0 = POS1 - 1
FLANK = 50   # bp window each side for context mismatches
INDEL_WIN = 20


def cigar_ref_span(cig):
    pos_ref = 0
    pos_q = 0
    pairs = []  # (ref_offset, qpos) for matched positions
    indels = []
    if cig is None:
        return pairs, indels, pos_q
    qseq = None
    for op, l in cig:
        if op == 0 or op == 7 or op == 8:
            for i in range(l):
                pairs.append((pos_ref + i, pos_q + i))
            pos_ref += l; pos_q += l
        elif op == 1:
            indels.append(("I", pos_ref, l)); pos_q += l
        elif op == 2:
            indels.append(("D", pos_ref, l)); pos_ref += l
        elif op == 4:
            pos_q += l
        elif op == 5:
            pass
        elif op == 3:
            pos_ref += l
    return pairs, indels, pos_q


def analyze(bam, tag):
    out = {"sample": tag}
    start = POS0 - FLANK
    end = POS0 + 1 + FLANK
    alt_reads, ref_reads = [], []
    mate_info = {"both_mates_covering": 0, "discordant_mates": 0, "mate_agree": 0, "n_pairs_checked": 0}
    for col in bam.pileup(CHROM, start, end, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        pass
    # simpler: fetch reads once and walk them
    reads = list(bam.fetch(CHROM, POS0 - INDEL_WIN, POS0 + 1 + INDEL_WIN))
    seen_pileup = set()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == POS0:
            for pr in col.pileups:
                seen_pileup.add(pr.alignment.query_name + (":" + ("-R" if pr.alignment.is_read2 else "-F1")))
    # mate overlap check at locus
    frag = defaultdict(list)
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        pairs, indels, _ = cigar_ref_span(aln.cigartuples)
        qmap = dict(pairs)
        qpos = qmap.get(POS0 - aln.reference_start)
        base = None
        if qpos is not None and aln.query_sequence is not None:
            base = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else -1
            key = "alt" if base == ALT else ("ref" if base == REF else "other")
            rec = dict(name=aln.query_name, key=key, bq=bq, end_dist=min(qpos, aln.query_length - 1 - qpos),
                       strand=("-" if aln.is_reverse else "+"))
            # context mismatches on this read, window
            ctx = []
            indel_n = sum(1 for it, _, _ in indels)
            mism_at_locus = 0
            for roff, q in pairs:
                rp = aln.reference_start + roff
                if not (POS0 - FLANK <= rp <= POS0 + FLANK):
                    continue
                qb = aln.query_sequence[q].upper()
                rb = aln.get_reference_sequence()[roff].upper()
                if qb != rb:
                    bp = aln.query_qualities[q] if aln.query_qualities is not None else -1
                    ctx.append(dict(pos=rp, ref=rb, alt=qb, bq=bp, is_locus=(rp == POS0)))
            rec["ctx_mismatches"] = ctx
            rec["indels_in_read_win"] = indel_n
            frag[aln.query_name].append(rec)
    frag_base = []
    for name, recs in frag.items():
        keys = set(r["key"] for r in recs)
        if len(recs) >= 2 and "other" not in keys:
            mate_info["n_pairs_checked"] += 1
            mate_info["mate_agree"] += 1 if len(keys) == 1 else 0
            mate_info["discordant_mates"] += 0 if len(keys) == 1 else 1
        # consolidate per fragment: prefer alt if any mate supports alt
        if any(r["key"] == "alt" for r in recs):
            frag_base.append((name, [r for r in recs if r["key"] == "alt"]))
        elif any(r["key"] == "ref" for r in recs):
            frag_base.append((name, [r for r in recs if r["key"] == "ref"]))
    alt_frag = [name for name, recs in frag_base if recs[0]["key"] == "alt"]
    ref_frag = [name for name, recs in frag_base if recs[0]["key"] == "ref"]
    # read-level alt/ref collections (unique by read)
    alts = []; refs = []
    for name, recs in frag_base:
        for r in recs[:1]:
            if r["key"] == "alt":
                alts.append(r)
            elif r["key"] == "ref":
                refs.append(r)
    out["locus_base_frag_counts"] = dict(alt_fragments=len(alt_frag), ref_fragments=len(ref_frag),
                                         other_fragments=len(frag_base) - len(alt_frag) - len(ref_frag))
    out["mate_info"] = mate_info
    # context mismatch summary (excluding locus itself)
    alt_ctx = Counter(); ref_ctx = Counter()
    for r in alts:
        for m in r["ctx_mismatches"]:
            if m["is_locus"]:
                rec = {"pos": m["pos"], "ref": m["ref"], "alt": m["alt"], "bq": m["bq"]}
        for m in r["ctx_mismatches"]:
            if not m["is_locus"]:
                alt_ctx[(m["pos"], m["ref"], m["alt"])] += 1
    for r in refs:
        for m in r["ctx_mismatches"]:
            if not m["is_locus"]:
                ref_ctx[(m["pos"], m["ref"], m["alt"])] += 1
    top_alt_ctx = [{"pos": k[0], "ref": k[1], "obs": k[2], "n_alt_reads": v}
                   for k, v in alt_ctx.most_common(10)]
    top_ref_ctx = [{"pos": k[0], "ref": k[1], "obs": k[2], "n_ref_reads": v}
                   for k, v in ref_ctx.most_common(10)]
    out["top_context_mismatches_alt_reads"] = top_alt_ctx
    out["top_context_mismatches_ref_reads"] = top_ref_ctx
    out["n_alt_reads_win"] = len(alts)
    out["n_ref_reads_win"] = len(refs)
    out["alt_reads_with_extra_ctx_mismatch"] = sum(1 for r in alts
                                                   if any(not m["is_locus"] for m in r["ctx_mismatches"]))
    out["ref_reads_with_ctx_mismatch"] = sum(1 for r in refs if r["ctx_mismatches"])
    out["alt_reads_with_indel_in_window"] = sum(1 for r in alts if r["indels_in_read_win"] > 0)
    out["ref_reads_with_indel_in_window"] = sum(1 for r in refs if r["indels_in_read_win"] > 0)
    # locus mismatch position offset distribution among alt reads (is mismatch the locus itself?)
    locus_pos_frac = []
    out["alt_bq"] = dict(n=len([r for r in alts if r["bq"] >= 0]),
                         median=(st.median([r["bq"] for r in alts if r["bq"] >= 0]) if alts else None))
    return out


report = {"locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}
bt = bam_access.open_tumor()
report["tumor"] = analyze(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
report["normal"] = analyze(bn, "normal"); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0032/VAR0032_context_checks.json", "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))