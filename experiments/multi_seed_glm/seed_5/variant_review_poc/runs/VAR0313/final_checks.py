#!/usr/bin/env python
"""Final checks for VAR0313: fragment grouping by read name (overlapping mates),
mate MQ/BQ concordance, and merge of custom window features into evidence.json."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr8", 66816933 - 1


def load(tag):
    bam = bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal()
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            r = dict(name=aln.query_name, mapq=int(aln.mapping_quality),
                     rev=bool(aln.is_reverse), dup=bool(aln.is_duplicate),
                     sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                     ref_start=int(aln.reference_start),
                     mate_start=int(aln.next_reference_start),
                     mate_rev=bool(aln.mate_is_reverse),
                     cigar=aln.cigarstring, rl=aln.query_length,
                     base=None, bq=None)
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    r["bq"] = int(aln.query_qualities[qpos])
            rows.append(r)
    bam.close()
    return rows


out = {}
for tag in ("tumor", "normal"):
    rows = load(tag)
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"])]
    frags = collections.defaultdict(list)
    for r in prim:
        frags[r["name"]].append(r)
    n_frags = len(frags)
    n_overlap_pairs = 0
    discordant = []
    for name, rs in frags.items():
        if len(rs) > 1 and len({x["base"] for x in rs}) > 1:
            discordant.append(dict(name=name, bases=[x["base"] for x in rs]))
        if len(rs) > 1:
            n_overlap_pairs += 1
        # mate coverage check: do mate reads cross this locus?
    # fragment-level: fragment start sites (leftmost coord of either mate)
    fstarts = set()
    for name, rs in prim_frags_check(frags) if False else []:  # placeholder
        pass
    # fragment start = min(ref_start, mate_start) per name
    frag_starts = set()
    for name, rs in frags.items():
        frag_starts.add(min([r["ref_start"] for r in rs] +
                            [r["mate_start"] if r["mate_start"] > 0 else r["ref_start"] for r in rs]))
    # any read on the locus whose mate also covers the locus?
    mate_cover = 0
    for r in prim:
        m0, m1 = r["mate_start"], r["ref_start"]
        if 0 < m0 <= POS0 + 1 < m0 + r["rl"] and m0 != m1:
            # mate reference span covers locus (approximate: mate anchored near it)
            mate_cover += 1
    out[tag] = dict(n_primary=len(prim), n_fragments_by_name=n_frags,
                    n_overlapping_fragment_pairs_at_locus=n_overlap_pairs,
                    discordant_overlaps=discordant,
                    n_distinct_fragment_starts_incl_mate=len(frag_starts),
                    reads_whose_mate_anchored_within_read_span=mate_cover,
                    mq_counts=dict(collections.Counter(r["mapq"] for r in prim)),
                    bq_of_alt=dict(collections.Counter(r["bq"] for r in prim if r["base"] == "G")),
                    read_lens=dict(collections.Counter(r["rl"] for r in prim).most_common(6)),
                    mate_rev_counts={"%s/%s" % k: v for k, v in collections.Counter(
                        (r["rev"], r["mate_rev"]) for r in prim).items()})
    print(tag, json.dumps(out[tag]))

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0313/evidence.json") as fh:
    ev = json.load(fh)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0313/custom_evidence.json") as fh:
    cust = json.load(fh)
ev["custom_features"] = {
    "derived_by": "VAR0313_extractor.py (modified copy of shared extractor; changes noted in adjudication)",
    "window_31bp_base_counts": {t: cust[t]["window"] for t in ("tumor", "normal")},
    "coverage_plusminus30": {t: cust[t]["coverage_30bp"] for t in ("tumor", "normal")},
    "locus_read_cigars": {t: {"n_reads_with_indel_op": cust[t]["n_reads_with_indel_in_cigar"],
                              "indel_ops": cust[t]["indel_ops"],
                              "top_cigars": cust[t]["sample_cigars"]} for t in ("tumor", "normal")},
    "fragment_level_checks": out,
}
# count minority bases outside the variant within the 31bp window
win_stats = {}
for t in ("tumor", "normal"):
    minority = 0
    tot = 0
    for line in cust[t]["window"]:
        pos = int(line.split(":")[0])
        body = line.split(": ", 1)[1]
        toks = body.split()
        counts = {}
        for b in toks[1:]:
            if ":" not in b:
                continue
            base, n = b.split(":")
            counts[base] = int(n)
        sub_tot = sum(counts.values())
        tot += sub_tot
        if pos == 66816933:
            continue
        if sub_tot:
            minority += sub_tot - max(counts.values())
    win_stats[t] = dict(total_base_calls=tot, minority_bases_outside_variant=minority)
ev["custom_features"]["window_mismatch_summary"] = win_stats
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0313/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged window_mismatch_summary:", json.dumps(win_stats))