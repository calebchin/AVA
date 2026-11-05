#!/usr/bin/env python
"""Custom extra-context extractor for VAR0143 (my modified copy, second stage).

Changes vs the shared script:
1. NM baseline of REF reads at the site (is alt-NM elevated vs background?)
2. Neighbor-error context: per-position mismatch counts (esp. C>T) in a +-30bp
   window among tumor reads, with strand + BQ, to see if this is a local
   error-prone stretch.
3. Fragment/mate check: for the two alt reads sharing ref_start 121239317,
   are they the two ends of one fragment (mate coordinates)?
4. BQ distribution of the alt base with full per-read detail incl. read length
   and position along read.
"""
import os, sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 121239329, "C", "T"
POS0 = POS1 - 1
FLANK = 30

def main():
    out = {}
    # ---------- TUMOR ----------
    bam = bam_access.open_tumor()
    site_reads = []
    # per-position mismatch ledger across a window
    mut_ledger = defaultdict(list)  # pos -> list of (base, bq, strand, is_C_to_T)
    cov_ledger = Counter()
    # first pass: modal base per position (no fasta available; modal ~ reference
    # at these depths and this window is checked to be modal-consistent)
    modal = {}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        cnt = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            cnt[aln.query_sequence[qpos].upper()] += 1
        if cnt:
            modal[col.reference_pos] = cnt.most_common(1)[0][0]
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cov_ledger[p] = 0
        refbase = modal.get(p)
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
            cov_ledger[p] += 1
            if refbase and base != refbase:
                mut_ledger[p].append((base, bq, "-" if aln.is_reverse else "+",
                                      refbase == "C" and base == "T"))
        if p == POS0:
            for pr in col.pileups:
                aln = pr.alignment
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                site_reads.append(dict(
                    base=b, bq=bq, mapq=int(aln.mapping_quality),
                    strand="-" if aln.is_reverse else "+",
                    nm=nm, qpos=qpos, qlen=aln.query_length,
                    start=aln.reference_start,
                    mate_start=aln.next_reference_start,
                    name=aln.query_name,
                ))
    ref_nm = sorted(r["nm"] for r in site_reads if r["base"] != ALT and r["nm"] is not None)
    n_ref = len(ref_nm)
    out["tumor_ref_nm"] = dict(
        n=n_ref,
        median=ref_nm[n_ref // 2] if n_ref else None,
        mean=round(sum(ref_nm) / n_ref, 3) if n_ref else None,
        ge3=sum(1 for x in ref_nm if x >= 3),
    )
    # neighbor mismatch context (only positions with >=20x coverage)
    nb = []
    for p in sorted(mut_ledger):
        if abs(p - POS0) > FLANK or cov_ledger[p] < 20:
            continue
        for base, bq, strand, ct in mut_ledger[p]:
            nb.append(dict(pos=p - POS0, base=base, bq=bq, strand=strand, c_to_t=ct))
    out["window_mismatches"] = nb
    out["window_summary"] = dict(
        n_mismatch=len(nb),
        n_ct=sum(1 for x in nb if x["c_to_t"]),
        positions_with_mismatch=len(set(x["pos"] for x in nb)),
        n_mismatch_fwd=sum(1 for x in nb if x["strand"] == "+"),
    )
    # alt-read fragment check
    alt = [r for r in site_reads if r["base"] == ALT]
    out["alt_reads_detail"] = []
    for r in alt:
        out["alt_reads_detail"].append(dict(
            name=r["name"], strand=r["strand"], bq=r["bq"], mapq=r["mapq"],
            nm=r["nm"], qpos=r["qpos"], qlen=r["qlen"],
            dist_to_end=min(r["qpos"], r["qlen"] - 1 - r["qpos"]),
            start=r["start"], mate_start=r["mate_start"]))
    starts = Counter(r["start"] for r in alt)
    # if two reads share a start AND are mates of each other, they are one fragment
    if len(alt) >= 2:
        frag_groups = defaultdict(list)
        for r in alt:
            key = tuple(sorted((r["start"], r["mate_start"])))
            frag_groups[key].append(r["name"])
        out["alt_fragment_pairs"] = {str(k): v for k, v in frag_groups.items() if len(v) > 1}
    bam.close()

    # ---------- NORMAL: same window context ----------
    bamn = bam_access.open_normal()
    nmuts = []
    nmodal = {}
    for col in bamn.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                           stepper="nofilter", max_depth=1_000_000,
                           min_base_quality=0, ignore_overlaps=False):
        cnt = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            cnt[aln.query_sequence[qpos].upper()] += 1
        if cnt:
            nmodal[col.reference_pos] = cnt.most_common(1)[0][0]
    for col in bamn.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                           stepper="nofilter", max_depth=1_000_000,
                           min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
            refbase = nmodal.get(p)
            if refbase and base != refbase:
                nmuts.append(dict(pos=p - POS0, base=base, bq=bq,
                                  strand="-" if aln.is_reverse else "+",
                                  c_to_t=(refbase == "C" and base == "T")))
    out["normal_window_summary"] = dict(
        n_mismatch=len(nmuts), n_ct=sum(1 for x in nmuts if x["c_to_t"]),
        n_mismatch_fwd=sum(1 for x in nmuts if x["strand"] == "+"))
    out["normal_window_mismatches"] = nmuts
    bamn.close()

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_context.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()