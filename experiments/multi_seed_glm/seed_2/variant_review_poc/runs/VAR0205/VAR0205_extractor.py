#!/usr/bin/env python
"""VAR0205 custom derived-features view (my copy; read-only, blind).

Adds to the shared extractor:
 1. REF-read baselines (NM, softclip, mapq, BQ) as a comparison to alt reads.
 2. Extra-mismatch profile in a +/-50bp window: alt reads vs ref reads, counted
    against a ref-read consensus (majority base at each position). If the alt
    reads are misaligning (paralog/dup context) they carry extra mismatches.
 3. Read-level detail for every alt read (tumor + normal): strand, read length,
    distance to 5'/3' end, BQ, mapq, NM, softclip, mate position, insert size.
 4. Off-target low-frequency alleles in the window (region misalignment noise).
Touches only the two alignment files via bam_access. No verdicts here.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 226013, "T", "C"
POS0 = POS1 - 1
WIN = 50
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "custom_view.json")


def window_analysis(bam):
    ref_per_read = {}
    for alt_run in (False, True):
        pass
    # pass 1: consensus of ref-base-at-target? No: consensus per window position,
    # excluding the target column (where we substitute the given REF allele).
    col_counts = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + 1 + WIN, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, truncate=False):
        rpos = col.reference_pos
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
            c[aln.query_sequence[qpos].upper()] += max(1, int(bq) // 10)
        if sum(c.values()) >= 20:
            col_counts[rpos] = c
    consensus = {rpos: c.most_common(1)[0][0] for rpos, c in col_counts.items() if rpos != POS0}
    # low-frequency off-target allele burden per column (noise indicator)
    off_target = []
    for rpos, c in sorted(col_counts.items()):
        if rpos == POS0:
            continue
        tot = sum(c.values())
        top, topn = c.most_common(1)[0]
        others = [(b, n) for b, n in c.items() if b != top]
        if others:
            off_target.append(dict(offset=rpos - POS0, depth=round(tot, 1),
                                   minor=", ".join(f"{b}:{n}" for b, n in sorted(others, key=lambda x: -x[1]))[:40]))
    # pass 2: per-read extra mismatches in window, split by base at target
    res = {"ref": [], "alt": [], "other": []}
    alt_detail = []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + 1 + WIN):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        tgt = None
        tgt_bq = None
        tgt_qpos = None
        mm = []
        for q, r in aln.get_aligned_pairs(matches_only=True):
            if r is None or not (POS0 - WIN <= r <= POS0 + WIN):
                continue
            qb = aln.query_sequence[q].upper()
            bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
            if r == POS0:
                tgt, tgt_bq, tgt_qpos = qb, bq, q
                continue
            rb = consensus.get(r)
            if rb and qb != rb:
                mm.append((r - POS0, qb, rb, bq))
        if tgt is None:
            continue
        grp = "alt" if tgt == ALT else ("ref" if tgt == REF else "other")
        qlen = aln.query_length or len(aln.query_sequence)
        res[grp].append(dict(extra_mm=len(mm), name=aln.query_name, strand="-" if aln.is_reverse else "+"))
        if grp != "ref":
            alt_detail.append(dict(
                name=aln.query_name, strand="-" if aln.is_reverse else "+",
                mapq=int(aln.mapping_quality), bq_t=tgt_bq, qpos=tgt_qpos, read_len=qlen,
                dist5=tgt_qpos, dist3=qlen - 1 - tgt_qpos,
                start=int(aln.reference_start), end=int(aln.reference_end),
                mate_pos=aln.next_reference_start, tlen=aln.template_length,
                nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                cigar=aln.cigarstring, extra_mm_in_win=mm))
    return consensus, off_target, res, alt_detail


def summarize(reads, key):
    vals = [r[key] for r in reads if r is not None]
    if not vals:
        return None
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3), min=min(vals), max=max(vals))


def main():
    out = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        consensus, off_target, res, alt_detail = window_analysis(bam)
        bam.close()
        out[label] = dict(
            n_ref_reads=len(res["ref"]),
            n_alt_reads=len(res["alt"]),
            n_other_reads=len(res["other"]),
            ref_extra_mm=Counter(r["extra_mm"] for r in res["ref"]),
            alt_extra_mm=Counter(r["extra_mm"] for r in res["alt"]),
            off_target_minor_alleles=[o for o in off_target if o["minor"]],
            alt_read_detail=alt_detail,
            ref_read_sample=[r for r in res["ref"]][:5],
        )
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2, default=str)
    # concise print
    for label, d in out.items():
        print(f"--- {label} ---")
        print("counts ref/alt/other:", d["n_ref_reads"], d["n_alt_reads"], d["n_other_reads"])
        print("ref extra_mm hist:", dict(d["ref_extra_mm"]), " alt extra_mm hist:", dict(d["alt_extra_mm"]))
        print("off-target minor alleles:", d["off_target_minor_alleles"][:12])
        for r in d["alt_read_detail"]:
            print(" ALTREAD", {k: r[k] for k in ("name", "strand", "mapq", "bq_t", "read_len", "dist5", "dist3", "start", "end", "mate_pos", "tlen", "nm", "softclip")},
                  "extra_mm:", r["extra_mm_in_win"])


if __name__ == "__main__":
    main()