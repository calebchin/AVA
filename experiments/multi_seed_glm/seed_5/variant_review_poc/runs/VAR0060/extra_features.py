"""Extra derived features for VAR0060 chr15:37614558 T>A."""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr15", 37614558, "T", "A"
POS0 = POS1 - 1
FLANK = 15  # window around variant for per-read mismatch context


def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper() if aln.query_sequence else None
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            # per-read mismatch positions within window (excluding the variant site itself)
            mm = []
            if aln.query_sequence and aln.cigartuples:
                ref_pos = aln.reference_start
                q_off = 0
                for op, ln in aln.cigartuples:
                    if op in (0, 7, 8):
                        rseq = aln.get_reference_sequence()[ref_pos:ref_pos + ln]
                        qseq = aln.query_sequence[q_off:q_off + ln]
                        qqual = aln.query_qualities[q_off:q_off + ln] if aln.query_qualities else None
                        for i in range(ln):
                            rp = ref_pos + i
                            if abs(rp - POS0) <= FLANK and rp != POS0:
                                rq = rseq[i].upper() if i < len(rseq) else None
                                qb = qseq[i].upper()
                                qual = int(qqual[i]) if qqual is not None and i < len(qqual) else None
                                if rq and qb and rq != qb:
                                    mm.append(dict(pos=rp, ref=rq, alt=qb, bq=qual))
                        ref_pos += ln
                        q_off += ln
                    elif op == 1:
                        q_off += ln
                    elif op == 2:
                        ref_pos += ln
            rows.append(dict(qname=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                             nm=nm, end_dist=min(qpos, len(aln.query_sequence) - 1 - qpos),
                             qpos=qpos, qlen=len(aln.query_sequence),
                             start=int(aln.reference_start), mismatches=mm))
    return rows


def summarize(rows, tag):
    out = {}
    for base, key in ((REF, "ref"), (ALT, "alt")):
        sub = [r for r in rows if r["base"] == base]
        nms = [r["nm"] for r in sub if r["nm"] is not None]
        out[key] = dict(n=len(sub),
                        nm_mean=round(st.mean(nms), 2) if nms else None,
                        nm_median=st.median(nms) if nms else None,
                        nm_min=min(nms) if nms else None,
                        nm_max=max(nms) if nms else None,
                        rev=sum(1 for r in sub if r["rev"]),
                        fwd=sum(1 for r in sub if not r["rev"]))
    print(f"[{tag}] ref: {json.dumps(out['ref'])}")
    print(f"[{tag}] alt: {json.dumps(out['alt'])}")

    alt_rows = [r for r in rows if r["base"] == ALT]
    for r in alt_rows:
        mms = [f"{m['pos']}>{m['ref']}>{m['alt']}(bq{m['bq']})" for m in r["mismatches"]]
        print(f"  alt-read {r['qname']} strand={'-' if r['rev'] else '+'} bq={r['bq']} "
              f"mapq={r['mapq']} nm={r['nm']} qpos={r['qpos']}/{r['qlen']} end_dist={r['end_dist']} "
              f"start={r['start']} extra_mm_in_window={mms}")

    # ref-read NM baseline (both strands separately, since alt reads are all reverse)
    ref_rows = [r for r in rows if r["base"] == REF]
    for lbl, sel in (("ref fwd", [r for r in ref_rows if not r["rev"]]),
                     ("ref rev", [r for r in ref_rows if r["rev"]])):
        nms = [r["nm"] for r in sel if r["nm"] is not None]
        if nms:
            print(f"  {tag} {lbl}: n={len(sel)} nm mean={st.mean(nms):.2f} med={st.median(nms)} "
                  f"min={min(nms)} max={max(nms)}")

    # alt reads' extra mismatches per read
    if alt_rows:
        counts = [len(r["mismatches"]) for r in alt_rows]
        print(f"  {tag} alt extra-mismatch counts in +/-{FLANK}bp: {counts}")
    return out


tumor = collect(bam_access.open_tumor())
normal = collect(bam_access.open_normal())
res = dict(tumor=summarize(tumor, "TUMOR"), normal=summarize(normal, "NORMAL"))

# mismatch-position clustering across alt reads: do alt reads share extra mismatch positions?
alt_rows = [r for r in tumor if r["base"] == ALT] + [r for r in normal if r["base"] == ALT]
from collections import Counter
c = Counter(m["pos"] for r in tumor if r["base"] == ALT for m in r["mismatches"])
print("TUMOR alt-read extra-mismatch positions:", dict(c))
c_ref = Counter(m["pos"] for r in tumor if r["base"] == REF for m in r["mismatches"])
top_ref = c_ref.most_common(10)
print("TUMOR ref-read extra-mismatch positions (top):", top_ref)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0060/extra_features.json", "w") as fh:
    json.dump(res, fh, indent=2)