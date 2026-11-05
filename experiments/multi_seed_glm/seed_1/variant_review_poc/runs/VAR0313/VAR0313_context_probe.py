#!/usr/bin/env python
"""VAR0313 custom context probe (appended to my extractor copy of shared code).
Adds: +/-35bp window pileup in tumor & normal, indel events near the locus,
strand breakdown of near-end alt reads, and identity of the del_or_skip reads.
Read-only over the alignment files via bam_access."""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 66816933, "C", "G"
POS0 = POS1 - 1
W = 35          # window half-width for non-ref scan
GAP = 10        # search indels within +/- this many bp of the locus


def softclip_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4) if a.cigartuples else 0


def scan(bam, name):
    nonref = {}          # pos1 -> {base: [bq, mq, end_dist, strand, nm]}
    indels = []          # (pos1, kind, seq, n_reads, mq_med)
    skipped_at_site = []
    nearend_alt = []
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                pass  # keep duplicates visible for window scan but tag them
            qpos = pr.query_position
            rev = bool(a.is_reverse)
            mq = int(a.mapping_quality)
            nm = None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                pass
            if qpos is not None and a.query_sequence is not None:
                b = a.query_sequence[qpos].upper()
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                qlen = a.query_length or len(a.query_sequence)
                ed = min(qpos, qlen - 1 - qpos)
                if p1 == POS1 and qpos is None:
                    pass
                if p1 != POS1 and b != "N":
                    # window non-ref tally relative to reference base at that column
                    if b not in "ACGT":
                        b = "N"
                    nonref.setdefault(p1, {}).setdefault(b, []).append(
                        (bq, mq, ed, "-" if rev else "+", nm))
                if p1 == POS1:
                    if qpos is None:
                        skipped_at_site.append(dict(read=a.query_name, pos=p1, rev=rev, mq=mq,
                                                    dup=bool(a.is_duplicate),
                                                    cigar=a.cigarstring,
                                                    clip=softclip_len(a)))
                    else:
                        b0 = a.query_sequence[qpos].upper()
                        bq0 = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                        if b0 == ALT:
                            ed0 = min(qpos, (a.query_length or len(a.query_sequence)) - 1 - qpos)
                            if ed0 <= 5:
                                nearend_alt.append(dict(name=a.query_name, strand="-" if rev else "+",
                                                        end_dist=ed0, bq=bq0, mq=mq,
                                                        ref_start=int(a.reference_start)))
            # indels within GAP bp of the locus
            if a.cigartuples and abs(a.reference_start + 1 - POS1) < 500:
                rpos = a.reference_start
                for op, ln in a.cigartuples:
                    if op in (1, 2) and POS1 - GAP <= rpos + 1 < POS1 + GAP + 2:
                        kind = "ins" if op == 1 else "del"
                        seq = a.query_sequence[pr.query_position:pr.query_position + ln] if op == 1 else ""
                        indels.append(dict(kind=kind, at=rpos + 1, len=ln, seq=seq,
                                           read=a.query_name, rev=rev, mq=mq))
                    if op in (2,):
                        rpos += ln
                    elif op == 0:
                        rpos += ln
                    # op 1,3,4 do not advance reference except op3 (skip)
                    elif op == 3:
                        rpos += ln
    rows = []
    for p1 in sorted(nonref):
        if POS1 - 2 <= p1 <= POS1 + 2 or len(nonref[p1]) >= 1:
            for b, lst in nonref[p1].items():
                mqs = sorted(x[1] for x in lst)
                rows.append(dict(pos=p1, base=b, n=len(lst), med_mq=mqs[len(mqs)//2],
                                 med_bq=sorted(x[0] for x in lst)[len(lst)//2],
                                 near_end=sum(1 for x in lst if x[2] <= 5),
                                 fwd=sum(1 for x in lst if x[3] == '+')))
    ins_n = {}
    del_n = {}
    for d in indels:
        k = (d["kind"], d["at"], d["len"], d["seq"])
        (ins_n if d["kind"] == "ins" else del_n)[k] = (ins_n if d["kind"] == "ins" else del_n).get(k, 0) + 1
    out = dict(sample=name, window_nonref=rows,
               indels_near=[dict(kind=k[0], at=k[1], len=k[2], seq=k[3], n=v) for k, v in
                            sorted(list(ins_n.items()) + list(del_n.items()))],
               skipped_at_site=skipped_at_site, near_end_alt_reads=nearend_alt)
    return out


t = bam_access.open_tumor(); n = bam_access.open_normal()
report = dict(tumor=scan(t, "tumor"), normal=scan(n, "normal"))
t.close(); n.close()
outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "context_probe.json")
with open(outp, "w") as fh:
    json.dump(report, fh, indent=2)
for s in ("tumor", "normal"):
    r = report[s]
    print(f"== {s} window non-ref counts (pos,base,n,medMQ,medBQ,nearEnd,fwd):")
    for row in r["window_nonref"]:
        print("  ", row)
    print(f"   indels within +-{GAP}bp:", r["indels_near"] or "none")
    print(f"   reads skipping/deleted AT site:", r["skipped_at_site"] or "none")
    print(f"   near-end(<=5bp) ALT reads detail:")
    for x in r["near_end_alt_reads"]:
        print("  ", x)
print("saved", outp)