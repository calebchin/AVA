import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr9", 32260558
POS0 = POS1 - 1
REF, ALT = "A", "C"
FL = 60  # flank for context

def dump(tag, bam, win=40):
    print(f"===== {tag} =====")
    # per-position counts over window
    print("-- per-position non-ref counts (window +/- %d) --" % win)
    for col in bam.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos + 1
        if p < POS1 - win or p > POS1 + win:
            continue
        counts = {}
        indels = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
            for op, l in (aln.cigartuples or []):
                if op in (1, 2):
                    indels.append(op)
        s = ",".join(f"{k}:{v}" for k, v in sorted(counts.items()))
        print(f"pos {p}: {s} indels={len(indels)}")

    # read-level at the site
    print("-- reads at site --")
    alt_reads, ref_reads = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            entry = dict(base=base, qpos=qpos, qlen=aln.query_length, bq=bq,
                         mapq=aln.mapping_quality, rev=aln.is_reverse,
                         start=aln.reference_start + 1, end=aln.reference_end,
                         nm=nm, mate_start=(aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None),
                         cig=[tuple(c) for c in (aln.cigartuples or [])])
            if base == ALT:
                alt_reads.append((aln, entry))
            elif base == REF:
                ref_reads.append((aln, entry))

    nms_ref = [e["nm"] for _, e in ref_reads if e["nm"] is not None]
    nms_alt = [e["nm"] for _, e in alt_reads if e["nm"] is not None]
    print(f"ref NM median={sorted(nms_ref)[len(nms_ref)//2] if nms_ref else None} dist={nms_ref}")
    print(f"alt NM dist={nms_alt}")
    print(f"alt read qpos/qlen: {[(e['qpos'], e['qlen'], e['rev'], e['bq'], e['nm'], e['cig'], e['mate_start']) for _, e in alt_reads]}")
    # alt read sequences: context around observed base
    print("-- alt read local context (obs seq +/-12, observed base marked) --")
    seen = set()
    for aln, e in alt_reads:
        q = e["qpos"]
        lo, hi = max(0, q - 12), min(len(aln.query_sequence), q + 13)
        ctx = aln.query_sequence[lo:hi]
        mark = ("-" * (q - lo)) + "[" + aln.query_sequence[q] + "]"
        print(f"  start={e['start']} rev={e['rev']} {ctx} (alt at offset {q - lo} of {len(ctx)})")
        seen.add((e["start"], e["rev"]))
    # reference genome context from ref reads if sequence available in ref path
    # consensus of ref reads around the position (only where they align contiguously)
    print("-- ref-read consensus context --")
    import collections
    cons = collections.defaultdict(collections.Counter)
    for aln, e in ref_reads[:40]:
        if aln.query_sequence is None:
            continue
        # build ref-position -> base mapping
        rp = aln.reference_start
        idx = 0
        q2 = aln.query_sequence
        for op, l in (aln.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(l):
                    cons[rp + i][q2[idx + i].upper()] += 1
                rp += l; idx += l
            elif op == 1:
                idx += l
            elif op == 2 or op == 3:
                rp += l
            elif op == 4:
                idx += l
            else:
                break
    lo = POS0 - 12
    line = "".join(cons[p].most_common(1)[0][0] if cons[p] else "?" for p in range(lo, lo + 25))
    print(f"  window {lo+1}-{lo+25} (site = offset 12): {line}")

for name, opener in [("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)]:
    bam = opener()
    dump(name, bam)
    bam.close()
