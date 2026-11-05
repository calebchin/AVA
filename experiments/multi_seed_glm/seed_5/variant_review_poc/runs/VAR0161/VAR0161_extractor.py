#!/usr/bin/env python
"""VAR0161 extended read-level inspection (copy of shared extractor, modified).

Changes vs the shared script:
  * parse MD tags to list every mismatch position in each read covering the locus
    (to see whether alt reads have clustered mismatches -> misalignment signature)
  * dump per-read sequence/quality context around the locus for alt + all reads
  * scan a +/-40bp window in tumor AND normal for non-ref bases at each position
    (neighbor-mismatch / local-misalignment context)
  * report mate-pair info (mate start/strand) for the alt reads
Reads only the two alignment files via bam_access. No labels, no verdicts.
"""
import json, sys, os, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr13", 67605863, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0161/VAR0161_extra.json"


def parse_md(md):
    """Return list of (ref_offset_from_md_start, mismatch_base) implied by an MD tag,
    where ref_offset is counted from the read's reference_start."""
    out = []
    i = 0  # ref offset from start of the MD string (i.e., from ref block start)
    num = ""
    for ch in md:
        if ch.isdigit():
            num += ch
        else:
            if num:
                i += int(num)
                num = ""
            if ch == "^":
                # deletion: consume letters, not counted as mismatches here
                continue
            if ch.isalpha():
                out.append((i, ch))
                i += 1
    if num:
        i += int(num)
    return out  # offsets relative to region start used when building MD


def describe_alignments(tag):
    bam = bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal()
    # 1) reads covering the locus
    reads_here = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        pairs = aln.get_aligned_pairs()
        qpos = None
        for qp, rp in pairs:
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        base = aln.query_sequence[qpos].upper() if aln.query_sequence else None
        bq = int(aln.query_qualities[qpos]) if (aln.query_qualities and qpos is not None) else None
        nm = None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            pass
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mismatch_qs = []
        if md and aln.query_sequence:
            # offsets in MD are relative to the reference consumed from the first
            # aligned base; get_aligned_pairs gives us mapping q->r so derive
            # mismatch query positions directly from pairs instead:
            pass
        # mismatch query offsets from MD: md positions are relative to ref block
        mm_ref = []
        if md:
            # MD is relative to the reference start of THIS alignment block
            mm_ref = [(POS0_OFFSET_BASE + off, ch) for off, ch in parse_md(md)] if False else None
        mismatch_query = []
        if md and aln.query_sequence is not None:
            # map MD ref offsets -> query offsets using aligned pairs (excl. ins)
            ref2q = {}
            for qp, rp in pairs:
                if rp is not None and qp is not None:
                    ref2q[rp] = qp
            blk_start = next(rp for qp, rp in pairs if rp is not None)
            for off, ch in parse_md(md):
                rp = blk_start + off
                qp = ref2q.get(rp)
                mismatch_query.append((rp, ch, aln.query_sequence[qp].upper() if qp is not None else None))
        reads_here.append(dict(
            name=aln.query_name, start=int(aln.reference_start), end=int(aln.reference_end),
            strand=("-" if aln.is_reverse else "+"), mapq=int(aln.mapping_quality),
            base=base, bq=bq, nm=nm, md=md,
            read_len=aln.query_length,
            softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
            near_end_dist=min(qpos, aln.query_length - 1 - qpos),
            mismatch_query=[(rp - POS0, ch, qb) for rp, ch, qb in mismatch_query],
            mate_pos=None if aln.mate_is_unmapped else int(aln.next_reference_start),
            mate_rev=None if aln.mate_is_unmapped else bool(aln.mate_is_reverse),
            prox=False,
        ))
    for r in reads_here:
        r["prox"] = any(abs(m[0]) <= 10 for m in r["mismatch_query"])
    alts = [r for r in reads_here if r["base"] == ALT]
    # sequence context around locus for alt reads
    ctx = []
    for r in alts:
        pass
    # 2) window profile: non-ref bases per position, +/-40bp
    win = 40
    per_pos = {}
    for p in range(POS0 - win, POS0 + win + 1):
        counts = collections.Counter()
        for aln in bam.fetch(CHROM, p, p + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            for qp, rp in aln.get_aligned_pairs():
                if rp == p and qp is not None and aln.query_sequence:
                    b = aln.query_sequence[qp].upper()
                    bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                    counts[b] += 1
                    break
        per_pos[p + 1] = {b: c for b, c in counts.items() if c}
    bam.close()
    return dict(reads_at_locus=reads_here, alt_reads=alts, window=per_pos)


tumor = describe_alignments("tumor")
normal = describe_alignments("normal")

# context around locus for alt reads
tb = bam_access.open_tumor()
ctx_alt = []
for r in tumor["alt_reads"]:
    for aln in tb.fetch(CHROM, POS0 - 1, POS0):
        if aln.query_name != r["name"] and int(aln.reference_start) != r["start"]:
            continue
        if aln.is_secondary or aln.is_supplementary:
            continue
        if int(aln.reference_start) != r["start"]:
            continue
        qpos = None
        for qp, rp in aln.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        s = aln.query_sequence
        q = aln.query_qualities
        ctx_alt.append(dict(
            name=r["name"], strand=r["strand"],
            seq_ctx=s[max(0, qpos - 10):qpos + 11],
            arrow="^" * 1,
            qual_ctx=list(q[max(0, qpos - 10):qpos + 11]),
            full_seq_len=len(s),
        ))
tb.close()

extra = dict(tumor=tumor, normal=normal, alt_seq_context=ctx_alt)
with open(OUT, "w") as fh:
    json.dump(extra, fh, indent=2, default=str)

# console summary
for tag, s in (("TUMOR", tumor), ("NORMAL", normal)):
    print(f"== {tag}: {len(s['reads_at_locus'])} reads at locus")
    for r in s["reads_at_locus"]:
        print(f"  {r['name'][:25]} {r['strand']} start={r['start']} base={r['base']} bq={r['bq']} "
              f"mq={r['mapq']} nm={r['nm']} enddist={r['near_end_dist']} SC={r['softclip']} "
              f"mate@{r['mate_pos']}({'R' if r['mate_rev'] else 'F'}) mm近locus={r['prox']} "
              f"mm(refdelta,bases)={r['mismatch_query'][:12]}")
    # window non-ref positions
    nz = []
    for p in sorted(s["window"], key=int):
        d = s["window"][p]
        nonref = {b: c for b, c in d.items() if b not in ("A", "C", "G", "T") or (p == POS1 and b == REF)}
        # simpler: report any position with >1 distinct base
        if len(d) > 1 or (len(d) == 1 and list(d)[0] not in ("A", "C", "G", "T")):
            nz.append((p, d))
    print(f"  window sites with mixed bases: {nz[:25]}")
print("alt seq contexts:", json.dumps(ctx_alt, default=str)[:1500])
print("wrote", OUT)