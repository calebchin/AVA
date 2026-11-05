"""Custom deeper inspection for VAR0036 chr3:67167174 C>A.
Changes vs shared extractor: per-read IDs/flags/mate overlap, NM context across all
reads, local mismatch context in alt reads, read1/read2 and duplicate-name checks,
window pileup of nearby mismatches."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr3", 67167174, "C", "A"
POS0 = POS1 - 1
FLANK = 15  # window of interest around the site

def load(bam):
    reads_out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            d = dict(
                name=aln.query_name,
                base=None, bq=None, qpos=qpos,
                rev=aln.is_reverse, mapq=aln.mapping_quality,
                start=int(aln.reference_start), end=int(aln.reference_end or -1),
                cigar=aln.cigarstring,
                r1=aln.is_read1, r2=aln.is_read2,
                dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                mate_start=int(aln.next_reference_start),
                mate_rev=aln.mate_is_reverse,
                tlen=aln.template_length,
                qual=aln.query_qualities, seq=aln.query_sequence,
                nm=None,
            )
            try:
                d["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            if qpos is not None and aln.query_sequence is not None:
                d["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    d["bq"] = int(aln.query_qualities[qpos])
            reads_out.append(d)
    return reads_out

def nm_along_read(aln, pos0_target=POS0):
    """Return per-reference-position ref identity flag errors inside ref span."""
    pass

def describe(r):
    return (f"{r['name'][:14]}.. b={r['base']!s} bq={r['bq']} mq={r['mapq']} "
            f"{'rev' if r['rev'] else 'fwd'} {'R1' if r['r1'] else ''}{'R2' if r['r2'] else ''}"
            f"{' DUP' if r['dup'] else ''}{' SEC' if r['sec'] else ''}{' SUP' if r['supp'] else ''} "
            f"nm={r['nm']} start={r['start']} end={r['end']} cig={r['cigar']} mateS={r['mate_start']} tlen={r['tlen']}")

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    reads = load(bam)
    print(f"===== {label}: {len(reads)} reads at site =====")
    prim = [r for r in reads if r["base"] is not None]
    alt_r = [r for r in prim if r["base"] == ALT]
    ref_r = [r for r in prim if r["base"] == REF]
    nms_ref = [r["nm"] for r in ref_r if r["nm"] is not None]
    nms_alt = [r["nm"] for r in alt_r if r["nm"] is not None]
    print(f"ref n={len(ref_r)} NM dist: {sorted(nms_ref)}")
    print(f"alt n={len(alt_r)} NM dist: {sorted(nms_alt)}")
    names = {}
    for r in reads:
        names.setdefault(r["name"], []).append(r)
    dupnames = {k: v for k, v in names.items() if len(v) > 1}
    print(f"read names appearing >1x at site: {len(dupnames)}")
    for k, v in list(dupnames.items())[:6]:
        print("  ", k, [(x["base"], "DUP" if x["dup"] else "prim") for x in v])
    for r in alt_r:
        print("ALT:", describe(r))
        # mate check: fetch mate alignment
        try:
            aln_iter = []
            for a in bam.fetch(CHROM, r["start"], r["end"]):
                if a.query_name == r["name"] and a.is_supplementary == r["supp"] and a.is_secondary == r["sec"]:
                    pass
        except Exception as e:
            pass
    # pair overlap check: are two reads in the same fragment both covering the site?
    pair_names = set()
    for r in reads:
        pair_names.add(r["name"])
    print(f"distinct read names at site = {len(pair_names)} (reads={len(reads)})")
    # context mismatches within alt reads: list mismatch positions vs ref across a window
    # derive reference window from consensus of all primary reads covering the window
    import collections
    refseq = ["N"] * (2 * FLANK + 1)
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        off = col.reference_pos - POS0 + FLANK
        if off < 0 or off > 2 * FLANK:
            continue
        counts = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None or a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            counts[a.query_sequence[pr.query_position].upper()] += 1
        if counts:
            refseq[off] = counts.most_common(1)[0][0]
    refseq = "".join(refseq)
    print(f"local ref window [{POS1-FLANK}..{POS1+FLANK}]: {refseq} (site bp index {FLANK} = {refseq[FLANK]})")
    for r in alt_r:
        i = prim.index(r)
        pass
    # rebuild alt reads with full alignment objects for mismatch scan
    alts_objs = []
    for a in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if a.reference_start <= POS0 < (a.reference_end or a.reference_start):
            try:
                qpos = a.get_reference_positions().index(POS0)
            except ValueError:
                continue
            if a.query_sequence[qpos].upper() == ALT:
                alts_objs.append(a)
    print(f"--- mismatch scan of {len(alts_objs)} alt reads over +/-{FLANK}bp window ---")
    for a in alts_objs:
        rp = a.get_reference_positions()
        mm = []
        for pi, qi in zip(rp, range(len(a.query_sequence))):
            if abs(pi - POS0) > FLANK:
                continue
            rb = refseq[FLANK + (pi - POS0)]
            qb = a.query_sequence[qi].upper()
            if rb != qb:
                mm.append(f"{POS1 + (pi - POS0)}{rb}>{qb}(q{int(a.query_qualities[qi])})")
        print(f"  {a.query_name[:16]} start={a.reference_start} NM={a.get_tag('NM') if a.has_tag('NM') else '?'} mismatches(near)={mm}")
    bam.close()