#!/usr/bin/env python
"""Custom read-level views for VAR0009 chr9:104169108 C>T (my copy; not the shared script).

Adds: (1) NM distribution of REF reads as a misalignment baseline; (2) full per-read
records for ALL reads (start/end, mate, cigar, per-base identity around the site) for
the 3 alt reads; (3) neighbor-mismatch context -> do alt reads carry extra mismatches
elsewhere in their aligned span; (4) fragment-level: template coords, whether the 3
'alt' reads could come from the same molecule cluster.
"""
import os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 104169108, "C", "T"
POS0 = POS1 - 1


def cigar_mismatches(aln, bam_ref):
    """Aligned positions (0-based) where the read base differs from the reference."""
    diffs = []
    refspan = aln.get_reference_positions(full_length=False)
    seq = aln.query_sequence
    if refspan is None or seq is None:
        return diffs
    for p, (rp, q) in zip(refspan, enumerate(range(len(refspan)))):
        pass  # placeholder, replaced below
    # simpler: walk pairs
    for rp, qi in zip(refspan, aln.get_aligned_pairs(matches_only=True)):
        qi = qi[1]
        if rp is None or qi is None:
            continue
        try:
            rb = bam_ref[aln.reference_name][rp].upper()
        except Exception:
            continue
        if seq[qi].upper() != rb:
            diffs.append((rp, seq[qi].upper(), rb))
    return diffs


def report(tag, bam):
    print(f"===== {tag} =====")
    ref_fa = bam.get_reference_sequence if False else None
    col = None
    read_recs = []
    for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        if c.reference_pos != POS0:
            continue
        for pr in list(c.pileups):
            aln = pr.alignment
            qp = pr.query_position
            rec = dict(
                base=aln.query_sequence[qp].upper() if qp is not None and aln.query_sequence else None,
                bq=int(aln.query_qualities[qp]) if qp is not None and aln.query_qualities else None,
                mapq=int(aln.mapping_quality),
                strand="-" if aln.is_reverse else "+",
                start=int(aln.reference_start),
                end=int(aln.reference_end),
                nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                md=aln.get_tag("MD") if aln.has_tag("MD") else None,
                alen=int(aln.reference_end) - int(aln.reference_start),
                name=aln.query_name,
                cigar=aln.cigarstring,
                mate_start=aln.next_reference_start if aln.next_reference_start >= 0 else None,
                qp=qp,
                qlen=aln.query_length,
                dup=aln.is_duplicate,
            )
            read_recs.append(rec)

    nms_ref = [r["nm"] for r in read_recs if r["base"] == REF and r["nm"] is not None]
    nms_all = [r["nm"] for r in read_recs if r["nm"] is not None]
    print(f"depth(primary col)={len(read_recs)}")
    print(f"NM(ref reads): n={len(nms_ref)} mean={st.mean(nms_ref):.2f} med={st.median(nms_ref)} max={max(nms_ref)}")
    hist = {}
    for v in nms_ref:
        hist[v] = hist.get(v, 0) + 1
    print(f"NM hist(ref)={dict(sorted(hist.items()))}")

    # MD-tag mismatch positions for the alt reads: where do their other mismatches sit?
    altrecs = [r for r in read_recs if r["base"] == ALT]
    for r in altrecs:
        md = r["md"] or ""
        # count single-base substitutions in MD (letters), deletions (^...) ignored
        import re
        subs = re.findall(r"[ACGTNacgtn]", md)
        m = re.match(r"^(\d+)", md)
        pos_first_mis = None
        # parse MD: track cumulative ref offset, find mismatches with their offsets
        off = 0
        mism = []
        for tok in re.finditer(r"(\d+)|([ACGTNacgtn])|\^([A-Za-z]+)", md):
            if tok.group(1):
                off += int(tok.group(1))
            elif tok.group(2):
                mism.append((off, tok.group(2)))  # off in align-span coords (0-based)
                off += 1
            elif tok.group(3):
                pass
        # convert align-span offsets -> ref coords: need indel correction; approximate:
        # report offsets + relative position in read (qp / qlen)
        rel = [round(o / r["alen"], 3) for o, _ in mism]
        print(f"ALT read {r['name']}: base={r['base']} bq={r['bq']} mapq={r['mapq']} strand={r['strand']} "
              f"span={r['start']}-{r['end']} len={r['alen']} qp={r['qp']}/{r['qlen']} rel={round(r['qp']/r['qlen'],3)} "
              f"NM={r['nm']} nMDsubs={len(subs)} subs_at_rel_readfrac={sorted(rel)} mate_start={r['mate_start']}")
        print(f"   MD={md}")
        print(f"   cigar={r['cigar']}")

    # fragment-level for alt reads: how do the 3 starts relate?
    print("alt read spans:", [(r["name"], r["start"], r["end"], r["strand"], r["mate_start"]) for r in altrecs])

    # ref reads that also start in the 104169070-104169090 cluster: are those positions generally odd?
    cluster = [r for r in read_recs if r["start"] is not None
               and 104169075 <= r["start"] <= 104169090 and r["base"] == REF]
    print(f"ref reads starting 104169075-90: n={len(cluster)} "
          f"NM med={st.median([r['nm'] for r in cluster if r['nm'] is not None]) if cluster else None}")


report("TUMOR", bam_access.open_tumor())
report("NORMAL", bam_access.open_normal())