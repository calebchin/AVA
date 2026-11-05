#!/usr/bin/env python
"""VAR0103 deep dive: per-read mismatch detail around chr4:66898924 G>A.
Uses bam_access (shared read-only helper) only; writes JSON into workdir."""
import sys, os, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 66898924, "G", "A"
POS0 = POS1 - 1
FLANK = 60  # span for local mismatch landscape


def mismatches(aln, pos0, span=FLANK):
    """List mismatches vs reference within [pos0-span, pos0+span] as dicts."""
    out = []
    if aln.query_sequence is None:
        return out
    for pr in aln.get_aligned_pairs(matches_only=True):
        rpos, qpos = pr
        if rpos is None or qpos is None:
            continue
        if not (pos0 - span <= rpos <= pos0 + span):
            continue
        rbam = aln.get_forward_sequence()  # already ref-oriented if not reverse? careful
        # query_sequence is as stored (reverse-complemented into ref orientation by pysam? No:
        # pysam query_sequence is in original read orientation for BAM (already ref-oriented only if not reverse).
        # Safer: use read char and compare knowing is_reverse handled by BAM storing seq in ref orientation? BAM SEQ is stored reverse-complemented for reverse strands, so pysam query_sequence is in REFERENCE orientation coordinates... actually pysam query_sequence returns whatever is in SEQ tag, which for reverse-strand alignments is the reverse complement (i.e., ref orientation). get_forward_sequence returns the original read (sequencer) orientation.
        # Here compare to reference base is only valid if we fetch ref; we get ref base from the read itself: the consensus is dominated; use a simpler approach: report the read base plus context, and mismatches vs 40+ base consensus of pileup.
        out.append((rpos, qpos))
    return out


def analyze(bam, tag, out):
    reads = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + 1 + FLANK, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        for pr in col.pileups:
            reads.append(pr)
        break  # just need the first (target) column handled separately below

    # --- collect reads covering the target column
    target = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        target = list(col.pileups)

    # --- consensus reference base at each nearby position from pileup majority
    positions = {}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + 1 + FLANK, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
        if counts:
            positions[col.reference_pos] = max(counts, key=counts.get)

    # --- nm baseline for ref reads and detail for alt + all-A-cloud reads
    ref_nm, alt_detail = [], []
    other_a_cloud = []
    for pr in target:
        aln = pr.alignment
        q = pr.query_position
        if q is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[q].upper()
        bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        entry = dict(name=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                     rev=bool(aln.is_reverse), nm=nm, r1=bool(aln.is_read1),
                     start=int(aln.reference_start), start2=int(aln.next_reference_start or -1),
                     tlen=int(aln.template_length or 0), tlen_abs=abs(int(aln.template_length or 0)),
                     proper=bool(aln.is_proper_pair), dup=bool(aln.is_duplicate),
                     supp=bool(aln.is_supplementary), sec=bool(aln.is_secondary))
        if base == ALT:
            # full mismatch profile of this read within the flank
            mm = []
            for (rpos, qpos) in mismatches(aln, POS0):
                rb = positions.get(rpos)
                qb = aln.query_sequence[qpos].upper()
                mmq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                if rb is None or qb != rb:
                    mm.append(dict(pos=rpos - POS0, ref=rb, read_base=qb, bq=mmq))
            entry["mismatches"] = mm
            qlen = aln.query_length or len(aln.query_sequence)
            entry["qpos_frac"] = round(q / max(qlen - 1, 1), 3)
            # is mate also covering?
            entry["mate_bases"] = []
            alt_detail.append(entry)
        elif base == REF:
            if nm is not None:
                ref_nm.append(nm)

    # --- local 'A'-error cloud: at every nearby ref-non-A position, count A reads (tumor)
    cloud = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + 1 + FLANK, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        rpos = col.reference_pos
        if rpos == POS0 or positions.get(rpos) in (None, "A"):
            continue
        a_cnt = tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or q is None:
                continue
            tot += 1
            if aln.query_sequence[q].upper() == "A":
                a_cnt += 1
        if a_cnt:
            cloud.append(dict(offset=rpos - POS0, ref=positions.get(rpos), a=a_cnt, total=tot))

    # mate coverage of alt reads: pull mate alignment if it spans POS0
    for e in alt_detail:
        mate_info = None
        try:
            for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                pass
        except Exception:
            pass
        # simple fetch-based mate lookup
        try:
            m = None
            for aln in bam.fetch(CHROM, POS0, POS0 + 1):
                if aln.query_name == e["name"] and (
                        aln.is_read1 != e["r1"] or aln.reference_start != e["start"]):
                    q = None
                    if aln.query_sequence is not None:
                        # find query pos aligned to POS0
                        for (rpos, qpos) in aln.get_aligned_pairs(matches_only=True):
                            if rpos == POS0:
                                q = qpos
                                break
                    if q is not None:
                        mate_info = dict(base=aln.query_sequence[q].upper(),
                                         bq=int(aln.query_qualities[q]) if aln.query_qualities else None,
                                         start=int(aln.reference_start), r1=bool(aln.is_read1))
                    else:
                        mate_info = dict(base=None, note="mate does not span locus",
                                         start=int(aln.reference_start))
                    break
        except Exception as ex:
            mate_info = dict(error=str(ex))
        e["mate"] = mate_info

    out[tag] = dict(alt_detail=alt_detail,
                    ref_nm=dict(n=len(ref_nm), median=(st.median(ref_nm) if ref_nm else None),
                                mean=(round(st.mean(ref_nm), 2) if ref_nm else None),
                                max=(max(ref_nm) if ref_nm else None),
                                frac_nm_eq_1=(round(sum(1 for v in ref_nm if v == 1) / len(ref_nm), 2) if ref_nm else None)),
                    alt_a_cloud_elsewhere=cloud)


out = {}
analyze(bam_access.open_tumor(), "tumor", out)
out["tumor_handle"].close() if False else None
analyze(bam_access.open_normal(), "normal", out)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "deepdive_result.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))