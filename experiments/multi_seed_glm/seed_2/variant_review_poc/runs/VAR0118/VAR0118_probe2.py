"""Targeted diagnostic around VAR0118: co-mismatch at offset -7, fragment geometry."""
import sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 77064413 - 1
MINUS7 = POS0 - 7   # 77064405
bt = bam_access.open_tumor()

# 1) base counts and MD ref base at offset -7, from reads carrying ALT vs REF at center
rows = []
for col in bt.pileup("chr7", MINUS7, MINUS7 + 1, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        qp = pr.query_position
        base = aln.query_sequence[qp].upper() if qp is not None else "DEL"
        bq = int(aln.query_qualities[qp]) if (qp is not None and aln.query_qualities is not None) else None
        # ref base at this position per MD: parse MD over aligned pairs
        refb_md = "N/A"
        if md is not None:
            import re
            i = 0
            for m in re.finditer(r"(\d+)|([ACGTN]|\^[A-Z]+)", md):
                if m.group(1):
                    i += int(m.group(1))
                else:
                    tok = m.group(2)
                    if tok.startswith("^"):
                        i += len(tok) - 1
                    else:
                        if aln.reference_start + i == MINUS7:
                            refb_md = tok
                        i += 1
        rows.append((md is not None, base))
        rec = dict(base_at_minus7=base, bq=bq, rev=aln.is_reverse, md_ref=refb_md)
        rows.append(rec)
# Now classify by what the read shows AT THE CENTER -- need second pass with both columns
c_at_m7 = collections.Counter()
alt_reads_m7 = []
for col in bt.pileup("chr7", POS0, POS0 + 1, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        ci = pr.query_position
        if ci is None:
            continue
        center = aln.query_sequence[ci].upper()
        # position of MINUS7 in this read
        r2q = {r: q for q, r in aln.get_aligned_pairs(matches_only=True)}
        q7 = r2q.get(MINUS7)
        b7 = aln.query_sequence[q7].upper() if q7 is not None else "(indel/out)"
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        import re
        md_ref_m7 = "N/A"
        if md is not None:
            i = 0
            for m in re.finditer(r"(\d+)|([ACGTN])", md):
                if m.group(1):
                    i += int(m.group(1))
                else:
                    if aln.reference_start + i == MINUS7:
                        md_ref_m7 = m.group(2)
                    i += 1
        bq7 = int(aln.query_qualities[q7]) if (q7 is not None and aln.query_qualities is not None) else None
        key = (center, b7)
        c_at_m7[key] += 1
        if center == "A":
            alt_reads_m7.append(dict(m7=b7, md_ref=md_ref_m7, bq7=bq7, rev=aln.is_reverse,
                                     tlen=aln.template_length, start=aln.reference_start,
                                     cigar=aln.cigarstring, md_head=md[:60] if md else None,
                                     readlen=aln.query_length))
        elif center == "G" and (md is None or md_ref_m7 in ("C", "T", "A", "G")):
            pass
print("center-base x minus7-base counts (tumor, primary):", dict(c_at_m7))
print("alt reads at center, their minus7 state:")
for e in alt_reads_m7:
    print("  ", e)
# ref reads that show C at minus7
c7_ref_reads = 0
print("ref(G)-at-center reads showing C at minus7 with their MD ref base:")
n_shown = 0
for col in bt.pileup("chr7", POS0, POS0 + 1, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        ci = pr.query_position
        if ci is None:
            continue
        center = aln.query_sequence[ci].upper()
        if center != "G":
            continue
        r2q = {r: q for q, r in aln.get_aligned_pairs(matches_only=True)}
        q7 = r2q.get(MINUS7)
        if q7 is None:
            continue
        b7 = aln.query_sequence[q7].upper()
        if b7 != "C":
            continue
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        md_ref_m7 = "N/A"
        if md is not None:
            import re
            i = 0
            for m in re.finditer(r"(\d+)|([ACGTN])", md):
                if m.group(1):
                    i += int(m.group(1))
                else:
                    if aln.reference_start + i == MINUS7:
                        md_ref_m7 = m.group(2)
                    i += 1
        c7_ref_reads += 1
        if n_shown < 12:
            n_shown += 1
            print(f"   rev={aln.is_reverse} bq7={int(aln.query_qualities[q7])} md_ref_m7={md_ref_m7} mapq={aln.mapping_quality} tlen={aln.template_length} start={aln.reference_start} md_head={(md or '')[:40]}")
print("total ref-center reads with C at minus7:", c7_ref_reads)
bt.close()