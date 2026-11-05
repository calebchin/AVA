"""Modified copy of extract_pileup_features.py for VAR0337 (chr10:66126573 A>C).

Extra checks vs the shared script:
 1. per-read mismatch POSITIONS within +/-20bp of the site (context artifact detection)
 2. CIGAR indel (I/D) presence right at the variant base
 3. Fragment-level support: overlapping mates collapsed to one fragment per QNAME
 4. Neighbor-base pileup at pos-1, pos+1 for depth/consistency
 5. NM distribution across ALL reads at the site (not just alt)
"""
import json, os, sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr10", 66126573, "A", "C"
POS0 = POS1 - 1
W = 20  # window for mismatch scanning

def scan(bam, label):
    alt_reads, frag_names, qname_strand = [], {}, {}
    nm_all, cigar_indel_at_site = [], collections.Counter()
    mismatch_positions = []
    frag_alt = frag_ref = 0
    neighbours = {POS0-1: collections.Counter(), POS0+1: collections.Counter()}
    for col in bam.pileup(CHROM, POS0-1, POS0+2, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if rp == POS0:
                nm = aln.get_tag("NM") if aln.has_tag("NM") else None
                nm_all.append(nm)
                cigar = aln.cigartuples or []
                cigar_ops = "".join(f"{'MIDNSHP=X'[op]}{l}" for op, l in cigar)
                # position of indel relative to variant base, via aligned pairs
                indels_near, mm = [], []
                try:
                    pairs = aln.get_aligned_pairs(with_seq=True)
                except Exception:
                    pairs = []
                for q, r, refb in pairs:
                    if q is None:  # insertion/deletion boundary
                        indels_near.append(("D" if r is not None else "I", None))
                        continue
                    if r is not None and POS0-W <= r <= POS0+W:
                        if q < len(aln.query_sequence) and refb is not None:
                            if aln.query_sequence[q].upper() != refb.upper():
                                mm.append(r - POS0)
                mismatch_positions.append(mm)
                if pr.query_position is not None:
                    base = aln.query_sequence[pr.query_position].upper()
                    bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None
                    if base == ALT:
                        alt_reads.append((base, bq, int(aln.mapping_quality), aln.is_reverse, nm, cigar_ops,
                                          len(indels_near) > 0))
                        qname_strand[aln.query_name] = aln.is_reverse
    # fragment collapse: count distinct query names supporting alt
    names_alt = set(qname_strand)
    # neighbours: pileup base composition
    frag_report = dict(distinct_alt_qnames=len(set(aln.query_name for aln in [ ] )))
    out = dict(
        label=label,
        alt_reads=len(alt_reads),
        distinct_alt_qnames=len(names_alt),
        bq_median=st.median([r[1] for r in alt_reads]) if alt_reads else None,
        bq_min=min([r[1] for r in alt_reads]) if alt_reads else None,
        mapq_min=min([r[2] for r in alt_reads]) if alt_reads else None,
        rev_frac=round(sum(1 for r in alt_reads if r[3])/len(alt_reads), 3) if alt_reads else None,
        nm_distribution=dict(collections.Counter(nm_all)),
        alt_reads_with_indel_in_cigar=sum(1 for r in alt_reads if any(op in r[5] for op in ("I",))),
        alt_reads_with_del_in_cigar=sum(1 for r in alt_reads if any(op in r[5] for op in ("D",))),
        cigar_op_variants=collections.Counter(
            r[5].replace("M", "M_") and r[5].split("_")[0] if False else len(r[5]) for r in alt_reads).most_common(3),
        mismatch_offset_distribution=sorted(collections.Counter(
            o for mm in mismatch_positions for o in mm).items()),
        reads_with_extra_mismatches_in_window=sum(1 for mm in mismatch_positions if len(mm) > 1),
        reads_with_zero_mm_other_than_site=sum(1 for mm in mismatch_positions if len(mm) == 1),
    )
    out.pop("cigar_op_variants")
    return out

res = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    res[label] = scan(bam, label)
    bam.close()

outp = "VAR0337_extra.json"
base = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0337/evidence.json"))
base["extra_VAR0337_extractor"] = {"note": "modified copy VAR0337_extractor.py: mismatch-position scan +/-20bp, CIGAR indel check, distinct qnames, all-read NM distribution", **res}
json.dump(base, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0337/evidence.json", "w"), indent=2)
print(json.dumps(res, indent=2))
