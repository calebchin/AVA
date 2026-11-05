"""VAR0012 supplementary read-level views (private copy; extends extractor output).

Views added (tumor + normal):
  1. per-ref-position mismatch audit in a +/-12bp window: consensus derived from local
     read majority (no external fasta); lists every alt read's mismatches (is NM=1 the
     variant base only?) and any ref reads carrying nearby mismatches.
  2. mate support for alt reads (does the mate molecule also carry the alt allele ->
     fragment double-count check), and reference start / mate start positions.
  3. alt read placement and base quality re-verified per read.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM = "chr4"
POS = 8147215              # 1-based
POS0 = POS - 1
REF, ALT = "A", "C"
WIN = 12

report = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    col_rows = None
    for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos == POS0:
            # materialize now: PileupColumn is invalidated once the iterator advances
            col_rows = list(c.pileups)
            break
    prim = []
    for pr in col_rows:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        base = aln.query_sequence[qpos].upper()
        prim.append((aln, qpos, base))

    # consensus per position in window from read majority (variant site included for display)
    pos_calls = collections.defaultdict(collections.Counter)
    per_pos_readbase = {}  # rp -> {(qname,is_read1): base}
    for cp in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = cp.reference_pos
        if not (POS0 - WIN <= rp <= POS0 + WIN):
            continue
        base_by_read = {}
        for prb in cp.pileups:
            alnb = prb.alignment
            if alnb.is_duplicate or alnb.is_secondary or alnb.is_supplementary or alnb.is_qcfail:
                continue
            if prb.query_position is None or alnb.query_sequence is None:
                continue
            b = alnb.query_sequence[prb.query_position].upper()
            base_by_read[(alnb.query_name, int(alnb.is_read1))] = b
            pos_calls[rp][b] += 1
        per_pos_readbase[rp] = base_by_read

    consensus = {}
    for rp, cnt in pos_calls.items():
        consensus[rp] = cnt.most_common(1)[0][0]

    ref_reads, alt_reads, other = [], [], []
    for aln, qp, base in prim:
        if base == REF:
            ref_reads.append((aln, qp))
        elif base == ALT:
            alt_reads.append((aln, qp))
        else:
            other.append((aln, base))

    def mismatches(aln):
        mm = []
        key = (aln.query_name, int(aln.is_read1))
        for rp in range(POS0 - WIN, POS0 + WIN + 1):
            if rp == POS0 or rp not in per_pos_readbase:
                continue
            b = per_pos_readbase[rp].get(key)
            if b is None:
                continue
            if sum(pos_calls[rp].values()) >= 15 and b != consensus[rp]:
                mm.append(rp - POS0)
        return mm

    # mate map: same query name, opposite read number, carries ALT
    alt_qnames_read1 = collections.defaultdict(set)
    for aln, _ in alt_reads:
        alt_qnames_read1[aln.query_name].add(int(aln.is_read1))

    out = {
        "n_primary": len(prim),
        "n_ref": len(ref_reads),
        "n_alt": len(alt_reads),
        "n_other": len(other),
        "other_bases": [b for _, b in other],
        "alt_reads": [],
        "window_consensus": {rp - POS0: consensus[rp] for rp in sorted(consensus)},
        "ref_reads_with_window_mismatches": [],
    }
    # how many ref reads carry a mismatch to consensus somewhere in the window (excluding site)
    for aln, qp in ref_reads:
        mm = mismatches(aln)
        if mm:
            out["ref_reads_with_window_mismatches"].append(
                {"qname": aln.query_name, "rev": aln.is_reverse, "mismatch_offsets": mm})
    for aln, qp in alt_reads:
        qlen = len(aln.query_sequence)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        out["alt_reads"].append({
            "qname": aln.query_name,
            "rev": bool(aln.is_reverse),
            "mq": int(aln.mapping_quality),
            "bq_at_alt": int(aln.query_qualities[qp]),
            "qpos": qp,
            "dist_from_end": min(qp, qlen - 1 - qp),
            "read_len": qlen,
            "nm": nm,
            "window_mismatch_offsets": mismatches(aln),
            "ref_start": int(aln.reference_start),
            "mate_start": int(aln.next_reference_start),
            "mate_carrying_alt": (aln.query_name in alt_qnames_read1 and
                                  aln.is_read1 not in alt_qnames_read1[aln.query_name] if False else
                                  sum(1 for a2, _ in alt_reads if a2.query_name == aln.query_name) > 1),
        })
    report[name] = out
    bam.close()

report["_notes"] = [
    "window_consensus offsets relative to variant site (0 = variant position, shows A ref majority there)",
    "window_mismatch_offsets exclude the variant site itself; NM=1 on every alt read should equal exactly the variant site",
]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0012/supplementary_features.json", "w") as f:
    json.dump(report, f, indent=2)
print(json.dumps(report, indent=2))