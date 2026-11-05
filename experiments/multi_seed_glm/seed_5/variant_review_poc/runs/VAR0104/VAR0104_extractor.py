import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from pysam import AlignmentFile
import bam_access

CHROM, POS, REF, ALT = "chr16", 24926611, "G", "C"
out = {"sample": {}, "context_window": {}}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    pileup = bam.pileup(CHROM, POS-1, POS, truncate=True, stepper="nofilter", max_depth=10000)
    alt_reads, ref_reads = [], []
    mismatch_pos_counter = {}
    for col in pileup:
        if col.reference_pos != POS-1: continue
        for r in col.pileups:
            aln = r.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            if r.is_refskip : continue
            b = r.alignment.query_sequence[r.query_position] if r.query_position is not None else None
            b = b.upper() if b else None
            rec = {"qname": aln.query_name, "base": b, "strand": "+" if not aln.is_reverse else "-",
                   "bq": aln.query_qualities[r.query_position] if r.query_position is not None else None,
                   "mapq": aln.mapping_quality, "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                   "ref_start": aln.reference_start+1, "read_len": aln.query_length,
                   "read_pos": r.query_position, "mate_start": None,
                   "mate_supports_alt": None}
            if aln.is_paired:
                try:
                    ms = aln.mate.is_unmapped
                except Exception:
                    ms = None
            # find other mismatches on this read vs ref within read
            mism = {}
            seq = aln.query_sequence
            quals = aln.query_qualities
            for p in aln.get_aligned_pairs():
                if p[0] is None or p[1] is None: continue
                rp = p[1]+1
                if abs(rp - POS) > 100: continue
                if rp != POS:
                    mism[p[1]+1] = seq[p[0]]
            if b == ALT: alt_reads.append(rec); alt_reads[-1]["other_mismatches"]=sorted(mism.items())
            else: ref_reads.append(rec)
    altN=len(alt_reads)
    mate_ok = 0; mate_checked = 0; mate_alt = 0
    # mate check: fetch mate region reads
    bam_m = opener()
    seen_readpair = {}
    for r in alt_reads:
        pass
    out["sample"][name] = {"depth": len(ref_reads)+altN, "ref": len(ref_reads), "alt": altN,
        "alt_reads": alt_reads}
    # count alt reads whose OTHER mismatches cluster
    from collections import Counter
    posc = Counter()
    for r in alt_reads:
        for p,b in r["other_mismatches"]:
            posc[p]+=1
    out["sample"][name]["alt_other_mismatch_positions"] = dict(posc)
    # also check ref-read mismatch burden baseline
    refpos = Counter()
    for r in ref_reads[:200]:
        for p,b in r.get("other_mismatches",[]):
            refpos[p]+=1
    out["sample"][name]["ref_read_mismatch_positions_top"] = dict(refpos.most_common(15))
    bam.close()

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0104/custom_context.json","w"), indent=1)
print("done")
