import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr17", 52606256, "G", "A"  # 1-based
POS0 = POS - 1

def read_window_basics(aln, span=150):
    """Collect per-read info: mismatches vs ref around locus, base at locus, start/end."""
    base_at = None
    mismatches = []  # (pos0, read_base, ref_base)
    for pileupcolumn in aln.pileup(CHROM, POS0 - span, POS0 + span, stepper="all",
                                   fasta=None, truncate=False):
        pass  # not used; we do it via fetch for per-read
    return None

def main():
    results = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        aln = opener()
        reads = []
        for r in aln.fetch(CHROM, POS0 - 1, POS0):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                reads.append({"name": "filtered", "qname": r.query_name})
                continue
            # aligned pairs
            try:
                pairs = r.get_aligned_pairs(matches_only=False, with_seq=True)
            except Exception:
                pairs = []
            base = None
            mm = []
            qpos_at_locus = None
            for p in pairs:
                if p[0] is None or p[1] is None:
                    continue
                if p[1] == POS0:
                    qpos_at_locus = p[0]
                    try:
                        base = r.query_sequence[p[0]]
                    except Exception:
                        base = "?"
                    if r.query_qualities is not None:
                        bq_loc = r.query_qualities[p[0]]
                    else:
                        bq_loc = None
                elif p[2] is not None:
                    # check mismatch (uppercase = ref match in pysam with_seq semantics:
                    # uppercase means reference base; compare read base)
                    try:
                        rb = r.query_sequence[p[0]].upper()
                    except Exception:
                        continue
                    refb = p[2].upper()
                    if p[1] in (POS0,):
                        continue
                    if rb != refb and rb in "ACGTN" and refb in "ACGTN":
                        mm.append((p[1] + 1, rb, refb))
            reads.append({
                "qname": r.query_name,
                "flag": r.flag,
                "start": r.reference_start + 1,
                "mapq": r.mapping_quality,
                "strand": "-" if r.is_reverse else "+",
                "cigar_len": r.infer_read_length(),
                "base": base,
                "bq": r.query_qualities[qpos_at_locus] if qpos_at_locus is not None else None,
                "qpos": qpos_at_locus,
                "read_len": r.query_length,
                "nm_extra_mismatches": [(pp, rb, fb) for (pp, rb, fb) in mm if pp != POS],
                "nm_total_mismatches": mm,
            })
        results[name] = reads
        print(f"=========== {name}: {len(reads)} primary reads at/covering locus ===========")
        for rd in reads:
            if rd.get("base") == ALT:
                print("ALT READ:", rd)
            elif rd.get("base") is not None:
                pass
        # mismatch-sharing check among alt reads
        altreads = [rd for rd in reads if rd.get("base") == ALT]
        other_mm = {}
        for rd in altreads:
            for (pp, rb, fb) in rd["nm_extra_mismatches"]:
                key = (pp, fb + ">" + rb)
                other_mm.setdefault(key, []).append(rd["qname"])
        print(f"{name}: extra-mismatch positions shared among alt reads:")
        for k, v in sorted(other_mm.items()):
            print("  ", k, "n_alt_reads_with_it =", len(set(v)))
        # also ref-read mismatches at those same positions for comparison
        refreads = [rd for rd in reads if rd.get("base") not in (None, ALT)]
        for k in sorted(other_mm):
            shared = 0
            for rd in refreads:
                if any((pp == k[0]) for (pp, rb, fb) in rd["nm_extra_mismatches"]):
                    shared += 1
            print(f"   {k}: also in {shared}/{len(refreads)} ref reads")
        # window: alt counts at pos and other alt alleles within +/-3 bp in this sample
        for off in range(-3, 4):
            pp = POS0 + off
            cnt = {"A": 0, "C": 0, "G": 0, "T": 0, "other": 0}
            depth = 0
            fr = {"+": 0, "-": 0}
            for r in aln.fetch(CHROM, pp, pp + 1):
                if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                    continue
                pairs = r.get_aligned_pairs(matches_only=True, with_seq=False)
                b = None
                for qp, rp in pairs:
                    if rp == pp:
                        b = r.query_sequence[qp].upper()
                        fr["+" if not r.is_reverse else "-"] += 1
                if b is not None:
                    depth += 1
                    cnt[b if b in cnt else "other"] += 1
            if any(cnt[b] > 0 for b in ("A", "C", "G", "T")) and (off != 0 or True):
                print(f"  {name} pos {CHROM}:{pp+1} depth={depth} {cnt} strand={fr}")
        aln.close()

main()