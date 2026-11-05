"""Custom deeper read-level view for VAR0053 chr19:31034174 C>T.

Changes vs the shared extractor (this is my own copy, per task instructions):
  * sequence context +-15bp around the locus recovered from the reads themselves
  * per-read: full CIGAR-aware query offset of the variant base from BOTH ends,
    read length, whether first-in-pair, mate info (fragment identity),
    full mismatch positions (from NM-based per-base diff) and their BQs
  * BQ-at-variant-offset distribution across ALL reads (are low-BQ tails common?)
  * end-of-read BQ decay for ref vs alt reads
  * which exact end (left/right) the variant clusters against
  * look for other low-frequency mismatching bases at the same query offsets
  * normal sample alt read cross-comparison
"""
import sys, os, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr19", 31034174, "C", "T"
POS0 = POS - 1  # 0-based

def reads_at(bam):
    for r in bam.fetch(CHROM, POS0 - 200, POS0 + 200):
        yield r

def query_pos_of_ref_site(read, pos0, ref_pos_iter):
    """Return query index for reference position pos0 given aligned ref positions."""
    idx = ref_pos_iter.get(pos0)
    return idx

def analyze(sample_name, bam):
    out = {}
    ref_seq_ctx = collections.Counter()   # per-offset consensus
    ctx_cov = collections.Counter()
    alt_reads, ref_reads, other = [], [], []
    all_bq_at_site = []
    site_base_by_offset = collections.defaultdict(collections.Counter)  # query offset relative to read end -> base
    for r in reads_at(bam):
        if r.is_secondary or r.is_supplementary:
            continue
        if r.reference_end is None or r.reference_start is None:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # map ref -> query index
        refpos2q = {}
        qp = 0
        for op, l in r.cigartuples:
            if op == 4:
                qp += l
            elif op in (0, 7, 8):
                for k in range(l):
                    refpos2q[r.reference_start + k] = qp + k
                qp += l
            elif op == 1:
                qp += l
            elif op in (2, 3):
                pass
        qi = refpos2q.get(POS0)
        if qi is None:
            continue
        base = seq[qi] if qi < len(seq) else None
        bq = qual[qi] if qi < len(qual) else None
        rlen = r.infer_read_length() or len(seq)
        left_qdist = qi            # distance from query start
        right_qdist = len(seq) - 1 - qi
        strand = "-" if r.is_reverse else "+"
        # for reverse reads, query left corresponds to ref RIGHT end
        ref_end_left_dist = POS0 - r.reference_start
        ref_end_right_dist = r.reference_end - 1 - POS0
        rec = dict(
            qname=r.query_name, strand=strand, base=base, bq=bq,
            refstart=r.reference_start + 1, refend=r.reference_end,
            rlen=len(seq), left_qdist=left_qdist, right_qdist=right_qdist,
            left_qdist_cigar=left_qdist, is_read1=not r.is_read2, is_read2=r.is_read2,
            mate_start=(r.next_reference_start + 1) if r.next_reference_start > 0 else None,
            nm=r.get_tag("NM") if r.has_tag("NM") else None,
            left_refdist=ref_end_left_dist, right_refdist=ref_end_right_dist,
            cigar=r.cigarstring, mapq=r.mapping_quality,
            prop=r.is_proper_pair, dup=r.is_duplicate,
        )
        all_bq_at_site.append((base, bq, strand, rec))
        if base == ALT:
            alt_reads.append(rec)
        elif base == REF:
            ref_reads.append(rec)
        else:
            other.append(rec)
    out["n_alt"] = len(alt_reads); out["n_ref"] = len(ref_reads); out["n_other"] = len(other)

    # BQ of the site base, grouped by strand
    bq_by_strand = collections.defaultdict(list)
    for base, bq, strand, rec in all_bq_at_site:
        bq_by_strand[(strand,)].append((base, bq))
    out["site_bq_by_strand"] = {str(s[0]): {"n": len(v), "bqs": sorted(b for _, b in v),
                                    "alt_bqs": [b for x, b in v if x == ALT]}
                                for s, v in bq_by_strand.items()}

    # sequence context from reads that have full coverage (use high-BQ ref reads)
    ctx_by_off = collections.defaultdict(collections.Counter)
    for r in ref_reads + alt_reads + other:
        if r["bq"] is not None and r["bq"] < 30:
            pass  # still usable for context, we use ref reads with good BQ later
    # build consensus context from high-quality reads
    for r in reads_at(bam):
        if r.is_secondary or r.is_supplementary: continue
        if r.reference_end is None: continue
        if r.mapping_quality < 20: continue
        seq, qual = r.query_sequence, r.query_qualities
        refpos2q = {}
        qp = 0
        for op, l in r.cigartuples:
            if op == 4: qp += l
            elif op in (0, 7, 8):
                for k in range(l): refpos2q[r.reference_start + k] = qp + k
                qp += l
            elif op == 1: qp += l
        for off in range(-15, 16):
            rp = POS0 + off
            qi = refpos2q.get(rp)
            if qi is None or qi >= len(seq): continue
            ctx_by_off[off][seq[qi]] += 1
    consensus = {}
    for off, c in ctx_by_off.items():
        consensus[off + POS + 1] = c.most_common(1)[0][0]
    out["ref_context_plus15"] = "".join(consensus.get(p, "?") for p in range(POS - 15, POS + 16))
    out["variant_center_index"] = 15  # position of the site base within that string
    out["context_observations"] = {off: dict(ctx_by_off[off]) for off in sorted(ctx_by_off)}

    # alt read detail: query offsets from both ends
    out["alt_detail"] = alt_reads
    out["alt_left_qdist"] = [r["left_qdist"] for r in alt_reads]
    out["alt_right_qdist"] = [r["right_qdist"] for r in alt_reads]
    out["alt_first_in_pair"] = [None if r["is_read1"] is None else (1 if r["is_read1"] else 2) for r in alt_reads]
    out["alt_mate_starts"] = [r["mate_start"] for r in alt_reads]
    out["alt_refends"] = [(r["refstart"], r["refend"]) for r in alt_reads]
    out["alt_cigars"] = [r["cigar"] for r in alt_reads]

    # BQ-at-site split by strand and by which ref-read end is closer
    bq_fwd_ref = sorted(r["bq"] for r in ref_reads if r["strand"] == "+" and r["bq"] is not None)
    bq_rev_ref = sorted(r["bq"] for r in ref_reads if r["strand"] == "-" and r["bq"] is not None)
    out["ref_bq_fwd"] = {"n": len(bq_fwd_ref), "min": bq_fwd_ref[:3], "med": bq_fwd_ref[len(bq_fwd_ref)//2] if bq_fwd_ref else None}
    out["ref_bq_rev"] = {"n": len(bq_rev_ref), "min": bq_rev_ref[:3], "med": bq_rev_ref[len(bq_rev_ref)//2] if bq_rev_ref else None}

    # mismatch profile of alt reads: list all positions in their read window where base != consensus ref
    refseq = out["ref_context_plus15"]
    center = out["variant_center_index"]
    def consensus_base(p0):
        off = p0 - POS0
        c = ctx_by_off.get(off)
        return c.most_common(1)[0][0] if c else None
    alt_mm = []
    for r in alt_reads:
        # re-derive from record name: need actual pysam read; do in a second pass
        alt_mm.append({"qname": r["qname"]})
    out["alt_mm_pending_names"] = [r["qname"] for r in alt_reads]

    # mismatch stats across reads at site: count reads whose BQ at site < 20
    low_bq_site = [1 for base, bq, _, _ in all_bq_at_site if bq is not None and bq < 20]
    out["n_reads_bq_lt20_at_site"] = len(low_bq_site)
    out["n_reads_bq_lt15_at_site"] = sum(1 for base, bq, _, _ in all_bq_at_site if bq is not None and bq < 15)

    out["other_reads_detail"] = other
    # query-offset vs end histogram for alt reads, distinguishing strand:
    # for + reads, query-left == ref-left; query-right == ref-right end
    out["alt_offset_from_read_start_ref_bases"] = [r["left_refdist"] for r in alt_reads]
    out["alt_offset_from_read_end_ref_bases"] = [r["right_refdist"] for r in alt_reads]
    for r in alt_reads:
        r["near_which_ref_end"] = "left" if r["left_refdist"] <= r["right_refdist"] else "right"
    out["alt_near_end_kind"] = [r["near_which_ref_end"] for r in alt_reads]
    return out

def mismatch_profile(name, bam, ref_ctx):
    """Full per-base mismatch list for one read (alt reads) using consensus ctx."""
    for r in bam.fetch(CHROM, POS0 - 400, POS0 + 400):
        if r.query_name != name or r.is_secondary or r.is_supplementary:
            continue
        seq, qual = r.query_sequence, r.query_qualities
        refpos2q = {}
        qp = 0
        for op, l in r.cigartuples:
            if op == 4: qp += l
            elif op in (0, 7, 8):
                for k in range(l): refpos2q[r.reference_start + k] = qp + k
                qp += l
            elif op == 1: qp += l
        mm = []
        for rp, qi in sorted(refpos2q.items()):
            if qi >= len(seq): continue
            cb = ref_ctx.get(rp)
            if cb is None: continue
            b = seq[qi]
            if b != cb and b not in "N":
                mm.append({"refpos": rp + 1, "read_base": b, "consensus": cb,
                           "bq": qual[qi] if qi < len(qual) else None,
                           "offset_from_left_ref_end_read": rp - r.reference_start})
        return {"qname": name, "cigar": r.cigarstring, "refstart": r.reference_start + 1,
                "refend": r.reference_end, "rlen": len(seq), "nm_tag": r.get_tag("NM") if r.has_tag("NM") else None,
                "strand": "-" if r.is_reverse else "+",
                "mismatches": mm}
    return None

def main():
    sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
    bt, bn = open_tumor(), open_normal()
    t = analyze("tumor", bt)
    n = analyze("normal", bn)
    # mismatch profiles using the tumor sample's own consensus as reference proxy
    t_ctx = {int(k) - 1: v for k, v in {k: v for k, v in zip(list(range(POS - 15, POS + 16)), list(t["ref_context_plus15"]))}.items()}
    # build wider consensus for mismatch profiling
    def wide_ctx(bam):
        ctx = collections.defaultdict(collections.Counter)
        for r in bam.fetch(CHROM, POS0 - 400, POS0 + 400):
            if r.is_secondary or r.is_supplementary or r.mapping_quality < 20: continue
            seq = r.query_sequence
            refpos2q = {}; qp = 0
            for op, l in r.cigartuples:
                if op == 4: qp += l
                elif op in (0, 7, 8):
                    for k in range(l): refpos2q[r.reference_start + k] = qp + k
                    qp += l
                elif op == 1: qp += l
            for rp, qi in refpos2q.items():
                if qi < len(seq): ctx[rp][seq[qi]] += 1
        return {rp: c.most_common(1)[0][0] for rp, c in ctx.items() if c.most_common(1)[0][1] >= 5}
    wc = wide_ctx(bt)
    prof = [mismatch_profile(nm, bt, wc) for nm in t["alt_mm_pending_names"]]
    t["alt_reads_mismatch_detail"] = [p for p in prof if p]
    # same for the normal alt read
    prof_n = [mismatch_profile(nm, bn, wc) for nm in n["alt_detail"][0].get("qname", [None]) and [n["alt_detail"][0]["qname"]]]
    n["alt_reads_mismatch_detail"] = [p for p in prof_n if p]

    res = {"tumor": t, "normal": n, "wide_consensus_chr19_30980_31060_plus": None}
    # local context window +-30 for artifact-prone motifs
    res["tumor_context_str"] = t["ref_context_plus15"]
    res["normal_context_str"] = n["ref_context_plus15"]
    res["tumor_mism_in_window"] = sum(1 for r in t["alt_reads_mismatch_detail"] for m in r["mismatches"])
    res["normal_mism_in_window"] = sum(1 for r in n["alt_reads_mismatch_detail"] for m in r["mismatches"])
    # alt-read overlap pairs: same qname pairs (both mates at site)?
    qnames = collections.Counter(r["qname"] for r in t["alt_detail"])
    res["tumor_alt_qname_counts"] = dict(qnames)
    # fragment-level: mate of alt reads -- where are mates?
    res["tumor_alt_mates"] = [(r["qname"], r["mate_start"], r["refstart"], r["refend"]) for r in t["alt_detail"]]
    res["normal_alt_mates"] = [(r["qname"], r["mate_start"], r["refstart"], r["refend"]) for r in n["alt_detail"]]
    # check if the 5 tumor alt reads' mates (from same fragments) overlap the site
    frag_qnames = set(qnames)
    mates_at_site = []
    for r in reads_at(bt):
        if r.query_name in frag_qnames and not r.is_secondary and not r.is_supplementary:
            mates_at_site.append((r.query_name, r.reference_start + 1, r.reference_end, r.is_read2,
                                  "-" if r.is_reverse else "+", r.query_sequence[0] if False else ""))
    res["tumor_reads_of_frag_qnames"] = mates_at_site

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0053/deep_view.json", "w") as f:
        json.dump(res, f, indent=1, default=str)
    # human-readable summary
    print("TUMOR context +-15 (variant at index 15, 0-based):")
    print(" ", res["tumor_context_str"])
    print("  alt query left dists:", t["alt_left_qdist"], " right dists:", t["alt_right_qdist"])
    print("  alt near-end kind   :", t["alt_near_end_kind"])
    print("  alt first-in-pair   :", t["alt_first_in_pair"])
    print("  alt mate starts     :", res["tumor_alt_mates"])
    print("  alt ref intervals   :", t["alt_refends"])
    print("  alt cigars          :", t["alt_cigars"])
    print("  alt first-in-pair+strand:", [(r["qname"], r["strand"], r["refstart"], r["refend"], r["left_qdist"], r["right_qdist"], r["bq"]) for r in t["alt_detail"]])
    print("  site BQ all reads <20 count:", t["n_reads_bq_lt20_at_site"], " <15:", t["n_reads_bq_lt15_at_site"])
    print("  ref bq fwd:", t["ref_bq_fwd"], " ref bq rev:", t["ref_bq_rev"])
    print("  other-base reads:", json.dumps(t["other_reads_detail"], default=str))
    print("  alt mismatch detail (first 5):")
    for p in t["alt_reads_mismatch_detail"]:
        print("   ", p["qname"], "strand", p["strand"], "int", p["refstart"], "-", p["refend"], "rlen", p["rlen"], "NMtag", p["nm_tag"])
        for m in p["mismatches"]:
            print("      mm", m)
    print("\nNORMAL context +-15:")
    print(" ", res["normal_context_str"])
    print("  normal alt detail:", json.dumps(n["alt_detail"], default=str))
    for p in n["alt_reads_mismatch_detail"]:
        print("   ", p["qname"], "strand", p["strand"], "int", p["refstart"], "-", p["refend"], "rlen", p["rlen"], "NMtag", p["nm_tag"])
        for m in p["mismatches"]:
            print("      mm", m)
    print("  normal ref bq fwd:", n["ref_bq_fwd"], " rev:", n["ref_bq_rev"])
    print("  normal other reads:", json.dumps(n["other_reads_detail"], default=str))

if __name__ == "__main__":
    main()