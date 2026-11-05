import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access, pysam

POS0 = 23941274  # 0-based

def window_mismatch_profile(bam, name):
    reads = list(bam.fetch("chr22", POS0, POS0+1))
    out = {"n_reads": len(reads), "mq0": collections.Counter(), "nm_by_altcall": {"T": collections.Counter(), "G": collections.Counter()}}
    # per-read window mismatch positions: scan a +/-60bp window for non-"ref-consensus" bases among reads supporting each allele
    win_reads = list(bam.fetch("chr22", POS0-60, POS0+61))
    # build consensus from high-MQ reads at each window position
    cons = {}
    for p in range(POS0-50, POS0+51):
        cnt = collections.Counter()
        for a in win_reads:
            if a.mapping_quality < 20: continue
            for qs, rp in a.get_aligned_pairs(matches_only=True):
                if rp == p:
                    cnt[a.query_sequence[qs].upper()] += 1
        cons[p] = cnt.most_common(1)[0][0] if cnt else None
    # alt-calling read classification
    alt_reads, ref_reads = [], []
    for a in reads:
        seq = a.query_sequence
        qual = a.query_qualities
        for qs, rp in a.get_aligned_pairs(matches_only=True):
            if rp != POS0: continue
            b = seq[qs].upper()
            if b == "T": alt_reads.append(a)
            elif b == "G": ref_reads.append(a)
    def read_mismatch_vs_consensus(a):
        mism = 0; positions = []
        for qs, rp in a.get_aligned_pairs(matches_only=True):
            if rp in cons and cons[rp] is not None:
                if a.query_sequence[qs].upper() != cons[rp].upper():
                    mism += 1
                    positions.append(rp - POS0)
        return mism, positions
    stats = {"alt": [], "ref": []}
    for tag, group in (("alt", alt_reads), ("ref", ref_reads)):
        for a in group:
            m, posns = read_mismatch_vs_consensus(a)
            extra_nonvar = sum(1 for p in posns if p != 0)
            stats[tag].append({"mq": a.mapping_quality, "nm": a.get_tag("NM") if a.has_tag("NM") else None,
                               "extra_mismatches_vs_consensus_excl_variant": extra_nonvar,
                               "mismatch_offsets": [p for p in posns if p != 0],
                               "start": a.reference_start, "end": a.reference_end,
                               "read_len": len(a.query_sequence), "is_fwd": not a.is_reverse})
    # nearby alt allele observations in a +/-50 window (context)
    ctx = collections.Counter()
    for a in win_reads:
        for qs, rp in a.get_aligned_pairs(matches_only=True):
            if abs(rp - POS0) <= 50 and rp != POS0:
                b = a.query_sequence[qs].upper()
                if b not in ("G", "C", "T", "A"): continue
    print("=== %s ===" % name)
    print("depth reads:", len(reads), "alt:", len(alt_reads), "ref:", len(ref_reads))
    print("alt MQs:", [a.mapping_quality for a in alt_reads])
    print("ref MQ0 count among ref reads:", sum(1 for a in ref_reads if a.mapping_quality == 0))
    at = collections.Counter()
    for r in stats["alt"]: at[tuple(r["mismatch_offsets"])] += 1
    rt = collections.Counter()
    for r in stats["ref"]: rt[tuple(sorted(r["mismatch_offsets"][:5]))] += 1
    print("alt reads extra-mismatch offsets vs consensus (tuple counts):", dict(at))
    print("alt extra_mismatches distribution:", collections.Counter(r["extra_mismatches_vs_consensus_excl_variant"] for r in stats["alt"]))
    print("ref extra_mismatches distribution:", collections.Counter(r["extra_mismatches_vs_consensus_excl_variant"] for r in stats["ref"]))
    print("alt read details:", json.dumps(stats["alt"]))
    bam.close()

bt = bam_access.open_tumor()
window_mismatch_profile(bt, "TUMOR")
bn = bam_access.open_normal()
window_mismatch_profile(bn, "NORMAL")
