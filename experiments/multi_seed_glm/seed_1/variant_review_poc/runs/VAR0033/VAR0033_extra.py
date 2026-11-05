"""VAR0033 custom read-level features (my own copy, standalone).

Extra views the shared extractor does not provide:
  - NM (mismatch) distribution of REF reads, to compare against alt reads' NM
  - read1/read2 flag, mate coordinates and GC/AG orientation of alt reads
  - local sequence context +/- 6bp around the locus per read (damage/misalignment check)
  - other mismatches carried by each alt read within the read (mismatch pattern sharing)
  - exact alt-read start/end coordinates and insert sizes
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr10", 129752541, "C", "T"  # 1-based
ZPOS = POS - 1  # 0-based


def ref_base_at(read, pos0):
    """Return read base aligned to reference pos0, with quality, via get_aligned_pairs-ish walk."""
    for qpos, rpos in read.get_aligned_pairs(with_seq=False):
        if rpos == pos0:
            if qpos is None:
                return None, None
            return read.query_sequence[qpos], read.query_qualities[qpos]
    return None, None


def summarize(sample_name, fh):
    reads = list(fh.fetch(CHROM, ZPOS - 60, ZPOS + 60))
    covering = [r for r in reads if r.reference_start <= ZPOS < r.reference_end
                and not r.is_duplicate and not r.is_secondary and not r.is_supplementary and not r.is_unmapped]
    out = {"sample": sample_name, "covering_primary": len(covering)}
    ref_nms = [r.get_tag("NM") if r.has_tag("NM") else None for r in covering
               if ref_base_at(r, ZPOS)[0] == REF]
    ref_nms = [n for n in ref_nms if n is not None]
    out["ref_read_NM"] = dict(collections.Counter(ref_nms))
    # build pileup consensus per position in +/-30 window (majority base), so we can
    # count each read's mismatches vs CONSENSUS without needing a reference fasta
    win_lo, win_hi = ZPOS - 30, ZPOS + 30
    consensus = {}
    for p in range(win_lo, win_hi):
        c = collections.Counter()
        for r in covering:
            for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                if rpos == p:
                    c[r.query_sequence[qpos].upper()] += 1
        if c:
            consensus[p] = c.most_common(1)[0][0]
    alt_reads = []
    for r in covering:
        b, q = ref_base_at(r, ZPOS)
        if b == ALT:
            mm = []
            for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                if rpos in consensus and r.query_sequence[qpos].upper() != consensus[rpos]:
                    mm.append(f"{consensus[rpos]}>{r.query_sequence[qpos].upper()}@{rpos - ZPOS:+d}")
            out["alt_read_detail"] = 1
            alt_reads.append({
                "qname": r.query_name,
                "flag_read1_or_2": "R1" if r.is_read1 else ("R2" if r.is_read2 else "?"),
                "strand": "+" if not r.is_reverse else "-",
                "mate_strand_read": "mate_rev" if (r.is_paired and (r.mate_is_reverse != r.is_reverse)) else "same-dir",
                "mapq": r.mapping_quality,
                "bq_alt": q,
                "ref_start": r.reference_start + 1,
                "ref_end": r.reference_end,
                "insert_size": r.template_length,
                "mate_start": r.next_reference_start + 1 if r.next_reference_start else None,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "mismatches_vs_ref_nearby": mm[:15],
            })
    out["alt_reads"] = alt_reads
    out["consensus_context_10bp"] = "".join(consensus.get(p, "N") for p in range(ZPOS - 5, ZPOS + 6))
    # fragment-start redundancy among ref reads at same starts as alt reads (co-occurring stack?)
    alt_starts = {a["ref_start"] for a in alt_reads}
    ref_reads_sharing_started = collections.Counter()
    for r in covering:
        b, _ = ref_base_at(r, ZPOS)
        if b == REF and (r.reference_start + 1) in alt_starts:
            ref_reads_sharing_started[r.reference_start + 1] += 1
    out["ref_reads_sharing_alt_starts"] = dict(ref_reads_sharing_started)
    # consensus context around locus from reference
    try:
        refseq = fh.get_reference_sequence()
    except Exception:
        refseq = None
    return out


out = {"tumor": summarize("tumor", open_tumor()), "normal": summarize("normal", open_normal())}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0033/evidence_extra.json", "w") as f:
    json.dump(out, f, indent=2)

for s in out:
    print(s.upper())
    print("  ref-read NM dist:", out[s]["ref_read_NM"])
    for a in out[s]["alt_reads"]:
        print("  ALT:", a)
    print("  ref reads sharing alt start positions:", out[s]["ref_reads_sharing_alt_starts"])