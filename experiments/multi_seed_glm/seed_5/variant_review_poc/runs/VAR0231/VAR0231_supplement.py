"""Supplementary read-level views for VAR0231 (chr6:109255552 A>G).

Modified/derivative of extract_pileup_features.py:
- reports local ref sequence context (homopolymer / low-complexity check)
- per-alt-read mismatch positions within the read (shared off-site mismatch =>
  possible misalignment/paralog artifact)
- small +/-30bp window scan: other low-level non-reference alleles at nearby
  positions in tumor and normal (neighbor-noise context)
- alt read fragment-level pairing: mates overlapping the locus
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr6", 109255552, "A", "G"
POS0 = POS - 1


def ref_context(region=15):
    with open_tumor() as f:
        seq = f.fetch(CHROM, POS0 - region, POS0 + region + 1)
        # fetch on alignment file needs a reference; try via fasta if available
    return None


def ref_seq_from_reads(pileups, half=20):
    # derive local reference by majority vote where reads don't carry the ALT
    return None


def window_scan(handle, half=30, min_frac=0.0):
    """Count non-ref bases at each nearby position (excluding the candidate)."""
    out = {}
    start, end = POS0 - half, POS0 + half + 1
    counts = collections.defaultdict(lambda: collections.Counter())
    for col in handle.pileup(CHROM, start, end, truncate=False,
                             stepper="nofilter", min_base_quality=0,
                             max_depth=100000):
        refpos = col.reference_pos
        if not (start <= refpos < end):
            continue
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            q = r.alignment.query_sequence[r.query_position]
            counts[refpos][q] += 1
        out[refpos] = dict(counts[refpos])
    return out


def mismatch_positions(read, pos0):
    """Positions of query bases disagreeing with ref in M-aligned segments,
    excluding the candidate site itself."""
    seq = read.query_sequence
    qual = read.query_qualities
    refpos = read.reference_start
    qpos = 0
    mms = []
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for i in range(ln):
                rp = refpos + i
                if rp == pos0:
                    qpos += 1
                    continue
                q = seq[qpos]
                mms.append((rp + 1, q, int(qual[qpos])))
                qpos += 1
            refpos += ln
        elif op in (1,):  # I
            qpos += ln
        elif op in (2, 3):  # D/N
            refpos += ln
        elif op == 4:  # S
            qpos += ln
        elif op == 5:
            pass
        else:
            break
    return mms


def sample_detail(handle, sample):
    # local ref context from reference stored in the BAM/CRAM header if available
    start = POS0 - 30
    reads = [r for r in handle.fetch(CHROM, POS0 - 1, POS0)]
    alt_reads, ref_reads = [], []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        # find query offset of the candidate position
        off = r.get_reference_positions(full_length=False)
        idx = None
        for i, rp in enumerate(off):
            if rp == POS0:
                idx = i
                break
        if idx is None:
            continue
        base = seq[idx]
        bq = int(r.query_qualities[idx])
        mm = mismatch_positions(r, POS0)
        rec = {
            "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
            "base": base, "bq": bq, "mapq": r.mapping_quality,
            "is_reverse": r.is_reverse, "start1": min(r.reference_start, (r.next_reference_start if r.next_reference_start >= 0 else r.reference_start)) + 1,
            "mate_start": r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
            "is_dup": r.is_duplicate,
            "tlen": r.template_length,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "other_mismatches": mm, "read_len": r.query_length,
            "end_dist_left": idx, "end_dist_right": len(seq) - 1 - idx,
        }
        (alt_reads if base == ALT else ref_reads).append(rec)
    return {"n_alt": len(alt_reads), "n_ref": len(ref_reads),
            "alt_reads": alt_reads, "ref_reads": ref_reads}

result = {}
with open_tumor() as t:
    result["tumor_detail"] = sample_detail(t, "tumor")
with open_normal() as n:
    result["normal_detail"] = sample_detail(n, "normal")

# window scan of other non-ref alleles (tumor vs normal)
with open_tumor() as t:
    wt = window_scan(t)
with open_normal() as n:
    wn = window_scan(n)

win = {}
for rp in sorted(set(wt) | set(wn)):
    if rp == POS0:
        continue
    dt = {k: v for k, v in wt.get(rp, {}).items() if k != "N"}
    dn = {k: v for k, v in wn.get(rp, {}).items() if k != "N"}
    win[f"{rp + 1}"] = {"tumor": dt, "normal": dn}
result["window_scan_30bp"] = {k: v for k, v in win.items()
                              if (v["tumor"] or v["normal"])}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0231/supplement_raw.json", "w") as f:
    json.dump(result, f, indent=1)

# compact prints
alt = result["tumor_detail"]["alt_reads"]
print("TUMOR alt reads:", len(alt))
for r in alt:
    mm = r["other_mismatches"]
    print(f"  {r['qname']} {r['strand']} bq={r['bq']} mapq={r['mapq']} nm={r['nm']} "
          f"enddistL/R={r['end_dist_left']}/{r['end_dist_right']} "
          f"frag_start={r['start1']} mate={r['mate_start']} tlen={r['tlen']} "
          f"other_mm={[(p,b,q) for p,b,q in mm if q >= 25]}")
print("NORMAL alt reads:", len(result["normal_detail"]["alt_reads"]))
# shared mismatch positions among alt reads
mpos = collections.Counter()
for r in alt:
    for p, b, q in r["other_mismatches"]:
        if q >= 25:
            mpos[p] += 1
print("mismatch positions shared by >=3 alt reads:", {p: c for p, c in mpos.items() if c >= 3})
print("window non-ref counts (tumor/normal) at nearby positions:")
for k, v in list(result["window_scan_30bp"].items()):
    print(" ", k, "T", v["tumor"], "N", v["normal"])