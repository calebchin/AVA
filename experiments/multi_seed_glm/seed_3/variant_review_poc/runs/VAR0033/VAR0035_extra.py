"""Custom read-level view for VAR0033 chr10:129752541 C>T.
Uses the shared bam_access helper (scripts dir added to sys.path).
Examines: full mismatch profile of alt reads (C>T / G>A damage signature),
mate-read support, and ref-read mismatch context in a neighboring window.
"""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 129752541, "C", "T"
REF0 = POS - 1  # 0-based

def reads_at(bam):
    return list(bam.fetch(CHROM, REF0, POS))

def mismatches(read, fasta_ref_seq_fn):
    """Return list of (refpos0, refbase, readbase) for aligned mismatches."""
    out = []
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        rb = fasta_ref_seq_fn(rp)
        qb = read.query_sequence[qp]
        if rb is None or qb is None or qb == "N":
            continue
        if qb.upper() != rb.upper():
            out.append((rp, rb.upper(), qb.upper()))
    return out

def build_ref_seq(reads):
    """Consensus ref base at each position in window from ref-supporting reads."""
    counts = collections.defaultdict(collections.Counter)
    for r in reads:
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            counts[rp][r.query_sequence[qp].upper()] += 1
    return {rp: c.most_common(1)[0][0] for rp, c in counts.items()}

report = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = [r for r in reads_at(bam) if not (r.is_duplicate or r.is_secondary or r.is_supplementary)]
    refseq = build_ref_seq(reads)
    # alt-carrying reads
    alts, refs = [], []
    for r in reads:
        b = r.query_alignment_sequence  # not used
        # base at POS
        base = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == REF0:
                base = r.query_sequence[qp]
                qpos = qp
        if base is None:
            continue
        mm = mismatches(r, lambda rp: refseq.get(rp))
        entry = {
            "name": r.query_name, "strand": "-" if r.is_reverse else "+",
            "base": base, "mapq": r.mapping_quality, "read_len": r.query_length,
            "nm_flag": r.get_tag("NM") if r.has_tag("NM") else None,
            "all_mismatches": [(rp - REF0, rb, qb) for rp, rb, qb in mm],
        }
        # mate info
        entry["mate_rev"] = r.is_proper_pair and r.mate_is_reverse
        # does mate read overlap POS?
        if abs(r.template_length) > 0:
            lo = r.reference_start if r.template_length > 0 else r.next_reference_start
            hi = r.next_reference_start if r.template_length > 0 else r.reference_end
            entry["mate_covers_pos"] = (r.next_reference_start is not None and
                                        r.next_reference_start <= REF0 < (r.reference_end if False else 0))
        if base is not None and base.upper() == ALT:
            alts.append(entry)
        elif base is not None and base.upper() == REF:
            refs.append(entry)
    report[name] = {
        "n_reads": len(reads),
        "alt_reads": alts,
        "alt_reads_with_extra_mismatches": [a for a in alts if len(a["all_mismatches"]) >= 3],
        "counts": collections.Counter(r["nm_flag"] for r in refs),
    }

# In alt reads, count damage-type mismatches relative to reference:
# for + strand reads ref C->T ; for - strand reads ref G->A (complement)
dam = []
for name in report:
    for a in report[name]["alt_reads"]:
        ct = [m for m in a["all_mismatches"]
              if (m[1] == "C" and m[2] == "T") or (m[1] == "G" and m[2] == "A")]
        dam.append((name, a["name"], a["strand"], "CT/GA:", len(ct), ct,
                    "all_mm:", len(a["all_mismatches"]), a["all_mismatches"]))
for d in dam:
    print(d)

# ref-read C>T/G>A mismatch rate in window for background comparison
for name in report:
    tot_mm, tot_ctga, n = 0, 0, 0
    for r in report[name]["alt_reads"] + []:
        passtat = None
    n = 0
    for entry in report[name].get("counts", {}):
        pass
    report[name].pop("counts", None)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0033/VAR0033_extra.json", "w") as f:
    json.dump(report, f, indent=1, default=str)

# background: mismatch & C>T rate among REF reads (tumor)
bam = open_tumor()
reads = [r for r in reads_at(bam) if not (r.is_duplicate or r.is_secondary or r.is_supplementary)]
refseq = build_ref_seq(reads)
tot = mm = ct = 0
for r in reads:
    base = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == REF0:
            base = r.query_sequence[qp]
    if base is None or base.upper() != REF:
        continue
    n += 1
    for rp, rb, qb in mismatches(r, lambda rp: refseq.get(rp)):
        tot_mm += 1
        if (rb == "C" and qb == "T") or (rb == "G" and qb == "A"):
            ct += 1
print(f"TUMOR ref-read background: n_reads={n} tot_mm={tot_mm} mm_rate={tot_mm/(n*100):.5f} C>T/G>A_mm={ct}")