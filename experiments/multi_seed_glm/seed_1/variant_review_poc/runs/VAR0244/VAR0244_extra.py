"""VAR0244 supplementary read-level checks (agent-modified extractor; private folder).

Adds to the shipped extractor:
  1. NM distribution of REF reads vs ALT reads (baseline comparison).
  2. Local context within +/-15bp: per-offset non-reference fraction among all
     reads (proxy local consensus = majority base), split by ref/alt locus reads.
  3. Indel CIGAR ops within +/-60bp, per read group.
  4. Fragment structure of alt reads: distinct starts, mate starts, MQ>=30.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from collections import Counter
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 37874352, "G", "C"
locus0 = POS - 1
W_LOCAL, W_WIDE = 15, 60

def analyze(bam, label):
    ref_reads, alt_reads, other_reads = [], [], []
    del_span = 0
    for r in bam.fetch(CHROM, locus0, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        base = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == locus0:
                base = r.query_sequence[qp]
                break
        if base is None:
            del_span += 1
            continue
        if base == REF:
            ref_reads.append(r)
        elif base == ALT:
            alt_reads.append(r)
        else:
            other_reads.append(r)

    def nm_counter(reads):
        return dict(sorted(Counter(int(r.get_tag("NM")) if r.has_tag("NM") else -1 for r in reads).items()))

    out = {
        "locus_reads": {"ref": len(ref_reads), "alt": len(alt_reads), "other": len(other_reads), "del_spanning": del_span},
        "nm_ref_reads": nm_counter(ref_reads),
        "nm_alt_reads": nm_counter(alt_reads),
        "nm_other_reads": nm_counter(other_reads),
    }

    # local consensus per offset from ALL reads
    all_reads = ref_reads + alt_reads + other_reads
    per_offset_all = {off: Counter() for off in range(-W_LOCAL, W_LOCAL + 1)}
    for r in all_reads:
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            off = rp - locus0
            if abs(off) <= W_LOCAL:
                per_offset_all[off][r.query_sequence[qp]] += 1
    local_consensus = {}
    for off, c in per_offset_all.items():
        tot = sum(c.values())
        if tot:
            mb, cnt = c.most_common(1)[0]
            local_consensus[off] = (mb[0], round(cnt / tot, 3))

    for name, group in (("ref", ref_reads), ("alt", alt_reads)):
        ctx = {}
        for off in range(-W_LOCAL, W_LOCAL + 1):
            c = Counter()
            for r in group:
                for qp, rp in r.get_aligned_pairs(matches_only=True):
                    if rp - locus0 == off:
                        c[r.query_sequence[qp]] += 1
                        break
            tot = sum(c.values())
            if not tot:
                continue
            mb, frac = local_consensus.get(off, (None, None))
            nonref = tot - c.get(mb, 0) if mb else 0
            ctx[off] = {"tot": tot, "nonref_frac": round(nonref / tot, 3), "consensus_frac": frac}
        hot = {o: x for o, x in ctx.items() if abs(o) > 0 and x["tot"] >= 5 and x["nonref_frac"] >= 0.10}
        out[f"local_context_{name}"] = {"hot_offsets_nonref10pct": hot if hot else "none",
                                        "detail": ctx}

    for name, group in (("ref", ref_reads), ("alt", alt_reads)):
        ind = Counter()
        reads_with = 0
        for r in group:
            had = False
            for op, ln in (r.cigartuples or []):
                if op in (1, 2):
                    ind["I" if op == 1 else "D"] += 1
                    had = True
            if had:
                reads_with += 1
        out[f"indel_ops_{name}"] = {"counts": dict(ind), "reads_with_indel": reads_with}

    frs = [(r.reference_start, r.next_reference_start, r.template_length) for r in alt_reads]
    out["alt_structure"] = {
        "distinct_starts": len(set(f[0] for f in frs)),
        "distinct_mate_starts": len(set(f[1] for f in frs)),
        "distinct_templates_tl": len(set(f for f in frs)),
        "mq_ge30": sum(1 for r in alt_reads if r.mapping_quality >= 30),
    }
    out["alt_read_table2"] = [
        {"qname": r.query_name, "strand": "+" if not r.is_reverse else "-",
         "start": r.reference_start + 1,
         "mate_start": r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
         "tlen": r.template_length, "mq": r.mapping_quality,
         "insert_len": r.infer_query_length(), "nm": int(r.get_tag("NM")) if r.has_tag("NM") else None}
        for r in alt_reads]
    bam.close()
    return out

res = {"tumor": analyze(open_tumor(), "tumor"), "normal": analyze(open_normal(), "normal")}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0244/evidence_extra.json", "w") as f:
    json.dump(res, f, indent=1)

for s, d in res.items():
    print("==", s.upper())
    for k, v in d.items():
        if k.endswith("_context_ref") or k.endswith("_context_alt"):
            print(k, "hot:", v["hot_offsets_nonref10pct"])
        else:
            print(k, ":", v)