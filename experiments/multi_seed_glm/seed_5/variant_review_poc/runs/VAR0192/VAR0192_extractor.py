# Custom supplementary features for VAR0192 (my own copy; uses bam_access copy).
import sys, json, re
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "shared_bam_access",
    "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts/bam_access.py",
)
_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_mod)
open_tumor, open_normal = _mod.open_tumor, _mod.open_normal
import pysam

CHROM, POS = "chr2", 115833229  # 1-based
POS0 = POS - 1

out = {"chrom": CHROM, "pos": POS, "ref": "T", "alt": "A"}

# --- reference context via a read at the site (or fetch) ---
for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    info = {
        "context_plus_20": None,
        "nearby_indels_within_10bp": [],
        "alt_read_details": [],
        "fragment_ids_alt": [],
        "mismatches_in_alt_reads_local3bp": {},
        "pileup_other_bases": {},
        "indel_at_site_reads": 0,
    }
    # context: use pysam get_reference? Not available without fasta. Use consensus of ref reads.
    # Instead, reconstruct local sequence from high-MQ ref reads spanning +-15bp.
    spans = {}
    for read in f.fetch(CHROM, POS0 - 20, POS0 + 20):
        if read.mapping_quality < 20 or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        quals = read.query_qualities
        if seq is None:
            continue
        ref_pos = read.reference_start  # 0-based
        qpos = 0
        for op, ln in read.cigartuples or []:
            if op in (0, 7, 8):  # M/=/X
                for i in range(ln):
                    rp = ref_pos + i
                    if POS0 - 25 <= rp <= POS0 + 25:
                        spans.setdefault(rp, []).append(seq[qpos + i])
                qpos += ln
            elif op == 1:  # I
                if abs(ref_pos - POS0) <= 10:
                    info["nearby_indels_within_10bp"].append({"type": "I", "len": ln, "refpos": ref_pos})
                qpos += ln
            elif op == 2:  # D
                if abs(ref_pos - POS0) <= 10:
                    info["nearby_indels_within_10bp"].append({"type": "D", "len": ln, "refpos": ref_pos})
            elif op == 4:
                qpos += ln
            elif op == 3:
                pass
    ctx = {}
    for rp in sorted(spans):
        bases = spans[rp]
        counts = {}
        for b in bases:
            counts[b] = counts.get(b, 0) + 1
        ctx[rp] = counts
    info["local_base_counts"] = {str(rp): c for rp, c in ctx.items()}

    # alt read detail incl mates
    for read in f.fetch(CHROM, POS0, POS0 + 1):
        if read.mapping_quality < 1 or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        # determine base at position
        ref_pos = read.reference_start
        qpos = 0
        base = None
        bq = None
        indel_here = None
        for op, ln in read.cigartuples or []:
            if op in (0, 7, 8):
                if ref_pos <= POS0 < ref_pos + ln:
                    base = seq[qpos + (POS0 - ref_pos)]
                    bq = read.query_qualities[qpos + (POS0 - ref_pos)]
                qpos += ln
                ref_pos += ln
            elif op == 1:
                if abs(ref_pos - POS0) <= 5:
                    indel_here = ("I", ln)
                qpos += ln
            elif op == 2:
                if ref_pos <= POS0 < ref_pos + ln:
                    indel_here = ("D", ln)
                ref_pos += ln
        if read.is_duplicate:
            tag = "dup"
        else:
            tag = ""
        info["fragment_ids_alt"].append({
            "qname": read.query_name,
            "strand": "-" if read.is_reverse else "+",
            "mate_start": read.next_reference_start,
            "is_read1": read.is_read1,
            "is_read2": read.is_read2,
            "dup": read.is_duplicate,
            "base": base,
            "bq": bq,
            "indel_near": indel_here,
        })
    out[label] = info
    f.close()

# summarize alt fragments
def summarize(d):
    alts = [r for r in d.get("fragment_ids_alt", []) if r.get("base") == "A"]
    frags = sorted(set((r["qname"].split("/")[0]) for r in alts))
    return {
        "alt_reads": len(alts),
        "distinct_qnames_fragments": len(frags),
        "fragments": frags,
        "read1_read2": {"r1": sum(r["is_read1"] for r in alts), "r2": sum(r["is_read2"] for r in alts)},
        "indel_near_alt_reads": sum(1 for r in alts if r["indel_near"]),
    }

out["tumor_summary"] = summarize(out["tumor"])
out["normal_summary"] = summarize(out["normal"])

# local context consensus (most common base per refpos) for tumor
ctx = out["tumor"]["local_base_counts"]
cons = {}
for rp, counts in sorted(ctx.items(), key=lambda x: int(x[0])):
    cons[int(rp)] = max(counts.items(), key=lambda kv: kv[1])[0]
rp0 = POS0
s = "".join(cons.get(rp, "?") for rp in range(rp0 - 15, rp0 + 16))
out["tumor_context_consensus_-15_+15"] = s
out["context_alt_center"] = s[:15] + "[" + (s[15] if len(s) > 15 else "?") + "]" + s[16:]

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0192/supplementary.json", "w") as fh:
    json.dump(out, fh, indent=1)

print("context (-15..+15):", out["context_alt_center"])
print("tumor alt frags:", out["tumor_summary"]["distinct_qnames_fragments"], "of", out["tumor_summary"]["alt_reads"], "r1/r2:", out["tumor_summary"]["read1_read2"])
print("tumor alt reads with nearby indel:", out["tumor_summary"]["indel_near_alt_reads"])
print("nearby indels tumor:", out["tumor"]["nearby_indels_within_10bp"])
print("normal alt reads:", out["normal_summary"]["alt_reads"])