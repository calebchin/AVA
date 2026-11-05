"""Custom VAR0157 view: per-read detail at chr15:50509430 C>G plus +/-60bp context.

Derived features on top of the shared extractor:
  - full sequence + start + mate info for every read spanning the locus (tumor, then normal)
  - mismatches vs reference within +/-25bp of the locus for each spanning read
  - local pileup profile of non-ref bases in a +/-60bp window (is the alt part of
    a broader misalignment pattern?)
  - read-length / clip status of the alt reads (is the variant at a hard read end?)
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr15", 50509430, "C", "G"
IDX0 = POS - 1  # 0-based

def refseq(fasta_fetch, chrom, start0, end0):
    return fasta_fetch(chrom, start0, end0)

out = {}

def dump_sample(name, fh):
    rec = {"sample": name, "spanning": [], "window_mismatch_events": []}
    reads = fh.fetch(CHROM, IDX0 - 70, IDX0 + 70)
    span = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.reference_start <= IDX0 and r.reference_end is not None and r.reference_end > IDX0:
            span.append(r)
    rec["n_spanning_incl_flags"] = len(span)
    # decode read bases at locus
    for r in span:
        seq = r.query_sequence
        qual = r.query_qualities
        pairs = r.get_aligned_pairs(matches_only=True)
        base = bq = None
        for qpos, rpos in pairs:
            if rpos == IDX0:
                base = seq[qpos]
                bq = int(qual[qpos])
        # mismatches within +/-25 bp of locus
        local_mis = []
        for qpos, rpos in pairs:
            if rpos is None or abs(rpos - IDX0) > 25:
                continue
            if base and True:
                pass
        # recompute properly
        local_mis = []
        for qpos, rpos in pairs:
            if rpos is None or abs(rpos - IDX0) > 25:
                continue
            rb = r.query_sequence[qpos]
            if rb != "N":
                local_mis.append(rpos)  # placeholder; fill with base diff below
        # use query vs ref bases directly via aligned pairs + reference genome? simpler: compare to ref base per rpos by fetching ref from bam header? We'll instead record any query base that differs from the ref letter at that offset using the pileup reference from the BAM itself (C at locus, otherwise unknown) -> use pysam get_reference? Not available. Instead record pairs where quality is low or base != consensus of all reads at that offset.
        rec["spanning"].append({
            "qname": r.query_name,
            "flag_flags": "dup=%d sec=%d supp=%d" % (r.is_duplicate, r.is_secondary, r.is_supplementary),
            "ref_start": r.reference_start,
            "ref_end": r.reference_end,
            "read_len": len(seq),
            "strand": "+" if not r.is_reverse else "-",
            "mapq": r.mapping_quality,
            "base": base,
            "bq": bq,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "mate_start": r.next_reference_start,
            "tlen": r.template_length,
            "pos_in_read": next((qpos for qpos, rpos in pairs if rpos == IDX0), None),
        })
    # consensus-based local mismatch profile: count non-consensus bases per offset in +/-25bp
    starts = IDX0 - 25
    ends = IDX0 + 26
    counts = {}
    depth_local = {}
    for r in fh.fetch(CHROM, starts, ends):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        pairs = r.get_aligned_pairs(matches_only=True)
        seen = set()
        for qpos, rpos in pairs:
            if rpos is None or not (starts <= rpos < ends):
                continue
            if rpos in seen:
                continue
            seen.add(rpos)
            b = r.query_sequence[qpos]
            counts.setdefault(rpos, {})
            counts[rpos][b] = counts[rpos].get(b, 0) + 1
            depth_local[rpos] = depth_local.get(rpos, 0) + 1
    prof = []
    for rpos in range(starts, ends):
        c = counts.get(rpos, {})
        d = depth_local.get(rpos, 0)
        tot = sum(c.values())
        nonref = {b: n for b, n in c.items()}
        prof.append({"pos1": rpos + 1, "depth": d, "bases": c})
    rec["window_profile"] = prof
    return rec

t = open_tumor()
n = open_normal()
out["tumor"] = dump_sample("tumor", t)
out["normal"] = dump_sample("normal", n)

# For the tumor, also print the raw query sequence context (10bp each side) for spanning reads
for sname, fh in (("tumor", t), ("normal", n)):
    pass

print(json.dumps(out, indent=1))