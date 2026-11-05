"""Custom views for VAR0298 chr15:29529272 T>G (derived from shared read-only helpers).

Added vs the shared extractor:
  1. Per-read mismatch profile of the two alt reads: where the mismatches fall
     along the read, what bases vs ref, to judge misalignment vs a clean read.
  2. Neighborhood scan (chr15:29529222-29529322): per-position non-ref counts and
     strand split in tumor and normal, to judge local noise / other-bases context.
  3. Homopolymer / sequence context at the site from reads.
Only alignment evidence, no external data.
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/.")  # noqa
from bam_access import open_tumor, open_normal  # noqa: E402
import pysam  # noqa: E402

POS = 29529271  # 0-based
CHROM = "chr15"
REF, ALT = "T", "G"
win_a, win_b = 29529222, 29529322  # 1-based inclusive window
out = {}

def per_read_alt_detail(bam):
    rows = []
    for r in bam.fetch(CHROM, POS - 200, POS + 200):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        pos = r.get_reference_positions(full_length=True)
        if pos is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        idx = pos.index(POS) if POS in pos else None
        if idx is None:
            continue
        if seq[idx] != ALT:
            continue
        refseq = r.get_reference_sequence()
        mism = []
        for qpos, rpos in r.get_aligned_pairs():
            if qpos is None:
                if idx - 40 <= (rpos - r.reference_start) <= idx + 40:
                    mism.append({"type": "del", "refpos": (rpos + 1) if rpos is not None else None})
            elif rpos is None:
                mism.append({"type": "ins", "offset": qpos, "base": seq[qpos]})
            elif idx - 40 <= qpos <= idx + 40:
                refbase = refseq[rpos - r.reference_start].upper() if refseq and 0 <= rpos - r.reference_start < len(refseq) else "?"
                mism.append({"type": "base", "offset": qpos, "refpos": rpos + 1,
                             "ref": refbase, "obs": seq[qpos], "bq": int(qual[qpos]),
                             "diff": refbase != seq[qpos].upper()})
        rows.append({
            "name": r.query_name, "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "start": r.reference_start + 1,
            "end": r.reference_end, "read_len": r.query_length,
            "cigar": r.cigarstring,
            "alt_offset_in_read": idx,
            "alt_bq": int(qual[idx]),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "alt_pos_from_end": min(idx, r.query_length - 1 - idx),
            "offsets_with_alt_base_elsewhere": [
                q for q, rp in enumerate(pos) if rp is not None and q != idx and seq[q] == ALT
            ],
            "mismatch_profile": mism,
        })
    return rows

def neighborhood(bam):
    counts = {}
    for r in bam.fetch(CHROM, win_a - 1, win_b):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        pairs = r.get_aligned_pairs()
        seq = r.query_sequence
        qual = r.query_qualities
        for qpos, rpos in pairs:
            if qpos is None or rpos is None or not (win_a - 1 <= rpos < win_b):
                continue
            d = counts.setdefault(rpos, [0, 0, collections.Counter(), collections.Counter()])
            d[2][seq[qpos]] += 1
            if seq[qpos] not in ("T",) or rpos != POS:
                continue
    # gather strand info per position non-ref
    res = {}
    for rpos in sorted(counts):
        c = counts[rpos][2]
        res[rpos + 1] = dict(c)
    return res

t = open_tumor()
n = open_normal()
out["tumor_alt_reads"] = per_read_alt_detail(t)
out["normal_alt_reads"] = per_read_alt_detail(n)

# strand-resolved neighborhood for tumor: count non-ref bases per position/strand
def strand_neighborhood(bam):
    res = collections.defaultdict(collections.Counter)
    for r in bam.fetch(CHROM, win_a - 1, win_b):
        if r.rname is None or r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        st = "-" if r.is_reverse else "+"
        for qpos, rpos in r.get_aligned_pairs():
            if qpos is None or rpos is None or not (win_a - 1 <= rpos < win_b):
                continue
            res[rpos + 1][st + ":" + r.query_sequence[qpos]] += 1
    return {p: dict(c) for p, c in sorted(res.items())}

out["tumor_strand_neighborhood"] = strand_neighborhood(t)
out["normal_strand_neighborhood"] = strand_neighborhood(n)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0298/custom_views.json", "w") as f:
    json.dump(out, f, indent=1)
print("alt reads:", json.dumps(out["tumor_alt_reads"], indent=1)[:3000])
print("normal alt reads:", len(out["normal_alt_reads"]))
# print concise neighborhood: positions with non-T non-ref counts (excluding T ref)
for p, d in out["tumor_strand_neighborhood"].items():
    tot = sum(d.values())
    if p == POS + 1:
        continue
    nonref = sum(v for k, v in d.items() if not k.endswith(":T"))
    if nonref >= 3:
        print("tumor-noisy", p, tot, {k: v for k, v in d.items() if not k.endswith(":T")})