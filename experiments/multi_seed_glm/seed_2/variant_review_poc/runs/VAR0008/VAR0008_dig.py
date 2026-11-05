"""VAR0008 custom per-read dig v3 (no MD tag available): read-space context at the site."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS0 = 132982237 - 1  # 0-based
CHROM = "chr5"

def full_table(bam, label):
    rows = []
    for r in bam.fetch(CHROM, POS0 - 150, POS0 + 150):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        pairs = list(r.get_aligned_pairs(matches_only=True))  # (query_pos, ref_pos)
        qpos = None
        for q, p in pairs:
            if p == POS0:
                qpos = q
                break
        if qpos is None:
            continue  # site covered by deletion/skip in this read
        L = len(seq)
        base = seq[qpos].upper()
        bq = int(r.query_qualities[qpos])
        strand = "-" if r.is_reverse else "+"
        # translate read-space base to forward-strand space
        tr = {"A": "T", "T": "A", "C": "G", "G": "C"} if strand == "-" else {}
        allele_fwd = tr.get(base, base)
        # read-space cycle positions: for '-' strand, ref-start end of read is the LAST cycle
        cyc = (L - 1 - qpos) if strand == "-" else qpos   # 0 = first cycle of read
        ctx = seq[max(0, qpos - 4):qpos + 5]
        qctx = [int(x) for x in r.query_qualities[max(0, qpos - 4):qpos + 5]]
        rows.append({
            "allele_fwd": allele_fwd, "read_base": base, "strand": strand, "bq": bq,
            "mapq": r.mapping_quality, "ref_start": r.reference_start,
            "read_len": L, "qpos_of_site": qpos,
            "cycle_from_read_5p": cyc, "cycle_from_read_3p": L - 1 - cyc,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "ctx_readspace": ctx, "qctx": qctx,
            "cigar": r.cigarstring,
        })
    alt = [x for x in rows if x["allele_fwd"] == "G"]
    other = [x for x in rows if x["allele_fwd"] not in ("A", "G")]
    print(f"### {label}: base-at-site reads={len(rows)} alt={len(alt)} other={len(other)}")
    for x in alt:
        print("ALT", json.dumps(x))
    # cycles: how deep into the read does the site sit?
    if alt:
        print("  ALT cycle-from-5p:", [x["cycle_from_read_5p"] for x in alt],
              "read lens:", [x["read_len"] for x in alt])
    # ref read cycle stats for comparison (ref fwd A)
    refs = [x for x in rows if x["allele_fwd"] == "A"]
    print("  REF median bq:", sorted(x['bq'] for x in refs)[len(refs)//2] if refs else None,
          " | REF cycle-from-3p spread:", sorted(x['cycle_from_read_3p'] for x in refs)[:10], "...",
          sorted(x['cycle_from_read_3p'] for x in refs)[-5:])
    return rows

out = {}
out["tumor"] = full_table(open_tumor(), "TUMOR")
out["normal"] = full_table(open_normal(), "NORMAL")
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0008/custom_dig.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print("wrote custom_dig.json")