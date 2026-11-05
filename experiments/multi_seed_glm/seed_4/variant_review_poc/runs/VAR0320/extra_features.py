"""Custom extra features for VAR0320 chr16:19289714 C>T.

Changes vs. shared extractor (which I ran unmodified for evidence.json):
  * ref-read NM distribution in tumor/normal (is the alt read's NM=4 anomalous?)
  * mate-consensus check: does the OTHER end of the alt fragment overlap the site,
    and if so which base/Q does it show? (a fragment disagreeing with its own
    mate is the classic single-fragment sequencing-error signature)
  * position of the variant within the read + which end
  * local base-quality / base context around the site in the alt read
  * count of non-reference bases at the locus by quality bucket, plus neighbor
    positions' non-ref counts at the same low frequency (local noise floor)
"""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr16", 19289714, "C", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0320/extra_features.json"
res = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    site0 = POS - 1
    rec = {"ref_nm": [], "alt_reads": [], "mates": []}
    for r in bam.fetch(CHROM, site0, site0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.is_duplicate:
            continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # only reads that actually overlap the site with a base
        qp = r.get_reference_positions(full_length=True)
        idx = None
        if qp:
            for i, p in enumerate(qp):
                if p == site0:
                    idx = i
                    break
        if idx is None:
            continue
        b = r.query_sequence[idx].upper() if r.query_sequence else None
        q = r.query_qualities[idx] if r.query_qualities is not None else None
        entry = {"nm": nm, "base": b, "qual": int(q) if q is not None else None}
        if b == REF:
            rec["ref_nm"].append(nm)
        else:
            entry.update({"read_name": r.query_name, "start": r.reference_start,
                          "cigar": r.cigarstring, "mapq": r.mapping_quality,
                          "flag": r.flag, "len": len(r.query_sequence),
                          "varidx_from_start": idx, "idx_from_end": len(r.query_sequence) - 1 - idx,
                          "seq": r.query_sequence,
                          "qual": r.query_qualities.tolist() if r.query_qualities is not None else None})
            # mate check: does mate overlap the site?
            rec["alt_reads"].append(entry)
            if r.mate_is_unmapped:
                entry["mate_unmapped"] = True
            else:
                mstart = r.next_reference_start
                try:
                    mate = bam.mate(r)
                except ValueError:
                    mate = None
                if mate is not None:
                    mq2 = mate.get_reference_positions(full_length=True)
                    midx = None
                    if mq2:
                        for i, p in enumerate(mq2):
                            if p == site0:
                                midx = i
                                break
                    mate_info = {"covers_site": midx is not None}
                    if midx is not None:
                        mate_info.update({
                            "base": mate.query_sequence[midx].upper() if mate.query_sequence else None,
                            "qual": int(mate.query_qualities[midx]) if mate.query_qualities is not None else None,
                            "nm": mate.get_tag("NM") if mate.has_tag("NM") else None,
                            "mapq": mate.mapping_quality,
                        })
                    rec["mates"].append({r.query_name: mate_info})
    # neighbor noise: non-ref counts at +/1..3 positions in same fetch window
    nb = {}
    for dp in (POS - 3, POS - 2, POS - 1, POS + 1, POS + 2, POS + 3):
        p0 = dp - 1
        cnt = {}
        for r in bam.fetch(CHROM, p0, p0 + 1):
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            qp = r.get_reference_positions(full_length=True) if r.cigarstring else None
            if not qp:
                continue
            for i, p in enumerate(qp):
                if p == p0:
                    b = r.query_sequence[i].upper()
                    q = int(r.query_qualities[i]) if r.query_qualities is not None else -1
                    cnt[b] = cnt.get(b, 0) + 1
                    if b != "C":
                        cnt.setdefault("nonref_q", []).append((b, q))
                    break
        nb[dp] = cnt
    rec["neighbor_counts"] = nb
    res[name] = rec

with open(OUT, "w") as f:
    json.dump(res, f, indent=2)

for name in res:
    import statistics
    rn = [x for x in res[name]["ref_nm"]]
    print(f"[{name}] n_ref_reads={len(rn)} NM mean={statistics.mean(rn):.2f} med={statistics.median(rn)} min={min(rn)} max={max(rn)} "
          f"P95={sorted(rn)[int(0.95*len(rn))-1]}")
    print(f"[{name}] neighbors:", json.dumps(res[name]["neighbor_counts"]))
    for a in res[name]["alt_reads"]:
        slim = {k: v for k, v in a.items() if k != "qual"}
        print(f"[{name}] ALT READ:", json.dumps(slim))
    print(f"[{name}] mates:", json.dumps(res[name]["mates"]))