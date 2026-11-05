import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, json
from collections import Counter

pos0 = 168587809 - 1
ref, alt = "G", "A"
out = {}

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    # NM distribution of all reads at site
    res = {"nm_ref_reads": Counter(), "cigar_ref": Counter(), "mm_alt_reads": [], "local_mismatch_alts": [], "base_dist_ref": Counter()}
    for rd in fh.fetch("chr6", pos0 - 60, pos0 + 60):
        nmp = rd.get_tag("NM") if rd.has_tag("NM") else -1
        seq = rd.query_sequence
        # align: only look at reads actually covering the site
        if rd.is_unmapped or rd.reference_end is None or rd.reference_start is None:
            continue
        if rd.reference_start <= pos0 < rd.reference_end:
            base = rd.query_sequence[pos0 - rd.reference_start] if rd.query_sequence else None
            res["base_dist_ref"][f"{base}"] += 1
            if base != ref:
                # alt/other read: record its non-ref mismatches across an 80bp window
                mm = []
                if rd.query_sequence:
                    for i in range(max(0, pos0 - rd.reference_start - 40), min(len(rd.query_sequence), pos0 - rd.reference_start + 40)):
                        rp = rd.reference_start + i
                        try:
                            loc_rb = fh.get_reference_sequence()[rp] if hasattr(fh, 'get_reference_sequence') else None
                        except Exception:
                            loc_rb = None
                    # simpler: count NM minus 1 as "extra mismatches beyond the variant"
                    res["mm_alt_reads"].append({"bq": rd.query_qualities[pos0 - rd.reference_start] if rd.query_qualities else None,
                                                "nm": int(nmp), "strand": "+" if not rd.is_reverse else "-",
                                                "start": rd.reference_start, "dup": bool(rd.is_duplicate),
                                                "mapq": rd.mapping_quality, " cigar": rd.cigarstring[:40]})
                    res["nm_ref_reads"][f"alt_nm={nmp}"] += 1
            else:
                res["nm_ref_reads"][f"ref_nm={nmp}"] += 1
                res["cigar_ref"][ (rd.cigarstring or "")[:60] ] += 1
    out[name] = {"nm_split": dict(res["nm_ref_reads"]), "base_counts_at_site": dict(res["base_dist_ref"]),
                 "alt_reads_detail": res["mm_alt_reads"]}

print(json.dumps(out, indent=1))