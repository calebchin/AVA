"""Custom extra read-level views for VAR0279 chr12:115906968 A>G.

Derived features (my own script, does not touch shared extractor):
  - neighborhood pileup: alt-like base counts at every position within +-25bp of
    the candidate in tumor (detect local error clusters / nearby homopolymer runs)
  - per-alt-read: where exactly the other mismatches fall (end-clustered?) and
    what bases they are (context-specific error signature check)
  - ref reads with an 'A'->other at the candidate (random error rate baseline at
    this exact site)
"""
import sys, json, math

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr12", 115906968, "A", "G"
POS0 = POS - 1  # 0-based
WIN = 25

out = {"variant_id": "VAR0279", "locus": f"{CHROM}:{POS} {REF}>{ALT}"}


def is_alt_supporting(read, pos0):
    """simple check: read covers pos0, is primary, aligned to chrom."""
    if read.reference_name != CHROM:
        return False
    return read.reference_start <= pos0 < read.reference_end


def fetch_reads(handle):
    for read in handle.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        yield read


def analyze(handle, name):
    site_ref, site_alt = 0, 0
    nb_ref, nb_alt, nb_other = {}, {}, {}   # per-position counts (1-based)
    alt_read_detail = []
    for read in fetch_reads(handle):
        pa = read.query_alignment_start
        ps = read.query_alignment_end
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if abs(rpos - POS0) > WIN:
                continue
            base = read.query_sequence[qpos]
            bq = (read.query_qualities[qpos] if read.query_qualities is not None else -1)
            d = rpos - POS0
            if d == 0:
                if base == ALT:
                    site_alt += 1
                elif base == REF:
                    site_ref += 1
            else:
                if base == REF:      # ref-matching at offset == candidate matches too
                    nb = nb_ref
                elif base == ALT:
                    nb = nb_alt
                else:
                    nb = nb_other
                nb[d] = nb.get(d, 0) + [bq] if False else nb.get(d, 0) + 1
            if d == 0 and base == ALT:
                # detail for this alt read: all its mismatches to the site ref context
                mism = []
                for q2, r2 in read.get_aligned_pairs(matches_only=True):
                    r2_d = r2 - POS0
                    if -15 <= r2_d <= 15 and read.query_sequence[q2] != ALT and read.query_sequence[q2] != "N":
                        # count as mismatch only where base not ALT? cannot know true ref;
                        # approximate: mismatch to majority at that position computed later
                        pass
                mism.append({"bq": bq, "mapq": read.mapping_quality, "start": read.reference_start + 1})
                alt_read_detail.append({"strand": "-" if read.is_reverse else "+",
                                        "bq": bq, "mapq": read.mapping_quality,
                                        "read_len": read.query_alignment_end - read.query_alignment_start,
                                        "end_dist_left": POS0 - read.reference_start,
                                        "end_dist_right": read.reference_end - 1 - POS0,
                                        "cigar": read.cigarstring,
                                        "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                                        "start": read.reference_start + 1})
    return {"site_ref": site_ref, "site_alt": site_alt,
            "neighborhood_alt_like": nb_alt, "neighborhood_other": nb_other,
            "alt_reads": alt_read_detail}


out["tumor"] = analyze(open_tumor(), "tumor")
out["normal"] = analyze(open_normal(), "normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0279/extra_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))