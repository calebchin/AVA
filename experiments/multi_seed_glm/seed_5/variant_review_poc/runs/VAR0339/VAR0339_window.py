"""Custom context check for VAR0339 (VAR0339_window.py), v2.
Fetches reads overlapping chr17:40294636 +-40bp, uses MD tags to map each
read's mismatches to offsets from the candidate site (deduped per read),
plus site bases at the exact column and indel events."""
import sys, json, re, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa

CHROM, POS = "chr17", 40294636  # 1-based
POS0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0339/context_check.json"
MD_RE = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")


def md_events(read):
    """Return list of (kind, ref_position, query_base) mismatches/deletions from MD."""
    if not read.has_tag("MD"):
        return None
    md = read.get_tag("MD")
    refpos = read.reference_start
    idx = 0
    out = []
    while idx < len(md):
        m = MD_RE.match(md, idx)
        idx = m.end()
        if m.group(1):
            refpos += int(m.group(1))
        elif m.group(2):
            # deletion: consume alt bases from CIGAR-independent MD span
            refpos += len(m.group(2)) - 1
            out.append(("del", refpos, None))
            refpos += 1
        else:
            out.append(("mm", refpos, None))
            refpos += 1
    return out


def scan(bam, label):
    reads_seen = 0
    site_base = collections.Counter()   # bases at exact site column
    site_ref_base = None
    mm_offsets = collections.Counter()  # MD mm offsets rel to site (0 = at site)
    del_events = collections.Counter()
    ins_events = collections.Counter()
    flag_counts = collections.Counter()
    read_end_dist = []
    seen = set()
    for read in bam.fetch(CHROM, POS0 - 40, POS0 + 40):
        if read.query_name + "/" + str(read.reference_start) in seen:
            continue  # same read appearing once normally; guard anyway
        seen.add(read.query_name + "/" + str(read.reference_start))
        reads_seen += 1
        flag_counts[read.flag] += 1
        ev = md_events(read)
        if ev is None:
            continue
        rd_events = [e for e in ev if isinstance(e[1], int) and 0 <= e[1] - (POS0 - 40) <= 80]
        for kind, rpos, _ in ev:
            if abs(rpos - POS0) > 40:
                continue
            if kind == "mm":
                mm_offsets[rpos - POS0] += 1
            else:
                del_events[rpos - POS0] += 1
    # exact site column via pileup for base + end-distance
    for col in bam.pileup(CHROM, POS0, POS0 + 1, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            rd = pr.alignment
            b = rd.query_sequence[pr.query_position]
            site_base[b] += 1
            if site_ref_base is None:
                site_ref_base = b
            read_end_dist.append(min(POS0 - rd.reference_start,
                                     rd.reference_end - 1 - POS0))
    return {
        "sample": label,
        "reads_fetched": reads_seen,
        "flag_counts": {str(k): v for k, v in sorted(flag_counts.items())},
        "site_base_counts": dict(site_base),
        "mm_offsets_rel_to_site": {str(k): v for k, v in sorted(mm_offsets.items())},
        "del_at_offsets": {str(k): v for k, v in sorted(del_events.items())},
        "ins_events": dict(ins_events),
        "end_dist_site": sorted(read_end_dist),
    }


res = {}
bam = open_tumor()
res["tumor"] = scan(bam, "tumor")
bam.close()
bam = open_normal()
res["normal"] = scan(bam, "normal")
bam.close()

res["note"] = ("MD-derived mismatches within +-40bp of chr17:40294636 keyed by offset "
               "from the site; end_dist_site = distance from site to nearest read end "
               "(reference coords).")
with open(OUT, "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))