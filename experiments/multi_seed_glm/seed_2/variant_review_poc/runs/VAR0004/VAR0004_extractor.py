"""Custom supplemental probe for VAR0004 chr2:152256243 T>G.
Modified copy (agent's own) of the shared extractor approach, adding:
- per-read MD-tag mismatch map over a +/-20bp window (local misalignment check)
- indel/deletion events near the site among reads at the site
- CIGAR-based indel state and NM distribution for tumor alt vs ref reads
Read-only via bam_access; writes only within this run directory.
"""
import sys, json, re, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 152256243, "T", "G"
ZERO, WIN = POS - 1, 20

def parse_md(md):
    """Yield ('match', n), ('mm', refpos), ('del', refpos, len) from an MD tag."""
    off = 0
    for m in re.finditer(r"(\d+)|([ACGTN])|\^([ACGTN]+)", md):
        if m.group(1):
            off += int(m.group(1))
        elif m.group(2):
            yield ("mm", off)
            off += 1
        else:
            d = m.group(3)
            yield ("del", off, len(d))
            off += len(d)

out = {"window_bp": WIN, "alt_reads": [], "ref_reads": [], "summary": {}}
hist = collections.Counter()
indel_events = collections.Counter()
for opener, sample in ((open_tumor, "tumor"), (open_normal, "normal")):
    f = opener()
    for read in f.fetch(CHROM, ZERO - WIN, ZERO + WIN + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        base_here = None
        for op, oplen in read.cigartuples or []:
            if op in (0, 7, 8):
                if read.reference_start <= ZERO < read.reference_start + oplen:
                    qp = ZERO - read.reference_start
                    s = read.query_sequence
                    if qp is not None and 0 <= qp < len(s):
                        base_here = s[qp]
                break
            elif op in (2, 3):
                if read.reference_start <= ZERO < read.reference_start + oplen:
                    break
                break
            elif op == 1:
                if read.reference_start == ZERO:
                    base_here = None
                break
        if sample == "tumor" and base_here not in (ALT, REF):
            continue  # site-bearing reads only
        is_alt = (base_here == ALT)
        qp_site, bq_site, seq_site = ZERO - read.reference_start, None, base_here
        if 0 <= qp_site < (len(read.query_qualities) if read.query_qualities is not None else 0):
            bq_site = read.query_qualities[qp_site]
            if read.query_sequence is not None and qp_site < len(read.query_sequence):
                seq_site = read.query_sequence[qp_site]
        try:
            md = read.get_tag("MD") if read.has_tag("MD") else None
        except KeyError:
            md = None
        mm_offsets, dels = [], []
        if isinstance(md, str):
            for ev in parse_md(md):
                if ev[0] == "mm":
                    if ZERO - WIN <= ev[1] <= ZERO + WIN and ev[1] != ZERO:
                        mm_offsets.append(ev[1] - ZERO)
                elif ev[0] == "del" and ZERO - WIN <= ev[1] <= ZERO + WIN:
                    dels.append(ev[1] - ZERO)
                    indel_events[f"{sample}_del_in_win"] += 1
        cig = read.cigartuples or []
        indels_near = sum(1 for op, oplen in cig if op in (1, 2)
                          and read.reference_start <= ZERO + WIN
                          and read.reference_end is not None and read.reference_end >= ZERO - WIN)
        rec = {
            "sample": sample, "is_alt": is_alt, "strand": "-" if read.is_reverse else "+",
            "mapq": read.mapping_quality,
            "bq_at_site": bq_site,
            "nm": (read.get_tag("NM") if read.has_tag("NM") else None),
            "window_mismatches_nonsite": mm_offsets,
            "dels_in_window": dels,
            "cigar_indel_ops_spanning_window": indels_near,
            "softclip": sum((op, l) for op, l in cig if op == 4 for _ in ()) or next((l for op, l in cig if op == 4), 0),
            "proper_pair": read.is_proper_pair,
            "dup": read.is_duplicate,
            "isize": read.template_length,
            "start": read.reference_start,
        }
        hist[(sample, is_alt, len(mm_offsets))] += 1
        if sample == "tumor":
            (out["alt_reads"] if is_alt else out["ref_reads"]).append(rec)
    f.close()

starts = sorted(r["start"] for r in out["alt_reads"])
out["summary"] = {
    "tumor_alt_reads": len(out["alt_reads"]),
    "tumor_ref_reads": len(out["ref_reads"]),
    "alt_nonzero_nonsite_mismatches": sum(1 for r in out["alt_reads"] if r["window_mismatches_nonsite"]),
    "ref_nonzero_nonsite_mismatches": sum(1 for r in out["ref_reads"] if r["window_mismatches_nonsite"]),
    "md_del_events_in_window": dict(indel_events),
    "alt_fragment_starts": starts,
    "alt_distinct_starts": len(set(starts)),
    "histogram_sample_isalt_mmcount": {f"{s} alt={a}": {str(k): v for (ss, a2, k), v in hist.items() if ss == s and a2 == a}
                                       for s, a in {("tumor", True), ("tumor", False), ("normal", False)}},
    "alt_nm_max": max((r["nm"] for r in out["alt_reads"]), default=None),
    "ref_nm_hist": collections.Counter(r["nm"] for r in out["ref_reads"]),
}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0004/evidence.json") as fh:
    doc = json.load(fh)
doc["custom_probe"] = out
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0004/evidence.json", "w") as fh:
    json.dump(doc, fh, indent=2)
print(json.dumps({k: v for k, v in out["summary"].items() if k != "alt_fragment_starts"}, indent=2))
print("alt fragment starts:", starts)