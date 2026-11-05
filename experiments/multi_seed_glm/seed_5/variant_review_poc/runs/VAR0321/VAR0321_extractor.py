"""VAR0321 extended extractor.

Copy of the shared extractor's idea, extended with features I need to judge
a near-100%-VAF candidate:
  * +/-15bp window pileup of tumor & normal (neighbor mismatch clusters,
    indels in reads, ref-base identity of non-alt reads)
  * read-pair concordance at the locus (do both mates of an overlapping
    pair agree on the alt base?)
  * sequence context +/-5 bp (for homopolymer/repetitive artifact checks)
  * proximal CIGAR events (indels within 10bp) on reads at the site
Run with -I and the scripts dir on sys.path for bam_access.
"""
import sys, os, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS0, REF, ALT = "chr7", 10735797 - 1, "A", "T"
WIN = 15

out = {}

def window_profile(bam, label):
    pile = {rel: collections.Counter() for rel in range(-WIN, WIN + 1)}
    indels_near = []        # (read_start, rel, indel_len) indel within 10bp of site
    site_reads = []         # info dicts for reads covering POS0
    pair_frac = collections.Counter()
    for read in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        n_near = 0
        for qpos, pos in read.get_aligned_pairs(matches_only=True):
            if pos is None or qpos is None:
                continue
            rel = pos - POS0
            if -WIN <= rel <= WIN:
                pile[rel][seq[qpos]] += 1
        # proximal indels from CIGAR
        ref_pos = read.reference_start
        for op, ln in read.cigartuples or []:
            if op in (2, 3) and abs(ref_pos - POS0) <= 10:
                indels_near.append((read.reference_start, ref_pos - POS0, op, ln))
            if op not in (1, 2, 3):
                ref_pos += ln
        # site-level info
        if read.reference_start <= POS0 < read.reference_end:
            off = POS0 - read.reference_start
            base = seq[off] if off < len(seq) else None
            bq = int(qual[off]) if qual is not None and off < len(qual) else None
            site_reads.append({
                "qname": read.query_name, "strand": "+" if not read.is_reverse else "-",
                "start": read.reference_start, "end": read.reference_end,
                "base": base, "bq": bq, "mapq": read.mapping_quality,
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "is_dup": bool(read.is_duplicate), "mate_rev": read.mate_is_reverse,
                "proper": bool(read.is_proper_pair),
            })
    # pair concordance: mates of the same fragment covering the site
    by_frag = collections.defaultdict(list)
    for r in site_reads:
        by_frag[(r["qname"], r["strand"] == "+")].append(r)
    frag_groups = collections.defaultdict(list)
    for r in site_reads:
        frag_groups[r["qname"]].append(r)
    n_frag = len(frag_groups)
    both_cover_agree = both_cover_disagree = 0
    for qn, rs in frag_groups.items():
        bases = set(r["base"] for r in rs)
        if len(rs) > 1:
            if bases == {ALT}:
                both_cover_agree += 1
            elif len(bases) > 1:
                both_cover_disagree += 1
    profile = []
    for rel in range(-WIN, WIN + 1):
        c = pile[rel]
        tot = sum(c.values())
        profile.append({
            "rel": rel, "abs": POS0 + 1 + rel, "n": tot,
            "A": c.get("A", 0), "C": c.get("C", 0), "G": c.get("G", 0), "T": c.get("T", 0),
        })
    out[label] = {
        "window": profile,
        "n_reads_site": len(site_reads),
        "n_distinct_frag_qnames": n_frag,
        "pairs_both_cover_agree_alt": both_cover_agree,
        "pairs_both_cover_disagree": both_cover_disagree,
        "non_alt_bases_seen": sorted(set(r["base"] for r in site_reads) - {ALT}),
        "indels_within_10bp": indels_near,
        "dup_reads_at_site": sum(1 for r in site_reads if r["is_dup"]),
    }

t, n = open_tumor(), open_normal()
window_profile(t, "tumor")
window_profile(n, "normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0321/extended_features.json", "w") as f:
    json.dump(out, f, indent=1)