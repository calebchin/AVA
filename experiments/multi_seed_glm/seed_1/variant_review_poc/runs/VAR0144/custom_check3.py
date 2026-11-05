"""Check for recurrent mismatch hotspots within +/-60bp of VAR0144 in tumor/normal."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr8", 112776482
POS0 = POS - 1
REF = "G"

def refseq(bam, start, end):
    return bam.fetch(CHROM, start, end).reference_sequence  # not used; pysam: bam.get_reference_sequence? fallback below

for bam, name in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    mism = collections.Counter()
    depth = collections.Counter()
    for r in bam.fetch(CHROM, POS0 - 70, POS0 + 71):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        for i, rp in enumerate(r.get_reference_positions()):
            if rp is None:
                continue
            depth[rp - POS0] += 1
    mismatch_counts = collections.Counter()
    for r in bam.fetch(CHROM, POS0 - 70, POS0 + 71):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        md = r.get_tag("MD") if r.has_tag("MD") else None
        # decode MD to reference offsets of mismatches
        if md is None:
            continue
        import re
        i = 0
        # MD can contain deletions (^N); track ref cursor
        num = re.findall(r"(\d+|\^[A-Z]+|[A-Z])", md)
        rp = r.reference_start
        read_cursor = 0
        for tok in num:
            if tok.startswith("^"):
                rp += len(tok) - 1
                continue
            if tok.isdigit():
                rp += int(tok)
                read_cursor += int(tok)
            else:
                # single-base mismatch at current ref pos
                if abs(rp - POS0) <= 60:
                    mismatch_counts[(rp - POS0, tok.upper())] += 1
                rp += 1
                read_cursor += 1
    print(name, "depth at offsets -60..60 (sample):", {o: depth[o] for o in (-1, 0, 1, 60, -60)})
    print(name, "mismatch (offset, read base) counts near locus:", dict(mismatch_counts))