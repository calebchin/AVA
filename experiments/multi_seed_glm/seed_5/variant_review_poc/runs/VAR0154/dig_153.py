import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 53260314, "C", "T"  # 1-based

def ref_read_mismatch_baseline(bam, label):
    """NM and per-read mismatch census for ALL reads overlapping the locus."""
    nms, mm_positions = collections.Counter(), collections.Counter()
    other = collections.Counter()
    for read in bam.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        nms[nm] += 1
        # mismatch positions relative to site
        for (qpos, rpos) in read.get_aligned_pairs(matches_only=True):
            if rpos == POS - 1:
                qb = read.query_sequence[qpos] if qpos is not None else "?"
                other[qb] += 1
        # record every mismatch position for reads overlapping site
        seq, qual = read.query_sequence, read.query_qualities
        for (qpos, rpos) in read.get_aligned_pairs(matches_only=True):
            if qpos is None or rpos is None:
                continue
            if rpos == POS - 1:
                continue
        # cheaper: use aligned dict of ref->query mismatches
    print(label, "NM distribution over all reads:", dict(sorted(nms.items(), key=lambda x: (x[0] is None, x[0]))))
    print(label, "base observed at site across all reads:", dict(other))

def detail_alt_reads(bam, label):
    print("====", label, "=== alt-read detail ===")
    for read in bam.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        a = read.get_aligned_pairs(matches_only=True)
        site_qpos = dict((rpos, qpos) for (qpos, rpos) in a).get(POS - 1)
        if site_qpos is None:
            continue
        obs = read.query_sequence[site_qpos]
        if obs != ALT:
            continue
        seq, quals = read.query_sequence, read.query_qualities
        # all mismatch positions in this read, relative to read start and their distance to site
        mism = []
        for (qpos, rpos) in a:
            if qpos is None or rpos is None or rpos == POS - 1:
                continue
            # ref base unknown w/o fasta; use MD tag instead
        md = read.get_tag("MD") if read.has_tag("MD") else None
        mismatches = []
        if md:
            # parse MD: walk ref
            refpos = read.reference_start
            i = 0; num = ""
            delpos = []
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    num += c; i += 1; continue
                if c in "ACGTN":
                    if num:
                        refpos += int(num); num = ""
                    # substitution (or deletion start handled by '^')
                    mismatches.append(refpos)
                    refpos += 1; i += 1; continue
                if c == "^":
                    j = i + 1; d = ""
                    while j < len(md) and md[j] in "ACGTN":
                        d += md[j]; j += 1
                    refpos += len(d)
                    i = j; continue
                i += 1
        q30 = quals[site_qpos] if site_qpos < len(quals) else None
        is_r1 = read.is_read1; is_r2 = read.is_read2
        print(json.dumps({
            "qname": read.query_name, "flag": read.flag, "read1": is_r1, "read2": is_r2,
            "start": read.reference_start + 1, "end": read.reference_end,
            "strand": "-" if read.is_reverse else "+",
            "mapq": read.mapping_quality, "site_bq": q30, "obs": obs, "NM": read.get_tag("NM") if read.has_tag("NM") else None,
            "MD": md, "mismatch_positions": mismatches,
            "site_readpos": site_qpos + 1, "readlen": read.query_length,
            "mate_start": (read.next_reference_start + 1) if read.next_reference_start >= 0 else None,
            "insert_size": read.template_length,
            "dup": read.is_duplicate, "prox_perfect": read.is_proper_pair,
        }))

def neighbor_context(bam, label, window=60):
    """Read-base census and other-variant signal in +/-60bp around the locus."""
    print("====", label, "neighbor context ====")
    for p in range(POS - window, POS + window):
        cnt = collections.Counter()
        for read in bam.fetch(CHROM, p - 1, p):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            for (qpos, rpos) in read.get_aligned_pairs(matches_only=True):
                if rpos == p - 1:
                    cnt[read.query_sequence[qpos]] += 1
                    break
        tot = sum(cnt.values())
        if tot == 0:
            continue
        top, n = cnt.most_common(1)[0]
        if len(cnt) > 1:
            minor = {b: c for b, c in cnt.items() if b != top}
            print(f"  pos {p}: n={tot} {dict(cnt)}")

t = open_tumor(); n = open_normal()
ref_read_mismatch_baseline(t, "TUMOR")
ref_read_mismatch_baseline(n, "NORMAL")
detail_alt_reads(t, "TUMOR")
neighbor_context(t, "TUMOR")
neighbor_context(n, "NORMAL")