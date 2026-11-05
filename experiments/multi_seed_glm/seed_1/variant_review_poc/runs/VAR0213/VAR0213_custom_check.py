"""Custom per-read inspection of alt reads at chr14:31824554 C>T (VAR0213).

Adds, on top of the shared extractor:
  - full CIGAR / NM / MD detail for every read overlapping the locus in tumor+normal
  - mismatch positions (read vs reference via MD tag) for alt reads, to see whether
    mismatches cluster (local misalignment) or scatter (global noise)
  - pileup of alt counts in a +/-100bp neighborhood, to look for a neighboring
    variant/cluster that could seed a false call
  - alt read fragment IDs to check whether tumor alt reads are mate-pairs of each other
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr14", 31824554  # 1-based
P0 = POS - 1                   # 0-based

def mismatch_positions(read):
    """Positions (0-based in read coords) where read differs from ref, using MD tag."""
    out = []
    md = read.get_tag("MD") if read.has_tag("MD") else None
    if md is None:
        return out, None
    ipos = 0   # position in read sequence
    num = ""
    for ch in md:
        if ch.isdigit():
            num += ch
        else:
            n = int(num) if num else 0
            num = ""
            ipos += n
            if ch == "^":
                pass  # deletion symbol; bases follow, handled below
            elif ch.isalpha():
                out.append((ipos, ch))
                ipos += 1
    return out, read.get_tag("MD")

def describe(sample, f, label):
    print(f"===== {label} =====")
    alt_reads, ref_reads = [], []
    for r in f.fetch(CHROM, P0, P0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        qpos = None
        for rp, qp in r.get_aligned_pairs():
            if rp == P0 and qp is not None:
                qpos = qp
                break
        base = r.seq[qpos] if qpos is not None and qpos < len(r.seq) else "?"
        rec = dict(
            name=r.query_name, flag=r.flag, pos=r.reference_start + 1, cigar=r.cigarstring,
            mapq=r.mapping_quality, mq60=r.mapping_quality >= 60, strand="-" if r.is_reverse else "+",
            base=base, bq=r.query_qualities[qpos] if qpos is not None else None,
            nm=r.get_tag("NM") if r.has_tag("NM") else None,
            mate_pos=r.next_reference_start + 1 if r.next_reference_start > 0 else None,
            is_dup=r.is_duplicate, end_dist=min(qpos, r.query_length - 1 - qpos) if qpos is not None else None,
        )
        mm, md = mismatch_positions(r)
        rec["md"], rec["mms"], rec["nmm"] = md, mm, len(mm)
        (alt_reads if base == "T" else ref_reads).append(rec)
    print(f"alt reads: {len(alt_reads)}  ref reads: {len(ref_reads)}")
    for rec in alt_reads:
        print("ALT:", rec)
    return alt_reads, ref_reads

tumor_alt, tumor_ref = describe("tumor", bam_access.open_tumor(), "TUMOR chr14:31824554")
normal_alt, normal_ref = describe("normal", bam_access.open_normal(), "NORMAL chr14:31824554")

# Neighborhood alt-count profile +/-100bp, to see if alt-support clusters at a neighbor
print("\n===== neighborhood pileup (position: alt-base counts fwd/rev) =====")
for label, f in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    prof = {}
    for col in f.pileup(CHROM, P0 - 100, P0 + 100, truncate=False, stepper="nofilter"):
        pos1 = col.reference_pos + 1
        c = collections.Counter()
        for pr in col.pileups:
            r = pr.alignment
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            npos = pr.query_position
            if npos is None or npos >= r.query_length:
                continue
            b = r.seq[npos]
            if b not in ("C", "T", "A", "G"):
                continue
            key = "fwd" if not r.is_reverse else "rev"
            c[(b, key)] += 1
        # report any position where a non-C base has >=2 support (vs locus ref C)
        interesting = {f"{b}:{s}": n for (b, s), n in c.items() if b != "C" and n >= 2}
        tot = sum(c.values())
        if pos1 == POS or interesting:
            prof[pos1] = (tot, interesting)
    print(label, {p: v for p, v in sorted(prof.items())})