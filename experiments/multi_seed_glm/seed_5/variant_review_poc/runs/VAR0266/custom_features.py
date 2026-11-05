#!/usr/bin/env python
"""Extra read-level features for VAR0266, derived from the shared bam_access helper.
Reads only the two alignment files. No labels, no annotations."""
import sys, os, json, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr2", 187136069
POS0 = POS1 - 1
REF, ALT, OTHERS = "A", "C", {"G", "T"}

def fetch(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            out.append(dict(name=aln.query_name, base=base, bq=bq,
                            mq=int(aln.mapping_quality), rev=aln.is_reverse,
                            start=int(aln.reference_start), qpos=qpos,
                            qlen=aln.query_length or len(aln.query_sequence),
                            mate_start=(None if aln.next_reference_start < 0 else int(aln.next_reference_start)),
                            mate_rev=aln.mate_is_reverse,
                            flag=aln.flag, nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None)))
    return out

report = {}
for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = fetch(bam)
    alt = [r for r in reads if r["base"] == ALT]
    ref = [r for r in reads if r["base"] == REF]
    oth = [r for r in reads if r["base"] in OTHERS]

    # Group fragments: same (start, orientation) counts as one fragment; an alt read pair
    # present twice at this position (overlapping mates) is double-counted by pileup.
    frags = {}
    for r in alt:
        frags.setdefault((r["name"]), []).append(r)

    # mate support: does the read's mate align over POS and show what base?
    # (mate base not directly readable, but if mate_start covers the locus region we know
    #  both ends of the fragment overlap; count fragments where both mates cover the locus)
    two_read_frags = 0
    for name, rs in frags.items():
        if len(rs) >= 2:
            two_read_frags += 1  # both mates of the fragment overlap the locus

    # ref-read mismatch baseline (how disruptive is the region generally?)
    ref_nm = [r["nm"] for r in ref if r["nm"] is not None]
    # local context: bases at +/- 3bp among alt reads vs ref reads (homopolymer/repetitive?)
    ctx = {}
    for off in range(-3, 4):
        p = POS0 + off
        bases = {"ref": [], "alt": []}
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or pr.query_position is None:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                tgt = "alt" if (off == 0 and b == ALT) else "ref"
                bases[tgt].append(b)
        def maj(lst):
            if not lst:
                return None
            return max(set(lst), key=lst.count)
        ctx[off] = {"ref_n": len(bases["ref"]), "ref_majority": maj(bases["ref"]),
                    "alt_n": len(bases["alt"]), "alt_majority": maj(bases["alt"])}

    report[sample] = dict(
        depth=len(reads), ref=len(ref), alt=len(alt), other=len(oth),
        alt_reads=[{k: r[k] for k in ("name", "bq", "mq", "rev", "start", "qpos", "qlen", "mate_rev", "nm")} for r in alt],
        alt_fragments=len(frags),
        alt_fragments_with_both_mates_at_locus=two_read_frags,
        unique_alt_starts=len({r["start"] for r in alt}),
        alt_bq_median=(st.median([r["bq"] for r in alt]) if alt else None),
        ref_nm_median=(st.median(ref_nm) if ref_nm else None),
        ref_nm_mean=(round(st.mean(ref_nm), 3) if ref_nm else None),
        ref_nm_max=(max(ref_nm) if ref_nm else None),
        ref_reads_with_nm_ge3=sum(1 for n in ref_nm if n >= 3),
        context=ctx,
    )
    bam.close()

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0266/custom_features.json"
with open(out_path, "w") as f:
    json.dump(dict(variant_id="VAR0266", locus=f"{CHROM}:{POS1}", features=report), f, indent=2)
print(json.dumps(report, indent=2, default=str))
print("saved:", out_path)