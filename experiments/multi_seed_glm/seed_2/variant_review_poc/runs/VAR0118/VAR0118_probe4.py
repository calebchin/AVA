"""Probe4: haplotype of every read showing C at chr7:77064406 (offset -7, ref T),
in tumor and normal; plus full MD mismatch lists for alt reads and for the
T>C-without-center-A reads. Decides whether alt reads are a misalignment lineage.
"""
import sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 77064412          # 0-based center (1-based 77064413)
M7 = POS0 - 7            # 0-based 77064405
WIN = 80

def md_mismatches(aln):
    """(refpos0based, refbase, read_base_stored, bq) for MD mismatches."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    if md is None:
        return None
    import re
    out = []
    qual = aln.query_qualities
    r2q = {r: q for q, r in aln.get_aligned_pairs(matches_only=True)}
    ref0 = aln.reference_start
    i = 0
    for m in re.finditer(r"(\d+)|([ACGTN])", md):
        if m.group(1):
            i += int(m.group(1)); continue
        r0 = ref0 + i
        q = r2q.get(r0)
        out.append((r0, m.group(2),
                    (aln.query_sequence[q].upper() if q is not None else "IND"),
                    (int(qual[q]) if (q is not None and qual is not None) else None)))
        i += 1
    return out

def scan(sample_bam, label):
    seen = {}
    for col in sample_bam.pileup("chr7", POS0, POS0 + 1, stepper="nofilter",
                                 max_depth=1_000_000, min_base_quality=0, truncate=True):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            ci = pr.query_position
            if ci is None:
                continue
            r2q = {r: q for q, r in aln.get_aligned_pairs(matches_only=True)}
            q7 = r2q.get(M7)
            b7 = aln.query_sequence[q7].upper() if (q7 is not None and aln.query_sequence) else "."
            seen[aln.query_name + ("|dup" if aln.is_duplicate else "") + str(id(aln))] = dict(
                name=aln.query_name, center=aln.query_sequence[ci].upper(), b7=b7,
                rev=aln.is_reverse, mq=int(aln.mapping_quality),
                start=int(aln.reference_start), tlen=int(aln.templates if False else aln.template_length),
                mism=md_mismatches(aln), nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                cigar=aln.cigarstring, readlen=aln.query_length)
    # dedupe properly by identity of content
    agg = collections.defaultdict(list)
    for e in seen.values():
        key = (e["name"], e["rev"], e["start"])
        agg[key].append(e)
    print(f"\n===== {label} =====")
    tc = [e for e in seen.values() if e["b7"] == "C"]
    print(f"reads at center site: {len(seen)}; with C at offset-7: {len(tc)}")
    print(f"  of those, center==A: {sum(1 for e in tc if e['center']=='A')}, "
          f"center==G: {sum(1 for e in tc if e['center']=='G')}")
    print(f"  strand of T>C reads: fwd={sum(1 for e in tc if not e['rev'])} rev={sum(1 for e in tc if e['rev'])}")
    print(f"  MQ of T>C reads: {sorted(e['mq'] for e in tc)}")
    # haplotype: other mismatches on T>C reads
    print("T>C reads (other mismatches within read):")
    for e in sorted(tc, key=lambda x: x["start"]):
        others = [f"{o[0]-POS0:+d}{o[2]}>" + ("REF"+o[1]) for o in (e["mism"] or []) if o[0] != M7]
        mm_offsets = [o[0] - POS0 for o in (e["mism"] or [])]
        print(f"   start={e['start']} rev={e['rev']} mq={e['mq']} len={e['readlen']} tlen={e['tlen']} "
              f"center={e['center']} mm@{mm_offsets} others={others}")
    return {"n": len(seen), "tc": tc}
bt = bam_access.open_tumor()
t = scan(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
n = scan(bn, "NORMAL")
bn.close()
# Are -7-C reads' -7 C on the same read orientation... and: which other offsets recur
for lab, d in (("TUMOR", t), ("NORMAL", n)):
    cnt = collections.Counter()
    for e in d["tc"]:
        for o in (e["mism"] or []):
            if o[0] != M7 and o[0] != POS0:
                cnt[f"{o[0]-POS0:+d} {o[1]}(ref)->{o[2]}(read)"] += 1
    print(lab, "co-mismatch offsets on T>C reads:", dict(cnt.most_common(15)))
# MQ distribution of ref reads with T at -7 (matched controls)
print("DONE probe4")