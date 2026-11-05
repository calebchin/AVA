"""VAR0295 custom read-level checks (agent-modified supplement to extractor).

Checks:
  A. Fragment-level support: do both mates of the same fragment support ALT?
  B. Local mismatch profile +/-30bp around the locus for ALT vs REF reads
     (mismatch burden at the variant vs diffuse misalignment signal).
  C. ALT evidence in NORMAL with no BQ/MQ filtering.
  D. ALT base offset within read (0-based).
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr11", 58886270 - 1  # 0-based
REF, ALT = "T", "C"
W = 60

def calls_at(bam):
    """{qname: [(base, bq, offset), ...]} one entry per mate covering the site."""
    out = collections.defaultdict(list)
    for pc in bam.pileup(CHROM, POS0, POS0 + 1, stepper="all", min_baseq=0, min_mq=0):
        if pc.reference_pos != POS0:
            continue
        for pr in pc.pileups:
            q = pr.alignment
            if pr.is_refskip or pr.is_del:
                out[q.query_name].append(None)
            else:
                p = pr.query_position
                out[q.query_name].append((q.query_sequence[p], q.query_qualities[p], p))
    return out

def fragkey(qname):
    return qname  # mates share the qname; use qname as fragment id

def md_mismatch_offsets(read, center_ref_pos):
    """Offsets (relative to center_ref_pos, 0-based ref) of mismatches from MD tag.

    Returns dict offset->1, excluding deletions and excluding the variant position.
    """
    try:
        md = read.get_tag("MD")
    except KeyError:
        return None
    import re
    offs = {}
    refpos = read.reference_start
    idx = 0
    for m in re.finditer(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])", md):
        num, dele, mm = m.group(1), m.group(2), m.group(3)
        if num:
            refpos += int(num)
        elif dele:
            for j, b in enumerate(dele[1:]):
                o = (refpos + j) - center_ref_pos
                if -W <= o <= W:
                    offs[o] = 1  # deletion
            refpos += len(dele) - 1
        else:
            o = refpos - center_ref_pos
            if -W <= o <= W:
                offs[o] = 1
            refpos += 1
    return offs

def mismatch_profile(bam, qnames):
    """Mismatches (incl. deletions) per offset from variant, excluding offset 0."""
    prof, used = collections.Counter(), 0
    for read in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if read.query_name not in qnames or read.is_unmapped:
            continue
        offs = md_mismatch_offsets(read, POS0)
        if offs is None:
            continue
        used += 1
        # require read BQ>=15 at mismatched offset where possible
        for o in offs:
            if o == 0:
                continue
            # map ref offset -> read offset
            r_off = None
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                if rpos == POS0 + o:
                    r_off = qpos
                    break
            if r_off is not None:
                bq = read.query_qualities[r_off] if read.query_qualities else 40
                if bq < 15:
                    continue
            prof[o] += 1
    return prof, used

report = {"pos": [CHROM, POS0 + 1]}

# ---------- TUMOR ----------
tb = open_tumor()
t = calls_at(tb)
frag_alt, frag_ref, frag_other = {}, {}, {}
for qname, calls in t.items():
    call = [c for c in calls if c is not None]
    if not call:
        continue
    f = qname
    tgt = frag_alt if all(c[0] == ALT for c in call) else \
          (frag_ref if all(c[0] == REF for c in call) else frag_other)
    tgt.setdefault(f, []).append((None, call, None))

alt_fragments = len(frag_alt)
both_mates_alt = 0
both_mates_mixed = 0
single_mate = 0
for f, v in frag_alt.items():
    if len(v) >= 2:
        if all(c[1] == ALT for c in v):
            both_mates_alt += 1
        else:
            both_mates_mixed += 1
    else:
        single_mate += 1

report["tumor_fragments"] = {
    "fragments_with_alt": alt_fragments,
    "alt_fragments_both_mates_alt": both_mates_alt,
    "alt_fragments_both_mates_mixed": both_mates_mixed,
    "alt_fragments_one_mate_only": single_mate,
    "fragments_ref_only": len([f for f in frag_ref if f not in frag_alt and f not in frag_other]),
    "fragments_other": len([f for f in frag_other if f not in frag_alt]),
    "total_fragments": len(set(frag_alt) | set(frag_ref) | set(frag_other)),
}

alt_qnames = {c[0] for v in frag_alt.values() for c in v}
ref_qnames = set()
for qn, calls in t.items():
    call = [x for x in calls if x]
    if call and call[0][0] == REF:
        ref_qnames.add(qn)

prof_alt, used_a = mismatch_profile(tb, alt_qnames)
prof_ref, used_r = mismatch_profile(tb, ref_qnames)
report["tumor_mismatch_alt_reads_n"] = len(alt_qnames)
report["tumor_mismatch_alt_reads_with_md"] = used_a
report["tumor_mismatch_ref_reads_n"] = len(ref_qnames)
report["tumor_mismatch_ref_reads_with_md"] = used_r
report["tumor_mismatch_by_offset_alt_reads"] = {str(k): v for k, v in sorted(prof_alt.items())}
report["tumor_mismatch_by_offset_ref_reads"] = {str(k): v for k, v in sorted(prof_ref.items())}
report["tumor_mismatch_alt_total_excl_variant"] = sum(prof_alt.values())
report["tumor_mismatch_ref_total"] = sum(prof_ref.values())

# ALT offset within read (0-based) + context bases at pos-1 and pos+1 from ref seq via reads
offs = sorted(c[2] for v in frag_alt.values() for entry in v for c in entry[1])
report["alt_read_offsets_0based"] = offs
report["alt_read_lengths"] = sorted({q.query_length for q in tb.fetch(CHROM, POS0 - 5, POS0 + 5)
                                     if q.query_name in alt_qnames})

# ---------- NORMAL (unfiltered) ----------
nb = open_normal()
nc = collections.defaultdict(list)
nalts = []
for pc in nb.pileup(CHROM, POS0, POS0 + 1, stepper="all", min_baseq=0, min_mq=0):
    if pc.reference_pos != POS0:
        continue
    for pr in pc.pileups:
        q = pr.alignment
        if pr.is_del or pr.is_refskip:
            nc["del/skip"].append(q.query_name)
            continue
        p = pr.query_position
        b = q.query_sequence[p]
        bq = q.query_qualities[p]
        nc[b].append(q.query_name)
        if b == ALT:
            nalts.append({"qname": q.name, "bq": bq, "offset": p, "mapq": q.mapping_quality})
report["normal_counts_unfiltered"] = {k: len(v) for k, v in nc.items()}
report["normal_alt_reads_any_bq"] = nalts

print(json.dumps(report, indent=2, default=str))