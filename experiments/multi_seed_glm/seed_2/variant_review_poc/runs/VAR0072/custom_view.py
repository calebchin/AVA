"""Custom per-read view for VAR0072 (chr7:6135306 C>T), corrected.

Uses MD tag for mismatch positions (remote BAM: no reference fasta available).
Ref pysam positions are 0-based here (verified).
"""
import sys, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS0 = 6135305  # 0-based
REF, ALT = "C", "T"

def md_mismatch_positions(md, ref_start):
    """Return list of (refpos0, refbase) mismatches from an MD string."""
    out, pos, i = [], 0, 0
    while i < len(md):
        m = re.match(r"\d+", md[i:])
        if m:
            pos += int(m.group(0)); i += m.end(); continue
        c = md[i]
        if c in "ACGTN":
            out.append((ref_start + pos, c)); pos += 1; i += 1
        elif c == "^":
            j = md.index(chr(36) if chr(36) in md[i+1:] else len(md)) if False else None
            k = i + 1
            while k < len(md) and md[k] in "ACGTN":
                k += 1
            pos += k - i - 1; i = k
        else:
            i += 1
    return out

def report(bam, label):
    print("=" * 20, label, "=" * 20)
    n_alt = n_ref = 0
    alt_summ = []
    for r in bam.fetch("chr7", POS0 - 60, POS0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        qpos = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        base = seq[qpos]
        if base == ALT:
            n_alt += 1
            rl = r.query_alignment_end - r.query_alignment_start
            mism = md_mismatch_positions(r.get_tag("MD"), r.reference_start) if r.has_tag("MD") else []
            mm_before = sum(1 for p, _ in mism if p <= POS0)
            mm_after = sum(1 for p, _ in mism if p > POS0)
            mm_total = len(mism)
            indels = [c for c in r.cigarstring.replace("M", " ").replace("=", " ").replace("X", " ").split() if c[-1] in "ID"]
            print(f"ALT {r.query_name}: start={r.reference_start+1} cig={r.cigarstring} strand={'+' if not r.is_reverse else '-'} "
                  f"mapq={r.mapping_quality} qpos={qpos} leftEnd={qpos} rightEnd={rl-qpos} BQ={qual[qpos]} "
                  f"NM={r.get_tag('NM') if r.has_tag('NM') else '?'} mm={mm_total}(L{mm_before}/R{mm_after}) "
                  f"MDmismatch_refpos={[p+1 for p,_ in mism]} indelCigars={indels}")
        elif base == REF:
            n_ref += 1
    print(f"[{label}] primary overlapping: ref={n_ref} alt={n_alt}")

    # also print 25bp reference context around locus from ref-matching reads
    context = []
    for r in bam.fetch("chr7", POS0 - 20, POS0 + 20):
        if r.is_reverse or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs(matches_only=True))
        frag = ""
        for p in range(POS0 - 20, POS0 + 21):
            frag += r.query_sequence[pairs[p]] if p in pairs else "-"
        context.append(f"  {r.reference_start+1}: {frag}")
        if len(context) == 3:
            break
    print("Forward-strand reference consensus fragments (-20..+20 around locus, locus at col 21):")
    print("\n".join(context))

report(open_tumor(), "TUMOR")
report(open_normal(), "NORMAL")