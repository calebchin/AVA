"""VAR0314 custom probe: local context, normal-read mismatch burden, fragment-level
consistency, per-position mismatch profile in a +-30 window, and the non-alt read."""
import sys, os, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr5", 99029328, "C", "A"  # 1-based
POS0 = POS - 1

def reads_at(af, win=60):
    return list(af.fetch(CHROM, POS0 - win, POS0 + win))

def base_at(read, pos0):
    """reference-aligned base at given 1-based? pos is 0-based ref coord."""
    if read.reference_start is None or read.is_unmapped:
        return None
    if pos0 < read.reference_start or pos0 >= read.reference_end:
        return None
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            return read.query_sequence[qpos], read.query_qualities[qpos]
    return None

def ref_consensus(reads):
    """infer reference base at POS0 from reads (use normal)."""
    cnt = collections.Counter()
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail:
            continue
        b = base_at(r, POS0)
        if b:
            cnt[b[0]] += 1
    return cnt

def mismatch_profile(reads, name):
    """per-position mismatch counts relative to sample-local consensus, window +-30."""
    # build consensus per position
    cnt = collections.defaultdict(collections.Counter)
    used = [r for r in reads if not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail)]
    for r in used:
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if POS0 - 31 <= rpos <= POS0 + 31:
                cnt[rpos][r.query_sequence[qpos]] += 1
    cons = {p: c.most_common(1)[0][0] for p, c in cnt.items()} if cnt else {}
    perpos = collections.Counter()
    for r in used:
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos in cons and r.query_sequence[qpos] != cons[rpos]:
                perpos[rpos - POS0] += 1
    return cons.get(POS0, "?"), dict(sorted(perpos.items()))

def nm_of(read):
    for t in (read.get_tag("NM") if read.has_tag("NM") else None,):
        return t
    return None

tumor = open_tumor(); normal = open_normal()
out = {}
for name, af in (("tumor", tumor), ("normal", normal)):
    rs = reads_at(af)
    cons, perpos = mismatch_profile(rs, name)
    cnt = ref_consensus(rs)
    nms = [nm_of(r) for r in rs if not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped)]
    out[name + "_consensus_at_pos"] = cons
    out[name + "_base_counts_at_pos"] = dict(cnt)
    out[name + "_nm_hist"] = dict(collections.Counter(nms))
    out[name + "_perpos_mismatch_win31"] = perpos

# fragment-level check on tumor: mates sharing qname -> do both carry alt at pos?
frag = collections.defaultdict(list)
for r in reads_at(open_tumor(), win=200):
    b = base_at(r, POS0)
    if b is not None:
        frag[r.query_name].append((b[0], b[1], r.is_read1, r.is_proper_pair, r.mapping_quality))
both_alt = both_ref = discord = one_mate = 0
for qn, obs in frag.items():
    bases = set(o[0] for o in obs)
    if len(obs) >= 2:
        if bases == {ALT}: both_alt += 1
        elif bases == {REF}: both_ref += 1
        else: discord += 1
    else:
        one_mate += 1
out["tumor_fragments"] = {"both_mates_alt": both_alt, "both_mates_ref": both_ref,
                          "mates_disagree": discord, "single_mate_observed": one_mate,
                          "total_qnames": len(frag)}

# the non-alt tumor read(s)
odd = []
for r in reads_at(open_tumor(), win=0):
    b = base_at(r, POS0)
    if b is None or b[0] != ALT:
        odd.append({"qname": r.query_name, "base": b[0] if b else None,
                    "bq": b[1] if b else None, "mapq": r.mapping_quality,
                    "dup": r.is_duplicate, "sec": r.is_secondary,
                    "supp": r.is_supplementary, "nm": nm_of(r), "strand": "+" if not r.is_reverse else "-",
                    "cigar": r.cigarstring})
out["tumor_non_alt_reads"] = odd

# reference context +-10 inferred from normal reads
ctx = collections.defaultdict(collections.Counter)
for r in reads_at(open_normal(), win=10):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if POS0 - 10 <= rpos <= POS0 + 10:
            ctx[rpos - POS0][r.query_sequence[qpos]] += 1
out["ref_context_minus10_plus10"] = "".join(ctx[d].most_common(1)[0][0] for d in sorted(ctx))

print(json.dumps(out, indent=1))