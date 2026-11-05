import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr4", 8147215, "A", "C"
pos0 = POS - 1
W = 75

report = {"variant_id": "VAR0012", "locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT, "window": W}


def fetch_reads(bam):
    # capture aligned pairs + tags in memory from ONE ranged fetch (max robustness over http)
    recs = []
    for r in bam.fetch(CHROM, pos0 - W, pos0 + W + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        recs.append((r.query_sequence, tuple(r.query_qualities or ()), tuple(r.get_aligned_pairs()),
                     r.get_tag("NM") if r.has_tag("NM") else None, r.is_duplicate))
    return recs


def profile(recs, label):
    out = {"sample": label, "reads_in_window": len(recs)}
    nm_ref, nm_alt, other_mm = [], [], collections.Counter()
    base_counts_site = collections.Counter()
    dup_at_site = 0
    for seq, quals, pairs, nm, is_dup in recs:
        off = next((qp for qp, rp in pairs if rp == pos0), None)
        if off is None or off >= len(seq):
            continue
        base = seq[off]
        base_counts_site[base] += 1
        if is_dup:
            dup_at_site += 1
        if base == REF:
            if nm is not None and not is_dup:
                nm_ref.append(nm)
        elif base == ALT:
            if nm is not None and not is_dup:
                nm_alt.append(nm)
            ref_seq_last = max(rp for qp, rp in pairs if rp is not None and qp is not None)
            # other mismatches (Q>=20) excluding variant site; cheap via pairs walk
            # need reference bases: get from aligned_pairs positions only; compare using reference
            # sequence unavailable here, so use read's reference span via mate-free approach:
            pass
        else:
            other_mm[f"site_other_base_{base}"] += 1
    # second pass for alt-read co-mismatches: rebuild reference of each read from its CIGAR is
    # not possible without reference fasta; instead flag alt reads that carry ANY other
    # mismatch by comparing to the pileup consensus at other positions (window consensus below).
    # window consensus: count bases per position
    per_pos = collections.defaultdict(collections.Counter)
    for seq, quals, pairs, nm, is_dup in recs:
        if is_dup:
            continue
        for qp, rp in pairs:
            if rp is None or qp is None or rp > pos0 + W or rp < pos0 - W:
                continue
            if qp < len(seq):
                q = quals[qp] if quals else 0
                if q >= 20:
                    per_pos[rp][seq[qp]] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in per_pos.items() if c}
    for seq, quals, pairs, nm, is_dup in recs:
        if is_dup:
            continue
        off = next((qp for qp, rp in pairs if rp == pos0), None)
        if off is None or off >= len(seq) or seq[off] != ALT:
            continue
        for qp, rp in pairs:
            if rp is None or qp is None or rp == pos0 or rp not in consensus:
                continue
            if qp < len(seq) and quals and qp < len(quals) and quals[qp] >= 20:
                if seq[qp] != consensus[rp]:
                    other_mm[f"{rp + 1}cons{consensus[rp]}>{seq[qp]}"] += 1

    def summarize(xs):
        if not xs:
            return None
        xs = sorted(xs)
        return {"n": len(xs), "mean": round(sum(xs) / len(xs), 2), "median": xs[len(xs) // 2],
                "min": xs[0], "max": xs[-1]}

    out["base_counts_site"] = dict(base_counts_site)
    out["duplicates_at_site"] = dup_at_site
    out["nm_ref_reads"] = summarize(nm_ref)
    out["nm_alt_reads"] = summarize(nm_alt)
    out["nm_hist_ref"] = {str(k): v for k, v in sorted(collections.Counter(nm_ref).items())}
    out["nm_hist_alt"] = {str(k): v for k, v in sorted(collections.Counter(nm_alt).items())}
    out["q20plus_other_mismatches_in_alt_reads_vs_window_consensus"] = dict(other_mm.most_common(15))
    out["consensus_depth_site"] = sum(per_pos[pos0].values())
    return out


for opener, label in ((open_tumor, "tumor"), (open_normal, "normal")):
    recs, got = None, False
    for attempt in range(5):
        bam = opener()
        try:
            recs = fetch_reads(bam)
            got = True
            break
        except Exception as e:
            print(f"{label} attempt {attempt} failed: {e}", file=sys.stderr)
            try:
                bam.close()
            except Exception:
                pass
    if not got:
        print(f"FAILED to fetch {label}")
        sys.exit(1)
    try:
        bam.close()
    except Exception:
        pass
    report[label] = profile(recs, label)

outp = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0012/extra_features.json"
with open(outp, "w") as f:
    json.dump(report, f, indent=2)
print(json.dumps(report, indent=2))