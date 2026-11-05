"""Extended pileup features for VAR0233 chr6:146009652 A>C.

Additions over the shared extractor:
 - NM histogram of REF reads vs ALT reads at the locus
 - reference-position offsets of every mismatch carried by ALT-supporting
   reads within +/-30bp (clustered neighbor mismatches -> misalignment artifact)
 - local consensus reference built from the tumor pileup for window comparison
 - base composition of all primary reads; detail on the 'other' base read
 - query-name overlap among alt reads (mate overlap / fragment stacking)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0233")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr6", 146009652, "A", "C"  # POS 1-based
ZPOS = POS - 1
WIN = 30


def window_consensus(f):
    cols = {}
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    for pc in f.pileup(CHROM, ZPOS - WIN, ZPOS + WIN + 1, truncate=True,
                       stepper="nofilter", min_base_quality=0):
        c = collections.Counter()
        for pr in pc.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            b = pr.alignment.query_sequence[pr.query_position].upper()
            if pr.alignment.is_reverse:
                b = comp[b]
            c[b] += 1
        if c:
            cols[pc.reference_pos] = c.most_common(1)[0][0]
    return cols


def local_reference(f):
    """Return the reference base string over the window from the reference itself."""
    lo, hi = ZPOS - WIN, ZPOS + WIN + 1
    try:
        seq = f.get_reference_sequence().upper()
        return seq[lo:hi]
    except Exception:
        return None


def analyze(name):
    f = open_tumor() if name == "tumor" else open_normal()
    refseq = local_reference(f)
    cons = window_consensus(f)
    out = {
        "base_counts": collections.Counter(),
        "other_reads": [],
        "ref_nm_hist": collections.Counter(),
        "alt_nm_hist": collections.Counter(),
        "alt_mismatch_offsets": collections.Counter(),
        "alt_read_names": [],
        "alt_ends_readpos": [],
        "win": [ZPOS - WIN + 1, ZPOS + WIN + 1],
    }
    for r in f.fetch(CHROM, ZPOS - WIN, ZPOS + WIN + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        aps = r.get_reference_positions(full_length=True)
        seq = r.query_sequence
        if aps is None or not aps:
            continue
        if not (aps[0] <= ZPOS < aps[-1] + 1):
            continue
        idx = aps.index(ZPOS)
        if idx is None or idx >= len(seq):
            continue
        base = seq[idx].upper()
        out["base_counts"][base] += 1
        if base == ALT:
            out["alt_nm_hist"][r.get_tag("NM")] += 1
            out["alt_read_names"].append(r.query_name)
            out["alt_ends_readpos"].append(min(idx, len(seq) - 1 - idx))
            for i, p in enumerate(aps):
                if p is None or not (ZPOS - WIN <= p <= ZPOS + WIN):
                    continue
                if i >= len(seq):
                    continue
                bq = r.query_qualities[i] if r.query_qualities is not None else 255
                if bq < 15:
                    continue
                b = seq[i].upper()
                refb = cons.get(p)
                if refb is None:
                    continue
                if r.is_reverse:
                    b = {"A": "T", "T": "A", "C": "G", "G": "C"}[b]
                if b != refb:
                    out["alt_mismatch_offsets"][p - ZPOS] += 1
        elif base == REF:
            out["ref_nm_hist"][r.get_tag("NM")] += 1
        else:
            out["other_reads"].append({
                "name": r.query_name, "base": base,
                "bq": r.query_qualities[idx] if r.query_qualities else None,
                "mapq": r.mapping_quality, "nm": r.get_tag("NM"),
                "strand": "-" if r.is_reverse else "+",
                "end_dist": min(idx, len(seq) - 1 - idx),
            })
    names = collections.Counter(out["alt_read_names"])
    out["alt_readname_dupes"] = {k: v for k, v in names.items() if v > 1}
    out["n_alt_reads"] = len(out["alt_read_names"])
    out["base_counts"] = dict(out["base_counts"])
    out["ref_nm_hist"] = dict(out["ref_nm_hist"])
    out["alt_nm_hist"] = dict(out["alt_nm_hist"])
    out["alt_mismatch_offsets"] = dict(out["alt_mismatch_offsets"])
    out.pop("alt_read_names")
    out["local_ref_window"] = refseq
    f.close()
    return out


def main():
    res = {n: analyze(n) for n in ("tumor", "normal")}
    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0233/extended_features.json"
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
    print("wrote", out)
    for n, d in res.items():
        print(n, {
            k: d[k] for k in ("base_counts", "ref_nm_hist", "alt_nm_hist",
                              "alt_readname_dupes", "n_alt_reads", "other_reads",
                              "alt_ends_readpos")
            if k in d
        }, "mismatch_offsets:", d["alt_mismatch_offsets"])


if __name__ == "__main__":
    main()