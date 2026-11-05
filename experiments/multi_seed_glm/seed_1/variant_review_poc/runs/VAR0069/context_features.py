# VAR0069 custom context features (written by adjudicator; scratch analysis only)
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr7", 12010615
POS0 = POS1 - 1
WIN = 60  # +/- window for local mismatch context

def local_profile(bam, sample):
    bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False, stepper="nofilter",
               max_depth=10000)
    out = {"sample": sample, "alt_reads": [], "depth": None,
           "mismatch_profile_all": [], "nearby_nonref": {}}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=10000):
        rp = col.reference_pos
        if rp == POS0:
            out["depth"] = col.nsegments
        # count non-ref bases across the window (need ref sequence? count bases != consensus)
        pass
    # second pass: find reads supporting A at POS0, dump their full mismatch list and mate info
    for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.mapping_quality < 1:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        is_alt = False
        other_mm = []
        for qpos, refpos in r.get_aligned_pairs(matches_only=True):
            if refpos is None or qpos is None:
                continue
            if refpos == POS0:
                if seq[qpos] == "A":
                    is_alt = True
                else:
                    pass
            elif seq[qpos] != refpos:  # crude: assume read==ref elsewhere (approximation)
                other_mm.append((refpos + 1, seq[qpos], qual[qpos], qpos))
        # note: crude mismatch vs 'read==ref' assumption is wrong; instead compare mismatch
        # positions by checking the read's NM-adjacent info differently below.
        if is_alt:
            qpos0 = [q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == POS0][0]
            out["alt_reads"].append({
                "name": r.query_name, "flag": r.flag, "strand": "-" if r.is_reverse else "+",
                "start": r.reference_start + 1, "end": r.reference_end,
                "mapq": r.mapping_quality,
                "bq_at_alt": qual[qpos0] if qual else None,
                "alt_qpos_from_read_start": qpos0,
                "read_len": r.infer_read_length(),
                "mate_chr": r.next_reference_name, "mate_start": r.next_reference_start + 1,
                "is_proper": r.is_proper_pair, "is_dup": r.is_duplicate,
                "cigar": r.cigarstring,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            })
    return out

def consensus_mm(bam, sample):
    """For each read supporting ALT at POS0, count mismatches of the read against the
    local CONSENSUS (built from the pileup at that sample) within a +/- 60bp window.
    This detects error bursts / misalignment on the alt read without external refs."""
    # build local consensus
    cols = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=10000):
        counts = {}
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip or pr.alignment is None:
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            counts[b] = counts.get(b, 0) + 1
        cols[col.reference_pos] = max(counts, key=counts.get) if counts else None
    res = []
    for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        pairs = dict((rp, q) for q, rp in r.get_aligned_pairs(matches_only=True)
                     if rp is not None and q is not None)
        if POS0 not in pairs:
            continue
        if r.query_sequence[pairs[POS0]] != "A":
            continue
        mm = []
        for refpos, qpos in pairs.items():
            c = cols.get(refpos)
            if c and r.query_sequence[qpos] != c:
                mm.append({"refpos": refpos + 1, "alt_at_site": refpos == POS0,
                           "base": r.query_sequence[qpos],
                           "bq": (r.query_qualities[qpos] if r.query_qualities else None),
                           "dist_from_alt_bp": refpos - POS0,
                           "qpos_from_start": qpos, "qpos_from_end": r.infer_read_length() - 1 - qpos})
        res.append({"name": r.query_name, "strand": "-" if r.is_reverse else "+",
                    "start": r.reference_start + 1, "mapq": r.mapping_quality,
                    "dup": r.is_duplicate, "n_mm_vs_consensus": len(mm),
                    "mm": mm, "read_len": r.infer_read_length()})
    return {"sample": sample, "alt_reads_consensus_mm": res}

out = {}
bt, bn = bam_access.open_tumor(), bam_access.open_normal()
for name, b in [("tumor", bt), ("normal", bn)]:
    out[name] = {
        "basic": local_profile(b, name),
        "consensus_mm": consensus_mm(b, name),
    }
    out[name]["basic"].pop("sample", None)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0069/context_features.json", "w") as f:
    json.dump(out, f, indent=2)

# compact human summary
for name in ("tumor", "normal"):
    d = out[name]
    print(f"== {name} ==")
    for ar in d["basic"]["alt_reads"]:
        print("  alt-read:", ar)
    for ar in d["consensus_mm"]["alt_reads_consensus_mm"]:
        print(f"  {ar['name']} {ar['strand']} start={ar['start']} mapq={ar['mapq']} dup={ar['dup']} "
              f"len={ar['read_len']} n_mm_vs_consensus={ar['n_mm_vs_consensus']}")
        for m in ar["mm"]:
            print(f"     mm @ref{m['refpos']} dist_from_alt={m['dist_from_alt_bp']} base={m['base']} "
                  f"BQ={m['bq']} qpos_start={m['qpos_from_start']} qpos_end={m['qpos_from_end']}")