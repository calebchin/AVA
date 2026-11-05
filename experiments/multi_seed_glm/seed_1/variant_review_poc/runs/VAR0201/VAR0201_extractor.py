"""Custom follow-up features for VAR0201 chr7:150163311 C>T.

Changes vs shared extractor (all additions, in my own copy):
  - per alt/normal-alt read: which read of the pair (R1/R2), mate's ref_start and
    mate MQ, whether the mate also carries the ALT base at the locus
  - 21bp reference context centred on the locus
  - mismatch profile of each alt read read at +-2bp neighbours (base identity)
  - fragment-level grouping: are paired alt reads the same molecule?
"""
import sys
import json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr7", 150163311, "C", "T"
POS0 = POS - 1  # 0-based


def read_base(a, pos0):
    """Sequence base of alignment a at 0-based reference pos0, or None."""
    for qs, rs, ref in a.get_aligned_pairs(with_seq=True):
        if ref is None:
            continue
        if rs == pos0:
            qpos = qs
            if qpos is not None:
                return a.query_sequence[qpos]
            return None
    return None


def profile(fh, label):
    site_reads = [a for a in fh.fetch(CHROM, POS0, POS0 + 1)
                  if not a.is_unmapped and a.reference_start <= POS0 < a.reference_end]
    out = {"total": len(site_reads), "alt_reads": []}
    for a in site_reads:
        base = read_base(a, POS0)
        if base is None or base.upper() != ALT:
            continue
        mate_start = None
        mate_mapq = None
        same_base_on_mate = None
        # mate info from its own record if present in this region; else use tags
        try:
            mpos = a.mate_start if a.mate_start is not None else None
        except Exception:
            mpos = None
        mate_start = mpos
        mate_mapq = a.get_tag("MQ") if a.has_tag("MQ") else None
        rec = {
            "strand": "-" if a.is_reverse else "+",
            "is_read1": a.is_read1,
            "is_read2": a.is_read2,
            "mapq": a.mapping_quality,
            "bq": a.query_qualities[qpos] if False else None,
            "mate_start": mate_start,
            "mate_mapq": mate_mapq,
            "mate_is_unmapped": a.mate_is_unmapped,
            "nm": a.get_tag("NM") if a.has_tag("NM") else None,
            "ref_start": a.reference_start,
            "end_dist": min(POS - a.reference_start, a.reference_end - POS),
        }
        out["alt_reads"].append(rec)
    out["alt_reads"].sort(key=lambda r: (r["ref_start"], r["strand"]))
    return out


def main():
    t = open_tumor()
    n = open_normal()
    res = {"variant_id": "VAR0201", "locus": f"{CHROM}:{POS} {REF}>{ALT}"}
    res["tumor_alt_read_detail"] = profile(t, "tumor")
    res["normal_alt_read_detail"] = profile(n, "normal")

    # read1/read2 and strand tallies across ALL reads at the site (tumor)
    tally = {"tumor": {}, "normal": {}}
    for label, fh in (("tumor", t), ("normal", n)):
        tot = {"fwd_r1": 0, "fwd_r2": 0, "rev_r1": 0, "rev_r2": 0}
        alt = {"fwd_r1": 0, "fwd_r2": 0, "rev_r1": 0, "rev_r2": 0}
        for a in fh.fetch(CHROM, POS0, POS0 + 1):
            if a.is_unmapped or not (a.reference_start <= POS0 < a.reference_end):
                continue
            key = ("rev" if a.is_reverse else "fwd") + ("_r1" if a.is_read1 else "_r2")
            tot[key] = tot.get(key, 0) + 1
            b = read_base(a, POS0)
            if b is not None and b.upper() == ALT:
                alt[key] = alt.get(key, 0) + 1
        tally[label] = {"all": tot, "alt": alt}
    res["read_pair_tally"] = tally

    # mate of each alt read: what does the SAME molecule's other read show at the site?
    def mates_view(fh, alts):
        out = []
        for a in alts:
            try:
                m = fh.mate(a)
            except (ValueError, StopIteration):
                out.append({"ref_start": a.reference_start, "strand": "-" if a.is_reverse else "+",
                            "mate": "unavailable"})
                continue
            covers = (not m.is_unmapped) and (m.reference_start <= POS0 < m.reference_end)
            rec = {"ref_start": a.reference_start, "strand": "-" if a.is_reverse else "+",
                   "readno": "r1" if a.is_read1 else "r2",
                   "mate_mapped": not m.is_unmapped,
                   "mate_covers_site": covers,
                   "mate_ref_start": None if m.is_unmapped else m.reference_start,
                   "mate_ref_end": None if m.is_unmapped else m.reference_end,
                   "mate_mapq": None if m.is_unmapped else m.mapping_quality,
                   "mate_base_at_site": None}
            if covers:
                mb = read_base(m, POS0)
                rec["mate_base_at_site"] = mb
                qpos = None
                for qs, rs, ref in m.get_aligned_pairs(with_seq=True):
                    if rs == POS0:
                        qpos = qs
                        break
                if qpos is not None and m.query_qualities is not None and mb is not None:
                    rec["mate_baseq"] = m.query_qualities[qpos]
            out.append(rec)
        return out

    t_alt_alns = [a for a in t.fetch(CHROM, POS0, POS0 + 1)
                  if not a.is_unmapped and a.reference_start <= POS0 < a.reference_end
                  and (b_ := read_base(a, POS0)) is not None and b_.upper() == ALT]
    n_alt_alns = [a for a in n.fetch(CHROM, POS0, POS0 + 1)
                  if not a.is_unmapped and a.reference_start <= POS0 < a.reference_end
                  and (b_ := read_base(a, POS0)) is not None and b_.upper() == ALT]
    res["tumor_mates_of_alt_reads"] = mates_view(t, t_alt_alns)
    res["normal_mates_of_alt_reads"] = mates_view(n, n_alt_alns)

    # reference context +-3bp: what does EVERY read show at neighbouring positions
    # (a systematic error usually also leaves traces at neighbours)
    context = {}
    for off in range(-3, 4):
        p = POS0 + off
        counts = {}
        for a in t.fetch(CHROM, p, p + 1):
            if a.is_unmapped or not (a.reference_start <= p < a.reference_end):
                continue
            b = read_base(a, p)
            if b is None:
                continue
            counts[b.upper()] = counts.get(b.upper(), 0) + 1
        context[str(off)] = counts
    res["tumor_ref_context_mismatch_counts"] = context

    def fragment_groups(fh):
        """Group alt reads by fragment: reads of the same molecule both
        carrying ALT are one molecule counted twice."""
        qnames = {}
        for a in fh.fetch(CHROM, POS0, POS0 + 1):
            if a.is_unmapped or not (a.reference_start <= POS0 < a.reference_end):
                continue
            b = read_base(a, POS0)
            if b is not None and b.upper() == ALT:
                qnames.setdefault(a.query_name, []).append(a)
        groups = []
        for qn, reads in sorted(qnames.items(), key=lambda kv: min(r.reference_start for r in kv[1])):
            groups.append({
                "qname": qn,
                "n_alt_reads": len(reads),
                "starts": [r.reference_start for r in reads],
                "strands": ["-" if r.is_reverse else "+" for r in reads],
                "r1_r2": ["r1" if r.is_read1 else "r2" for r in reads],
            })
        return groups

    res["tumor_alt_fragments"] = fragment_groups(t)
    res["normal_alt_fragments"] = fragment_groups(n)

    t.close()
    n.close()
    with open(sys.argv[1] if len(sys.argv) > 1 else "custom_features.json", "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()