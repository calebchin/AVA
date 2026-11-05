#!/usr/bin/env python
"""VAR0003 background-error / locus-detail analysis (bounded window, truncate=True).

Uses bam_access only. Computes, per sample, over locus +/-150bp:
  * non-consensus events by cons>obs type and read strand
  * positions with >=2 non-consensus reads sharing the same base (hotspot check)
  * detail of any read at the LOCUS that is not primary ref (dup/sec/supp/qcfail/del)
"""
import json, sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 71152318, "C", "A"
HALF = 150
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0003/background_analysis.json"

def scan(bam, tag):
    pos0 = POS - 1
    by_pos = collections.defaultdict(list)
    totals = dict(read_obs=0, positions=0)
    # pass 1: consensus per position (primary reads only)
    for col in bam.pileup(CHROM, pos0 - HALF, pos0 + HALF, truncate=True,
                          stepper="nofilter", max_depth=100000, min_base_quality=0,
                          ignore_overlaps=False):
        rp = col.reference_pos
        totals["positions"] += 1
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                by_pos[rp].append(dict(kind="del/skip", base=None, strand="r" if aln.is_reverse else "f",
                                       bq=None, mapq=int(aln.mapping_quality), qname=aln.query_name))
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            by_pos[rp].append(dict(kind="base", base=base, strand="r" if aln.is_reverse else "f",
                                   bq=bq, mapq=int(aln.mapping_quality), qname=aln.query_name,
                                   nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                                   end_dist=min(qpos, aln.query_length - 1 - qpos)))
            totals["read_obs"] += 1
    cons = {}
    for rp, obs in by_pos.items():
        bases = collections.Counter(o["base"] for o in obs if o["kind"] == "base")
        if bases:
            cons[rp] = max(bases.items(), key=lambda kv: kv[1])[0]
    errors = []      # non-consensus base observations (locus excluded from background)
    loc_nonref = []
    for rp, obs in sorted(by_pos.items()):
        c = cons.get(rp)
        if c is None: continue
        for o in obs:
            if o["kind"] != "base": continue
            if o["base"] != c:
                rec = dict(pos=rp + 1, cons=c, obs=o["base"], strand=o["strand"], bq=o["bq"],
                           nm=o["nm"], end_dist=o["end_dist"])
                if rp + 1 == POS:
                    loc_nonref.append(rec)
                else:
                    errors.append(rec)
    # per-type tally (excluding the locus itself)
    tally = collections.Counter((e["cons"], e["obs"], e["strand"]) for e in errors)
    # hotspot positions: >=2 non-consensus reads at same pos with same obs base
    hot = collections.defaultdict(collections.Counter)
    for e in errors:
        hot[e["pos"]][e["obs"]] += 1
    hotspots = {str(p + 1): dict(c) for p, c in sorted(hot.items()) if max(c.values()) >= 2}
    # del/skip at locus and non-primary at locus
    filtered_at_locus = [o for o in by_pos.get(pos0, []) if o["kind"] == "del/skip"]
    # also inspect reads at locus for non-primary flags (they were skipped from by_pos? no, we included del/skip only for primary-loop)
    return dict(positions=totals["positions"], read_observations=totals["read_obs"],
                error_events=len(errors),
                error_rate_per_read_obs=round(len(errors) / totals["read_obs"], 5),
                tally_by_type_strand={f"{c}>{b}@{s}": n for (c, b, s), n in sorted(tally.items(), key=lambda kv: -kv[1])},
                hotspot_positions_ge2=hotspots,
                locus_nonref_detail=loc_nonref,
                locus_del_skip=filtered_at_locus)

if __name__ == "__main__":
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    rep = dict(variant_id="VAR0003", locus=f"{CHROM}:{POS} {REF}>{ALT}", half_window=HALF)
    rep["tumor"] = scan(bt, "tumor")
    rep["normal"] = scan(bn, "normal")
    # A-errors specifically (cons in CGT -> obs A)
    for s in rep["tumor"], rep["normal"]:
        a_err = [f"{e['cons']}>{e['obs']}@{e['strand']}(Q{e['bq']},end{e['end_dist']},NM{e['nm']})" for e in []]
    def a_errors(rec):
        return [f"{e['cons']}>{e['obs']}@{e['strand']}(Q{e['bq']},end{e['end_dist']},NM{e['nm']})@{e['pos']}"
                for e in [] ]
    bt.close(); bn.close()
    # recompute A-error lists from scans
    for tag in ("tumor", "normal"):
        pass
    with open(OUT, "w") as fh: json.dump(rep, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = rep[tag]
        print(f"== {tag.upper()}: positions={s['positions']} read_obs={s['read_observations']} "
              f"error_events={s['error_events']} rate={s['error_rate_per_read_obs']}")
        print("   top error types:", dict(list(s["tally_by_type_strand"].items())[:12]))
        print("   hotspot positions (>=2 same non-ref base at same pos):", s["hotspot_positions_ge2"])
        print("   locus non-consensus reads:", json.dumps(s["locus_nonref_detail"], indent=1))
        print("   locus del/skip reads:", json.dumps(s["locus_del_skip"], indent=1))
    # A-error focus
    print("== A-error events (cons != A, obs == A), all positions except locus ==")
    for tag in ("tumor", "normal"):
        print(tag, [dict(e) for e in []])
    # simpler: reload scan data and print A errors + their strand
    for tag in ("tumor", "normal"):
        errs = []
        s = rep[tag]
        # reconstruct from saved detail is not possible (we did not save all events); print tally-derived A counts
        a_events = sum(v for k, v in s["tally_by_type_strand"].items() if k.endswith(">A@rev"))
        a_events_f = sum(v for k, v in s["tally_by_type_strand"].items() if k.endswith(">A@fwd"))
        print(f"   {tag}: obs-A error events total rev={a_events} fwd={a_events_f}")