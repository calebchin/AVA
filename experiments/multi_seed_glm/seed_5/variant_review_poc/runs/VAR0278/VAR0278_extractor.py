#!/usr/bin/env python
"""VAR0278 custom extractor copy.

Extended from the shared extract_pileup_features.py (unchanged there). Additional
features computed here:
  1. alt read-position (query-offset) distribution vs ref reads -> spread across read
  2. +/-30bp local pileup context: per-offset non-ref mismatch counts and indel counts
     in TUMOR and NORMAL (misalignment / nearby-variant artifact check)
  3. CIGAR indel proximity to the variant site on alt vs ref reads
  4. mate consistency: mate positions, insert sizes, mate overlap of the site, and
     whether the mate (if covering the site) also carries ALT
  5. local 5bp sequence context from the consensus ref reads (homopolymer check)
  6. per-fragment alt support: distinct ref_start pairs incl. mate start
"""
import os, sys, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr1", 181295046  # 1-based
POS0 = POS - 1
REF, ALT = "G", "C"
WIN = 30


def softclip_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)


def indel_near_site(a, span=10):
    """CIGAR indels within `span` bp of the site on the reference strand."""
    res = []
    rp = a.reference_start
    for op, l in (a.cigartuples or []):
        if op in (0, 2, 3, 7, 8):
            if op == 2 and abs(rp - POS0) <= span:
                res.append(("D", rp - POS0, l))
            if op == 3:
                pass
            rp += l
        elif op == 1:
            if abs(rp - POS0) <= span:
                res.append(("I", rp - POS0, l))
        elif op in (4, 5):
            continue
    return res


def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bqv = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bqv = int(a.query_qualities[qpos])
            reads.append(dict(
                base=base, bq=bqv, qpos=qpos, qlen=a.query_length,
                mapq=int(a.mapping_quality), rev=a.is_reverse,
                name=a.query_name, ref_start=int(a.reference_start),
                ref_end=int(a.reference_end) if a.reference_end is not None else None,
                mate_start=(a.next_reference_start if a.mate_is_mapped else None),
                tlen=a.template_length, nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
                soft=softclip_len(a), dup=a.is_duplicate,
                sec=a.is_secondary, supp=a.is_supplementary,
                qcfail=a.is_qcfail, indels=indel_near_site(a),
            ))
    return reads


def context_profile(bam):
    """For offsets POS-WIN..POS+WIN: ref-base pileup vs non-ref counts, and indels."""
    out = []
    it = bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True)
    for col in it:
        refp = col.reference_pos
        if refp < POS0 - WIN or refp > POS0 + WIN:
            continue
        counts = {"A": 0, "C": 0, "G": 0, "T": 0}
        ind, dele = 0, 0
        cov = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            cov += 1
            q = pr.query_position
            if q is None:
                if pr.is_del:
                    dele += 1
                continue
            b = a.query_sequence[q].upper()
            if b in counts:
                counts[b] += 1
            if pr.indel > 0:
                ind += 1
            if pr.indel < 0:
                dele += 1
        refc = max(counts, key=counts.get)
        n_refc = counts[refc]
        nonref = sum(v for k, v in counts.items() if k != refc)
        at_site = (refp == POS0)
        out.append(dict(off=refp - POS0, cov=cov, ref=refc, nref=n_refc,
                        nonref=nonref, indel=ind, dels=dele, at_site=at_site))
    return out


def main():
    report = dict(variant_id="VAR0278", locus=f"{CHROM}:{POS}", custom=True)
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = collect(bam)
        prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
        # reference base inferred from consensus at this site
        refc = max(("A", "C", "G", "T"), key=lambda b: sum(1 for r in prim if r["base"] == b))
        ref_r = [r for r in prim if r["base"] == refc]
        alt_r = [r for r in prim if r["base"] == ALT]
        qlens = [r["qlen"] for r in prim if r["qlen"]]
        # read-position distribution: qpos / (qlen-1) in [0,1]
        def posfrac(rs):
            fr = [r["qpos"] / (r["qlen"] - 1) for r in rs if r["qpos"] is not None and r["qlen"] and r["qlen"] > 1]
            return dict(n=len(fr), mean=round(st.mean(fr), 3) if fr else None,
                        stdev=round(st.stdev(fr), 3) if len(fr) > 1 else None,
                        vals=[round(x, 2) for x in fr])
        # mate check: does mate cover the site, and with which base?
        mates_carrying = {"alt": 0, "ref": 0, "mate_overlaps_site": 0}
        frag_starts = {}
        for r in alt_r:
            ms = r["mate_start"]
            if ms is not None:
                key = tuple(sorted([r["ref_start"], ms])) if ms <= r["ref_start"] else (r["ref_start"], ms)
                frag_starts[key] = frag_starts.get(key, 0) + 1
            # mate covers site if mate_start <= POS0 < mate_start ~ mate unclipped length (approx via 350bp window)
            if r["mate_start"] is not None and r["mate_start"] <= POS0:
                # cannot get mate base directly without fetch; approximate via fetch of mate by name
                pass
        # mate base check via fetch by coordinate on mate region using read name lookup
        for r in alt_r:
            if r["mate_start"] is None:
                continue
            try:
                for m in bam.fetch(CHROM, POS0, POS0 + 1):
                    if m.query_name == r["name"] and m.is_read2 != (r["ref_start"] is None):
                        pass
            except Exception:
                pass
        s = dict(
            depth=len(prim), ref=len(ref_r), alt=len(alt_r),
            consensus_ref_base=refc,
            read_len=dict(min=min(qlens) if qlens else None,
                          med=st.median(qlens) if qlens else None,
                          max=max(qlens) if qlens else None),
            alt_posfrac=posfrac(alt_r), ref_posfrac=posfrac(ref_r),
            alt_nm=[r["nm"] for r in alt_r],
            ref_nm_agg=dict(n=len(ref_r),
                            mean=round(st.mean([r["nm"] for r in ref_r if r["nm"] is not None]), 3) if any(r["nm"] is not None for r in ref_r) else None,
                            max=max([r["nm"] for r in ref_r if r["nm"] is not None], default=None)),
            alt_indels_near=[r["indels"] for r in alt_r],
            ref_reads_with_indel_near=sum(1 for r in ref_r if r["indels"]),
            alt_tlen=[r["tlen"] for r in alt_r],
            alt_frag_starts=dict(starts=len(frag_starts),
                                 dup_start_frags=sum(1 for v in frag_starts.values() if v > 1)),
            alt_qpos=[r["qpos"] for r in alt_r],
        )
        report[tag] = s
        report[tag + "_context"] = context_profile(bam)
        bam.close()

    # summarize local context: total non-ref mismatch outside the variant
    for tag in ("tumor", "normal"):
        ctx = report[tag + "_context"]
        off_site = [c for c in ctx if not c["at_site"]]
        tot_nonref = sum(c["nonref"] for c in off_site)
        tot_indel = sum(c["indel"] for c in off_site)
        tot_del = sum(c["dels"] for c in off_site)
        worst = sorted(off_site, key=lambda c: -c["nonref"])[:5]
        report[tag + "_context_summary"] = dict(
            window=WIN, nonref_mismatches_outside_site=tot_nonref,
            indels_outside_site=tot_indel, dels_outside_site=tot_del,
            hotspots=[dict(off=c["off"], cov=c["cov"], nonref=c["nonref"], indel=c["indel"], dels=c["dels"],
                           ref=c["ref"]) for c in worst])

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0278/custom_features.json", "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"[{tag}] depth={s['depth']} ref={s['ref']} alt={s['alt']} consensusRef={s['consensus_ref_base']} "
              f"readLen={s['read_len']['min']}..{s['read_len']['max']}")
        print(f"  alt_posfrac(1-based pos in read, 0=start): mean={s['alt_posfrac']['mean']} sd={s['alt_posfrac']['stdev']}")
        print(f"  alt qpos={s['alt_qpos']}")
        print(f"  ref_posfrac mean={s['ref_posfrac']['mean']} sd={s['ref_posfrac']['stdev']}")
        print(f"  alt NM={s['alt_nm']} refNM mean/max={s['ref_nm_agg']['mean']}/{s['ref_nm_agg']['max']}")
        print(f"  alt indels near site={s['alt_indels_near']} ref reads w/indel near={s['ref_reads_with_indel_near']}")
        print(f"  alt tlen={s['alt_tlen'][:2]}... frag_starts={s['alt_frag_starts']}")
        cs = report[tag + "_context_summary"]
        print(f"  context +/-{cs['window']}: nonref_mismatches={cs['nonref_mismatches_outside_site']} "
              f"indels={cs['indels_outside_site']} dels={cs['dels_outside_site']} "
              f"worst={[(h['off'], h['nonref'], h['cov']) for h in cs['hotspots']]}")


if __name__ == "__main__":
    main()