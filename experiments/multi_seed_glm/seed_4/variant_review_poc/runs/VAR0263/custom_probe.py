#!/usr/bin/env python
"""Custom deep-dive for VAR0263 (chr14:90695175 T>G), v2.

Uses bam.fetch context for get_aligned_pairs(with_seq=True) (the pileup context
made with_seq silently unusable). Provides:
  - per-read geometry (d_left/d_right, both ends) + CIGAR + pair flags
  - per-read mismatch list within +/-30bp of the locus (positions, bases, BQ)
  - ref-read NM baseline; where ref mismatches sit in the read
  - normal alt scan
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 90695175, "T", "G"
POS0 = POS1 - 1
WIN = 30

def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = []
        seen = set()
        for a in bam.fetch(CHROM, POS0 - 250, POS0 + 250):
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if a.reference_end is None or not (a.reference_start <= POS0 < a.reference_end):
                continue
            key = (a.query_name, a.is_reverse, a.reference_start)
            if key in seen:
                continue
            seen.add(key)
            try:
                pairs = a.get_aligned_pairs(with_seq=True)
            except Exception as e:
                rows.append(dict(name=a.query_name, err=str(e)))
                continue
            site = None
            mism = []
            for rp, qs, qv in pairs:
                if rp is None or qs is None:
                    continue
                if abs(rp - POS0) > WIN:
                    continue
                bq = a.query_qualities[qs] if a.query_qualities else None
                if rp == POS0:
                    site = dict(base=a.query_sequence[qs].upper(), bq=int(bq) if bq is not None else None,
                                is_lower=bool(qv.islower()))
                elif qv.islower():
                    mism.append(dict(pos=rp + 1, base=a.query_sequence[qs].upper(),
                                     bq=int(bq) if bq is not None else None,
                                     dl=qs, dr=a.query_length - 1 - qs))
            qlen = a.query_length
            qpos = site_pairs = None
            # find qpos of site from pair
            for rp, qs, qv in pairs:
                if rp == POS0 and qs is not None:
                    qpos = qs
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(
                name=(a.query_name[-14:]), strand="-" if a.is_reverse else "+",
                mapq=a.mapping_quality, nm=nm, readlen=qlen, qpos=qpos,
                d_left=qpos, d_right=(qlen - 1 - qpos) if (qlen is not None and qpos is not None) else None,
                cigar=a.cigarstring, ref_start=a.reference_start + 1,
                read1=bool(a.is_read1), read2=bool(a.is_read2),
                mate_unmapped=bool(a.mate_is_unmapped),
                site=site, mism=mism,
            ))
        bam.close()
        ref_rows = [r for r in rows if r.get("site") and r["site"]["base"] == REF]
        alt_rows = [r for r in rows if r.get("site") and r["site"]["base"] == ALT]
        oth_rows = [r for r in rows if r.get("site") and r["site"]["base"] not in (REF, ALT)]
        nm_hist = collections.Counter(r["nm"] for r in ref_rows if r["nm"] is not None)
        out[tag] = dict(
            n=len(rows), ref=len(ref_rows), alt=len(alt_rows), other=len(oth_rows),
            ref_nm_hist=dict(sorted(nm_hist.items())),
            alt_reads=alt_rows,
            other_reads=oth_rows,
            ref_mismatch_profile=None,
            ref_reads=[dict(mapq=r["mapq"], strand=r["strand"], nm=r["nm"],
                            d_left=r["d_left"], d_right=r["d_right"],
                            n_mism_win=len(r["mism"]),
                            mism=[(m["pos"] - POS1, m["base"], m["bq"], "dl%d" % m["dl"], "dr%d" % m["dr"])
                                  for m in r["mism"]])
                      for r in ref_rows],
        )
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0263/custom_probe.json", "w") as fh:
        json.dump(out, fh, indent=2)

    for tag in ("tumor", "normal"):
        d = out[tag]
        print(f"== {tag}: n={d['n']} ref={d['ref']} alt={d['alt']} other={d['other']} refNM={d['ref_nm_hist']}")
        for r in d["alt_reads"]:
            print(f" ALT {r['name']} {r['strand']} mq={r['mapq']} nm={r['nm']} len={r['readlen']}"
                  f" qpos={r['qpos']} dL={r['d_left']} dR={r['d_right']} cigar={r['cigar']}"
                  f" r1={r['read1']} r2={r['read2']} mateunmap={r['mate_unmapped']}")
            print(f"   site={r['site']} mism(+-{WIN}bp)={[(m['pos']-POS1, m['base'], m['bq']) for m in r['mism']]}")
        for r in d["other_reads"]:
            print(f" OTH {r['name']} {r['strand']} mq={r['mapq']} site={r['site']} mism={r['mism']}")
        # compact ref mismatch summary
        nw = collections.Counter(len(r["mism"]) for r in d["ref_reads"])
        print(" ref n_mism_in_win hist:", dict(sorted(nw.items())))
        ex = [r for r in d["ref_reads"] if r["n_mism_win"] > 0][:5]
        for r in ex:
            print("  ref ex mq=%s %s dL=%s dR=%s mism=%s" % (r["mapq"], r["strand"], r["d_left"], r["d_right"], r["mism"][:5]))

main()