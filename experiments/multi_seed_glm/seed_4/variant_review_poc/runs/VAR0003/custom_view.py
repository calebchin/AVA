#!/usr/bin/env python
"""Custom derived view v2 for VAR0003 chr7:71152318 C>A.

Derived from scripts/extract_pileup_features.py; uses the shared unmodified
bam_access helper only. Robust recalculation of: per-alt-read exact qpos of the
variant base, fractional position in read, other mismatches (bounds-guarded
aligned-pairs walk), mate-segment info (does the mate overlap the site and with
which base), and strand-resolved neighbour mismatch scan.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr7"
POS1 = 71152318
POS0 = POS1 - 1


def read_pair_info(bam, names):
    info = {}
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.query_name in names and not (r.is_secondary or r.is_supplementary):
            seg = "2" if r.is_read2 else "1"
            strand = "R" if r.is_reverse else "F"
            base = bq = qpos = None
            if r.query_sequence:
                pos_list = r.get_reference_positions()
                if POS0 in pos_list:
                    qpos = pos_list.index(POS0)
                    if qpos < len(r.query_sequence):
                        base = r.query_sequence[qpos].upper()
                        bq = int(r.query_qualities[qpos]) if r.query_qualities is not None else None
            info.setdefault((r.query_name), []).append(dict(seg=seg, strand=strand, base=base, bq=bq,
                                                            start=int(r.reference_start),
                                                            mate_start=(r.next_reference_start if r.next_reference_start >= 0 else None),
                                                            tlen=r.template_length,
                                                            cigar=r.cigarstring, isize=r.template_length))
    return info


def alt_read_full_detail(bam, names):
    out = []
    idx = {}
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.query_name in names and not (r.is_secondary or r.is_supplementary or r.is_duplicate):
            idx[r.query_name] = r
    for name, r in idx.items():
        qseq = r.query_sequence or ""
        qlen = len(qseq)
        pos_list = r.get_reference_positions()
        qpos_site = pos_list.index(POS0) if POS0 in pos_list else None
        mism = []
        if qseq:
            for rq, qq in r.get_aligned_pairs(matches_only=True):
                if qq is None or rq is None or qq >= qlen:
                    continue
                refseq = r.get_reference_sequence()
                rbase = refseq[rq].upper() if refseq and rq < len(refseq) else None
                qbase = qseq[qq].upper()
                if rbase and qbase and rbase != qbase:
                    mism.append(f"{rq + 1}{rbase}>{qbase}(q{qq},bq{int(r.query_qualities[qq])})")
        # CIGAR structure summary
        cigar_ops = [(op, ln) for op, ln in (r.cigartuples or [])]
        frac = round(qpos_site / (qlen - 1), 3) if (qpos_site is not None and qlen > 1) else None
        out.append(dict(name=name, strand=("R" if r.is_reverse else "F"), read2=bool(r.is_read2),
                        bq=int(r.query_qualities[qpos_site]) if (qpos_site is not None and r.query_qualities is not None) else None,
                        mapq=int(r.mapping_quality), qpos_site=qpos_site, qlen=qlen, frac_pos=frac,
                        n_mismatch=len([m for m in mism if not m.startswith(f"{POS1}")]),
                        nm=int(r.get_tag("NM")) if r.has_tag("NM") else None,
                        mismatches=mism, cigar=cigar_ops,
                        start=int(r.reference_start), end=int(r.reference_end or -1),
                        mate_start=(r.next_reference_start if r.next_reference_start >= 0 else None),
                        tlen=r.template_length))
    return sorted(out, key=lambda d: d["name"])


def neighbour_scan(bam, win=40):
    lo, hi = max(POS0 - win, 0), POS0 + win + 1
    per = {"F": {}, "R": {}}
    for r in bam.fetch(CHROM, lo, hi):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or not r.query_sequence:
            continue
        s = "R" if r.is_reverse else "F"
        refseq = r.get_reference_sequence()
        for rq, qq in r.get_aligned_pairs(matches_only=True):
            if qq is None or rq is None or QQ_BAD(rq, qq, refseq, r, lo, hi):
                continue
            rbase = refseq[rq].upper()
            qbase = r.query_sequence[qq].upper()
            if rbase != qbase:
                per[s][f"{rq + 1}{rbase}>{qbase}"] = per[s].get(f"{rq + 1}{rbase}>{qbase}", 0) + 1
    return {s: sorted(v.items(), key=lambda kv: -kv[1]) for s, v in per.items()}


def QQ_BAD(rq, qq, refseq, r, lo, hi):
    if not (lo <= rq < hi) or rq == POS0:
        return True
    if rq >= len(refseq) or qq >= len(r.query_sequence):
        return True
    return False


def main():
    res = {}
    for tag in ("tumor", "normal"):
        bam = bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal()
        names = set()
        bases = []
        for r in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                            max_depth=100000, min_base_quality=0, ignore_overlaps=True):
            if r.reference_pos != POS0:
                continue
            for p in r.pileups:
                a = p.alignment
                if a.is_duplicate or a.is_secondary or a.is_supplementary or p.query_position is None:
                    continue
                b = (a.query_sequence or "")[p.query_position].upper() if a.query_sequence else None
                bases.append((b, int(a.query_qualities[p.query_position]) if a.query_qualities is not None else None,
                              ("R" if a.is_reverse else "F"), ("2" if a.is_read2 else "1"), a.query_name))
                if b == "A":
                    names.add(a.query_name)
        frags = read_pair_info(bam, names)
        detail = alt_read_full_detail(bam, names) if tag == "tumor" else []
        nb = neighbour_scan(bam, 40)
        bam.close()
        res[tag] = dict(alt_names=sorted(names), bases=bases, alt_pairs=frags,
                        alt_detail=detail, neighbour=nb)

    t = res["tumor"]
    print("== TUMOR ==")
    n_altF = sum(1 for b in t["bases"] if b[0] == "A" and b[2] == "F")
    n_altR = sum(1 for b in t["bases"] if b[0] == "A" and b[2] == "R")
    print(f"alt F={n_altF} R={n_altR}; other alleles:",
          {b[0]: 1 for b in t["bases"] if b[0] not in ("A", "C")} or "none")
    print("-- per-alt-read detail:")
    for d in t["alt_detail"]:
        print(json.dumps(d))
    print("-- pair info for alt fragments (both segments):")
    for n, segs in t["alt_pairs"].items():
        print(n, json.dumps(segs))
    print("-- neighbour (+-40bp, excluding site) mismatches by strand:")
    print("  F:", t["neighbour"]["F"])
    print("  R:", t["neighbour"]["R"])
    n = res["normal"]
    nb_alt = [b for b in n["bases"] if b[0] == "A"]
    nC = sum(1 for b in n["bases"] if b[0] == "C")
    print("== NORMAL == depth", len(n["bases"]), "C:", nC, "A:", len(nb_alt),
          "alt bases:", nb_alt)

    # merge into evidence.json
    ev_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0003/evidence.json"
    with open(ev_path) as fh:
        ev = json.load(fh)
    ev["derived"] = dict(
        note="custom per-read/mate/neighbour features from a modified copy of the extractor approach (custom_view.py)",
        tumor_alt_reads=t["alt_detail"],
        tumor_alt_fragments={k: v for k, v in t["alt_pairs"].items()},
        neighbour_mismatches_window40=t["neighbour"],
        normal_site_bases=res["normal"]["bases"],
    )
    with open(ev_path, "w") as fh:
        json.dump(ev, fh, indent=2)
    print("evidence.json updated with derived sections")


if __name__ == "__main__":
    main()