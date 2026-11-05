#!/usr/bin/env python
"""Supplementary read-level analysis for VAR0111 chr1:28190250 G>A.

Adds to the shared extractor's features (copied ideas, not the shared file):
  - ref-read end-distance background (is alt-end clustering unusual?)
  - qname / fragment-level analysis: do paired mates of alt reads also cover the
    locus and with which base; true independent-fragment support
  - alt base position along read (qpos), read length
  - CIGAR indel context within +/-10bp of the locus per read (SNV-near-indel artifact)
  - alt counts in a +/-25 bp window on the same reads (local noise)
Outputs {workdir}/VAR0111_supp.json ; prints a readable summary.
Run: python -I VAR0111_extractor.py
"""
import json, os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam  # noqa

CHROM, POS1, REF, ALT = "chr1", 28190250, "G", "A"
POS0 = POS1 - 1
WIN = 25  # bp flanking window for local context

HERE = os.path.dirname(os.path.abspath(__file__))


def cigar_indels_near(aln, span=(POS0 - WIN, POS0 + WIN)):
    """Return list of (kind, len, ref_pos) for indels whose ref position falls in span."""
    out = []
    if aln.cigartuples is None:
        return out
    rp = aln.reference_start
    for op, ln in aln.cigartuples:
        if op in (1, 2):
            if span[0] <= rp <= span[1]:
                out.append((("ins" if op == 1 else "del"), ln, rp + 1))
            rp += ln if op == 2 else 0
        elif op in (0, 7, 8):
            rp += ln
        elif op == 3:
            rp += ln
        elif op in (4, 5, 6):
            pass
    return out


def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(
                qname=aln.query_name, ref_start=int(aln.reference_start),
                next_ref_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
                is_rev=aln.is_reverse, mapq=aln.mapping_quality,
                read_first_in_pair=aln.is_read1,
                dup=aln.is_duplicate, secondary=aln.is_secondary, supp=aln.is_supplementary,
                qcfail=aln.is_qcfail, mate_rev=aln.mate_is_reverse,
                mate_in_window=None, indels_near=cigar_indels_near(aln),
            )
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                r["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                r["qpos"] = qpos
                r["qlen"] = aln.query_length or len(aln.query_sequence)
                r["end_dist"] = min(qpos, r["qlen"] - 1 - qpos)
            else:
                r.update(base=None, bq=None, qpos=None, qlen=None, end_dist=None)
            r["primary"] = not (r["dup"] or r["secondary"] or r["supp"] or r["qcfail"])
            reads.append(r)
    return reads


def mates_covering(bam, qnames):
    """Fetch reads overlapping the locus whose qname is in qnames (incl. mates)."""
    found = {}
    try:
        for aln in bam.fetch(CHROM, POS0 - 300, POS0 + 300):
            if aln.query_name in qnames:
                qpos = None
                if aln.reference_start <= POS0 and (aln.reference_end or 0) > POS0:
                    rp = aln.reference_start
                    qpos = 0
                    for op, ln in (aln.cigartuples or []):
                        if op in (0, 7, 8):
                            if rp + ln > POS0:
                                break
                            rp += ln
                            qpos += ln
                        elif op == 2:
                            if rp + ln > POS0:
                                break
                            rp += ln
                        elif op == 3:
                            if rp + ln > POS0:
                                break
                            rp += ln
                        elif op == 1:
                            qpos += ln
                        elif op in (4, 5):
                            if op == 4:
                                qpos += 0
                        elif op == 6:
                            pass
                    else:
                        qpos = None
                    if qpos is not None and qpos >= 0 and (aln.query_sequence is not None):
                        try:
                            b = aln.query_sequence[qpos].upper()
                            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                        except Exception:
                            b, bq = None, None
                        found[f"{aln.query_name}|{'+fw' if not aln.is_reverse else '-rv'}|{int(aln.reference_start)}|r1={aln.is_read1}"] = dict(
                            base=b, bq=bq, mapq=aln.mapping_quality, dup=aln.is_duplicate,
                            ref_start=int(aln.reference_start))
    except Exception as e:
        found["_err"] = str(e)
    return found


def analyze(bam, tag, out):
    reads = collect(bam)
    prim = [r for r in reads if r["primary"] and r["base"] is not None]
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]

    # end-distance background: how likely is a random read to be <=5 / <=30 from an end?
    ref_ed5 = round(sum(1 for r in ref if r["end_dist"] is not None and r["end_dist"] <= 5) / len(ref), 3) if ref else None
    ref_ed30 = round(sum(1 for r in ref if r["end_dist"] is not None and r["end_dist"] <= 30) / len(ref), 3) if ref else None
    ed_hist = collections.Counter(r["end_dist"] for r in ref if r["end_dist"] is not None)
    qlens = collections.Counter(r["qlen"] for r in prim)

    # indel context
    indels_near = collections.Counter()
    near_indel_reads = dict(ref=0, alt=0)
    for grp, rr in (("ref", ref), ("alt", alt)):
        for r in rr:
            if r["indels_near"]:
                for k, ln, p in r["indels_near"]:
                    indels_near[f"{grp}:{k}{ln}@{p}"] += 1
                near_indel_reads[grp] += 1

    # qname -> list of covering reads (to see fragments / mates)
    frag = {}
    for r in alt:
        frag.setdefault((r["qname"], r["ref_start"]), []).append(r)
    # independent alt-supporting fragments: group by qname (a fragment's reads share it)
    frags = collections.defaultdict(list)
    for r in alt:
        frags[r["qname"]].append(r)
    frag_list = []
    for q, rs_ in frags.items():
        bases = [dict(strand=("-" if x["is_rev"] else "+"), bq=x["bq"], qpos=x["qpos"],
                      mapq=x["mapq"], read1=x["read_first_in_pair"], dup=x["dup"],
                      ref_start=x["ref_start"]) for x in rs_]
        frag_list.append(dict(qname=q, starts=sorted({x["ref_start"] for x in rs_}), reads=bases))

    window = bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1)
    window_bases = collections.Counter()
    for aln in window:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        rp = aln.reference_start
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):
                if rp <= POS0 < rp + ln:
                    qp = 0
                    rp2 = aln.reference_start
                    for op2, ln2 in (aln.cigartuples or []):
                        if op2 in (0, 7, 8):
                            if rp2 <= POS0 < rp2 + ln2:
                                try:
                                    b = aln.query_sequence[qp].upper()
                                except Exception:
                                    b = None
                                if b is not None and (not aln.query_qualities or aln.query_qualities[qp] >= 20):
                                    window_bases[b] += 1
                                break
                            rp2 += ln2; qp += ln2
                        elif op2 == 2:
                            rp2 += ln2
                        elif op2 == 1:
                            qp += ln2
                        elif op2 == 3:
                            rp2 += ln2
                        elif op2 == 4:
                            pass
                    break
                rp += ln
            elif op == 2:
                rp += ln
            elif op == 1 or op == 4:
                pass
            elif op == 3:
                rp += ln
            else:
                pass

    alt_qnames = {r["qname"] for r in alt}
    mate_info = mates_covering(bam, alt_qnames)
    supp = dict(
        end_dist_bg=dict(ref_ed5=ref_ed5, ref_ed30=ref_ed30, ref_ed_hist=dict(sorted(ed_hist.items()))),
        qlens=dict(qlens), near_indel_reads=near_indel_reads, indels_near=dict(indels_near),
        window_bases_geBQ20=dict(window_bases), alt_fragments=frag_list, mate_cover=mate_info,
    )
    out[tag] = supp
    return supp


def main():
    out = dict(variant_id="VAR0111", locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}")
    bt = bam_access.open_tumor()
    out["tumor"] = analyze(bt, "tumor", out)
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = analyze(bn, "normal", out)
    bn.close()
    path = os.path.join(HERE, "VAR0111_supp.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2, default=str)

    for tag in ("tumor", "normal"):
        s = out[tag]
        print(f"== {tag.upper()} ==")
        print(" ref end-dist<=5bp frac:", s["end_dist_bg"]["ref_ed5"],
              " <=30bp frac:", s["end_dist_bg"]["ref_ed30"])
        print(" ref end-dist hist:", s["end_dist_bg"]["ref_ed_hist"])
        print(" read lengths:", s["qlens"])
        print(" reads-with-indel-nearby (ref/alt):", s["near_indel_reads"], "details:", s["indels_near"])
        print(" window bases (BQ>=20):", s["window_bases_geBQ20"])
        print(" alt fragments:")
        for f in s["alt_fragments"]:
            print("   ", f["qname"], "starts", f["starts"], "reads", len(f["reads"]), f["reads"])
        print(" mate-cover entries:", len(s["mate_cover"]))
        for k, v in sorted(s["mate_cover"].items(), key=lambda x: str(x[0])):
            print("   ", k, v)
    print("wrote", path)


if __name__ == "__main__":
    main()