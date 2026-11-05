#!/usr/bin/env python
"""VAR0141 custom extension of the shared pileup extractor.
Adds: MD-tag mismatch maps for alt reads, mate support check, a +/-12 bp
neighbor-position mini-pileup (noise profile), local read-derived sequence
context, and per-read cycle position of the alt base. No verdict here.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS = 1268483
POS0 = POS - 1
CHROM = "chr16"
REF, ALT = "G", "A"
WIN = 12


def md_mismatches(aln):
    """Return list of (ref_pos0, query_offset_left, query_offset_right) mismatch
    positions from the MD tag, plus read length."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None, None
    qlen = aln.query_length or len(aln.query_sequence)
    mism = []
    rpos = aln.reference_start
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c == "^":
            i += 1
            while i < len(md) and not md[i].isdigit() and md[i] not in "ACGTNacgtn":
                pass
            # consume deletion bases
            while i < len(md) and md[i].isalpha():
                rpos += 1; i += 1
            num = ""
            continue
        # mismatch base
        rpos += int(num) if num else 0
        num = ""
        # map ref pos -> query offset (approximate: skip if indel-adjacent ambiguity)
        mism.append(rpos)
        rpos += 1
        i += 1
    return mism, qlen


def neighbor_pileup(bam):
    """Per-position counts over POS0-WIN..POS0+WIN among all primary reads."""
    out = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = {}
        bqsum = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            b = aln.query_sequence[qp].upper()
            counts[b] = counts.get(b, 0) + 1
        out[p] = counts
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {"variant_id": "VAR0141", "locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT,
              "note": "custom extension; no verdict"}

    for name, bam in (("tumor", bt), ("normal", bn)):
        alt_reads, ref_reads = [], []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary:
                    continue
                qp = pr.query_position
                if qp is None:
                    continue
                base = aln.query_sequence[qp].upper()
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                qlen = aln.query_length or len(aln.query_sequence)
                rec = dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                           strand=("-" if aln.is_reverse else "+"),
                           qpos=qp, qlen=qlen,
                           end_dist=min(qp, qlen - 1 - qp),
                           start=int(aln.reference_start), end=int(aln.reference_end),
                           nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                           dup=bool(aln.is_duplicate), qcfail=bool(aln.is_qcfail),
                           name=aln.query_name)
                try:
                    mism, _ = md_mismatches(aln)
                except Exception:
                    mism = None
                if mism is not None:
                    rel = sorted(min(abs(m - POS0), 1) and (m - POS0) for m in mism)
                    rec["md_mismatch_offsets"] = [m - POS0 for m in mism]
                rec["mate_pos"] = None
                if aln.next_reference_start >= 0:
                    rec["mate_pos"] = int(aln.next_reference_start)
                try:
                    rec["tlen"] = int(aln.template_length)
                except Exception:
                    pass
                (alt_reads if base == ALT else ref_reads if base == REF else []).append(rec)

        # neighbor pileup
        npile = neighbor_pileup(bam)
        # read-derived sequence context +/-12 around position from ref-supporting reads
        ctx = {}
        seqs = []
        for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                              stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary:
                    continue
                qp = pr.query_position
                if qp is None:
                    continue
                seqs.append(aln.query_sequence)
                break
        report[name] = dict(
            alt_reads=alt_reads[:50], n_ref=len(ref_reads),
            md_mismatch_offsets_of_alt=[r.get("md_mismatch_offsets") for r in alt_reads[:50]],
            alt_qpos_rel=[(r["qpos"], r["qlen"], r["end_dist"]) for r in alt_reads[:50]],
            alt_mate_pos=[r.get("mate_pos") for r in alt_reads[:50]],
            alt_tlen=[r.get("tlen") for r in alt_reads[:50]],
            neighbor_pileup={str(k + 1): v for k, v in sorted(npile.items())},
            ref_read_starts=sorted(r["start"] for r in ref_reads)[:80],
        )
    bt.close(); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0141/custom_features.json", "w") as fh:
        json.dump(report, fh, indent=2)
    # concise printout
    for name in ("tumor", "normal"):
        r = report[name]
        print(f"== {name}: n_ref={r['n_ref']} n_alt={len(r['alt_reads'])}")
        for a in r["alt_reads"]:
            print(f"   alt {a['strand']} bq={a['bq']} mapq={a['mapq']} qpos={a['qpos']}/{a['qlen']} "
                  f"end_dist={a['end_dist']} nm={a['nm']} mdoff={a.get('md_mismatch_offsets')} "
                  f"mate={a.get('mate_pos')} tlen={a.get('tlen')} start={a['start']} name={a['name']}")
    print("neighbor pileup (tumor):")
    for k, v in sorted(report["tumor"]["neighbor_pileup"].items(), key=lambda x: int(x[0])):
        print(f"   {k}: {v}")


if __name__ == "__main__":
    main()