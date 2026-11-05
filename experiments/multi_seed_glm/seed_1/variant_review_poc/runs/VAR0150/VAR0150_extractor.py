#!/usr/bin/env python
"""VAR0150 custom extractor -- modified copy of scripts/extract_pileup_features.py.

Changes vs the shared tool (all additions, nothing removed):
  1. Added a LOCAL-ARTIFACT scan: for a +/-30bp window around the locus, for every
     primary read overlapping the site, count how many columns in the window that
     read's base disagrees with the column's pileup majority (consensus) call,
     EXCLUDING the variant column itself. Reported per-read for alt reads, plus
     aggregate stats for alt vs ref reads and a per-column discordance profile.
     Purpose: detect locally misaligned/clustered-mismatch artifact signal that
     the whole-read NM tag can miss.
  2. Added read-length and per-alt-read qpos/qlen detail and the full window
     majority-consensus sequence context.
  3. Also reports ref-read local discordance so the two groups are comparable.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

WIN = 30  # bp either side of the variant


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    chrom, pos1 = a.chrom, a.pos
    pos0 = pos1 - 1
    ref, alt = a.ref.upper(), a.alt.upper()

    report = dict(variant_id=a.variant_id, locus=f"{chrom}:{pos1}", window_bp=WIN)

    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = {}
        cons = {}          # colpos0 -> list of (base, bq, readkey)
        for col in bam.pileup(chrom, pos0 - WIN, pos0 + WIN + 1, truncate=False,
                              stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=False):
            cpos = col.reference_pos
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                key = int(aln.reference_start)
                # read identity: reference_start can collide between mates/fragments;
                # add strand + next-most-discriminating info (start of qname via query)
                qname = aln.query_name
                key = f"{qname}|{aln.is_reverse}"
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                rec = reads.setdefault(key, dict(is_rev=aln.is_reverse, mapq=int(aln.mapping_quality),
                                                 start=int(aln.reference_start),
                                                 qlen=aln.query_length or len(aln.query_sequence),
                                                 bases={}))
                rec["bases"][cpos] = (base, bq, qpos)
                cons.setdefault(cpos, []).append((base, bq))
        # pileup window truncated by bam region edges is fine -- truncate=False
        # majority consensus per column, requiring >=3 reads to call
        major = {}
        disc_by_col = {}
        for cpos, entries in cons.items():
            counts = {}
            for base, bq in entries:
                counts[base] = counts.get(base, 0) + 1
            top_base = max(counts, key=counts.get)
            major[cpos] = top_base
            disc_by_col[cpos] = sum(1 for base, _ in entries if base != top_base)
        # variant column consensus sanity
        var_maj = major.get(pos0)
        # per-read local discordance (excluding the variant column)
        rows = {}
        for key, r in reads.items():
            c = 0
            for cpos, (base, bq, qpos) in r["bases"].items():
                if cpos == pos0 or cpos not in major:
                    continue
                n = len(cons[cpos])
                if n >= 3 and base != major[cpos]:
                    c += 1
            rows[key] = dict(local_mism=c, is_rev=r["is_rev"], mapq=r["mapq"],
                             start=r["start"], qlen=r["qlen"],
                             var_base=r["bases"].get(pos0, (None,))[0])
        # classify
        alt_rows = {k: v for k, v in rows.items() if v["var_base"] == alt}
        ref_rows = {k: v for k, v in rows.items() if v["var_base"] == ref}
        def agg(d):
            vals = [v["local_mism"] for v in d.values()]
            if not vals:
                return dict(n=0, median=None, min=None, max=None)
            return dict(n=len(vals), median=st.median(vals), min=min(vals), max=max(vals))
        # which cols carry discordance in alt reads (positions relative to pos0)
        alt_disc_cols = {}
        for k, v in alt_rows.items():
            for cpos, (base, bq, qpos) in reads[k]["bases"].items():
                if cpos == pos0 or cpos not in major or len(cons[cpos]) < 3:
                    continue
                if base != major[cpos]:
                    alt_disc_cols[cpos - pos0] = alt_disc_cols.get(cpos - pos0, 0) + 1
        bam.close()
        report[tag] = dict(
            depth=len(rows),
            alt_reads=len(alt_rows), ref_reads=len(ref_rows),
            var_column_majority=var_maj,
            local_mism_window=WIN,
            alt_local_mism=agg(alt_rows),
            ref_local_mism=agg(ref_rows),
            alt_reads_with_extra_local_mism=sum(1 for v in alt_rows.values() if v["local_mism"] > 0),
            ref_reads_with_extra_local_mism=sum(1 for v in ref_rows.values() if v["local_mism"] > 0),
            alt_discordant_cols_rel={str(k): v for k, v in sorted(alt_disc_cols.items())},
            alt_read_detail=[dict(name=k[:24], var_base=v["var_base"], local_mism=v["local_mism"],
                                  strand=("-" if v["is_rev"] else "+"), mapq=v["mapq"],
                                  start=v["start"], qlen=v["qlen"])
                             for k, v in sorted(alt_rows.items())],
        )
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        r = report[tag]
        print(f"{tag}: depth={r['depth']} alt={r['alt_reads']} ref={r['ref_reads']} "
              f"varMajority={r['var_column_majority']} altLocalMism(med/min/max)="
              f"{r['alt_local_mism']['median']}/{r['alt_local_mism']['min']}/{r['alt_local_mism']['max']} "
              f"refLocalMism(med/max)={r['ref_local_mism']['median']}/{r['ref_local_mism']['max']} "
              f"altReadsWithExtraMism={r['alt_reads_with_extra_local_mism']} "
              f"discCols={r['alt_discordant_cols_rel']}")


if __name__ == "__main__":
    main()