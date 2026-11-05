#!/usr/bin/env python
"""VAR0313 custom extractor -- modified copy of the shared extract_pileup_features.py.

Changes vs the shared script:
  1. Window view: pileup base counts at pos-15..pos+15 (mismatch clustering /
     haplotype blocks / local indels).
  2. Per-read CIGAR inspection at the locus (indel ops).
  3. Fragment grouping: detect overlapping mates and their base agreement.
  4. Local coverage profile +/-30bp (coverage dropout / deletion).
One sample opened/processed at a time (remote BAM handles).
"""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr8", 66816933, "C", "G"
POS0 = POS1 - 1


def window_pileup(bam, half=15):
    out = {}
    for col in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        c = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                c[aln.query_sequence[qpos].upper()] += 1
            else:
                c["DEL"] += 1
        out[col.reference_pos] = dict(c)
    return out


def format_window(win, half=15):
    lines = []
    for p in range(POS0 - half, POS0 + half + 1):
        c = win.get(p)
        if c is None:
            lines.append(f"{p+1}: (no pileup col)")
            continue
        tot = sum(c.values())
        s = " ".join(f"{b}:{n}" for b, n in sorted(c.items(), key=lambda kv: (-kv[1], kv[0])))
        mark = " <<< VARIANT" if p == POS0 else ""
        lines.append(f"{p+1}: tot={tot} {s}{mark}")
    return lines


def locus_detail(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            row = dict(name=aln.query_name, base=None, mapq=int(aln.mapping_quality),
                       rev=bool(aln.is_reverse), dup=bool(aln.is_duplicate),
                       sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                       ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                       cigar=aln.cigarstring, indel_ops=[],
                       mate_start=int(aln.next_reference_start),
                       mate_rev=bool(aln.mate_is_reverse),
                       proper=bool(aln.is_proper_pair), read_len=aln.query_length)
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                row["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    row["bq"] = int(aln.query_qualities[qpos])
                row["end_dist"] = min(qpos, (aln.query_length or 0) - 1 - qpos)
            if aln.cigartuples:
                row["indel_ops"] = [(op, l) for op, l in aln.cigartuples if op in (1, 2)]
            rows.append(row)
    return rows


def coverage_profile(bam, half=30):
    prof = {}
    for col in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        n = sum(1 for pr in col.pileups
                if not (pr.alignment.is_secondary or pr.alignment.is_supplementary
                        or pr.alignment.is_duplicate or pr.alignment.is_qcfail))
        prof[col.reference_pos] = n
    return [prof.get(p, 0) for p in range(POS0 - half, POS0 + half + 1)]


def main():
    report = dict(variant_id="VAR0313", locus=f"{CHROM}:{POS1}")
    for tag in ("tumor", "normal"):
        bam = bam_access.open_tumor() if tag == "tumor" else bam_access.open_normal()
        win = window_pileup(bam)
        detail = locus_detail(bam)
        cov = coverage_profile(bam)
        bam.close()
        prim = [r for r in detail if not (r["sec"] or r["supp"] or r["dup"])]
        # fragment-level grouping by (name, ref_start)
        frag = collections.defaultdict(list)
        for r in prim:
            frag[(r["name"], r["ref_start"])].append(r)
        conc = collections.Counter()
        for k, rs in frag.items():
            if len(rs) > 1:
                conc["agree" if len({x["base"] for x in rs}) == 1 else "DISAGREE"] += 1
        indel_counter = collections.Counter()
        for r in prim:
            for op, l in r["indel_ops"]:
                indel_counter[f"op{op}len{l}"] += 1
        report[tag] = dict(
            window=format_window(win), coverage_30bp=cov,
            locus=dict(n_primary=len(prim), ref=len([r for r in prim if r["base"] == REF]),
                       alt=len([r for r in prim if r["base"] == ALT]),
                       fragments=len(frag), overlap_pairs=dict(conc)),
            indel_ops=dict(indel_counter),
            n_reads_with_indel_in_cigar=sum(1 for r in prim if r["indel_ops"]),
            sample_cigars=collections.Counter(r["cigar"] for r in prim).most_common(5),
            per_read=[{k: r[k] for k in ("name", "base", "bq", "mapq", "rev", "dup",
                                          "ref_start", "ref_end", "read_len", "end_dist",
                                          "cigar", "mate_start", "mate_rev", "proper")}
                      for r in prim])
        print(f"=== {tag} ===")
        for l in report[tag]["window"]:
            print(l)
        print("coverage +/-30:", cov)
        print("primary:", len(prim), "fragments:", len(frag),
              "overlap concordance:", dict(conc))
        print("reads with indel CIGAR op:", report[tag]["n_reads_with_indel_in_cigar"],
              dict(indel_counter))
        print("top cigars:", report[tag]["sample_cigars"])
        print()
        with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0313/custom_evidence.json", "w") as fh:
            json.dump(report, fh, indent=2)


if __name__ == "__main__":
    main()