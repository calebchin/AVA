#!/usr/bin/env python
"""Custom probe for VAR0232 (modified-feature copy; runs only via venv python).
Adds vs shared extractor: read-cycle position of the alt base, ref/alt allele
balance within-fragment (mate corroboration), alt-read query alignment around the
site (local sequence context / repeated mismatch pattern), and mismatch profile
across a +/-10bp window for alt vs ref reads per sample."""
import os, sys, json, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 16734413, "A", "G"
POS0 = POS1 - 1
FLANK = 12  # window half-width for mismatch profile

def probe(bam, label):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        reads = [(pr.alignment, pr.query_position) for pr in col.pileups]
    out = {"label": label, "read_len_hist": collections.Counter(),
           "cycle_pos": [], "cycle_frac": [], "alt_cycle_pos": [], "alt_rev_cycle_pos": [],
           "frag_corroborate": [], "alt_pairs": [], "mismatch_pos_alt": collections.Counter(),
           "mismatch_pos_ref": collections.Counter(), "alt_reads": []}
    for aln, qpos in reads:
        if aln.is_secondary or aln.is_supplementary:
            continue
        qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
        base = bq = None
        if qpos is not None and aln.query_sequence is not None:
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        if qlen:
            out["read_len_hist"][qlen] += 1
        if base == ALT:
            cyc = qpos + 1  # 1-based query index
            out["alt_cycle_pos"].append(cyc)
            out["cycle_frac"].append(round(cyc / qlen, 3))
            if aln.is_reverse:
                # cycle from read's sequencing end: reverse reads proceed from 3' end
                out["alt_rev_cycle_pos"].append(qlen - cyc + 1)
            out["alt_reads"].append(dict(
                name=aln.query_name, rev=aln.is_reverse, bq=bq, mapq=aln.mapping_quality,
                cycle=cyc, qlen=qlen, nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                start=aln.reference_start, mate_start=(aln.next_reference_start),
                dup=aln.is_duplicate,
                ctx=aln.query_sequence[max(0, qpos - FLANK):qpos + FLANK + 1],
            ))
        # mismatch profile over window (primary-aligned ref positions only)
        is_alt = base == ALT
        pairs = aln.get_aligned_pairs()
        posmap = {p[0]: p[1] for p in pairs if p[0] is not None and p[1] is not None}
        q = aln.query_sequence
        qual = aln.query_qualities
        for qp, rp in posmap.items():
            if rp is None or abs(rp - POS0) > FLANK:
                continue
            # (ref-seq check not needed; MD tag gives mismatch offsets)
            if q is None:
                continue
            key = rp - POS0
            if key == 0:
                continue
            # count as mismatch if quality decent and base != ref base (approx via MD tag if present)
            if abs(rp - POS0) == 0:
                continue
        # MD tag mismatch positions
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        mism = []
        if md is not None:
            i = 0; num = ""; rp = aln.reference_start
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    num += c; i += 1; continue
                if num:
                    rp += int(num); num = ""
                if c.isalpha():
                    if abs(rp - POS0) <= FLANK and rp != POS0:
                        mism.append(rp - POS0)
                    rp += 1
                elif c == "^":
                    j = i + 1
                    while j < len(md) and md[j].isalpha():
                        j += 1
                    i = j; continue
                i = i + 1 if not c.isdigit() else i
            if num:
                pass
        tgt = out["mismatch_pos_alt"] if is_alt else out["mismatch_pos_ref"]
        for k in mism:
            tgt[k] += 1
    # fragment corroboration: group alt reads by fragment (query prefix / sameTemplateName)
    byname = collections.defaultdict(list)
    for r in out["alt_reads"]:
        byname[r["name"].replace("/", " ").rsplat if False else r["name"]].append(r)
    # simpler: count how many alt reads share identical reference_start (fragment stack)
    starts = collections.Counter(r["start"] for r in out["alt_reads"])
    out["alt_reads_share_start"] = dict(starts)
    out["alt_cycle_pos"] = sorted(out["alt_cycle_pos"])
    out["alt_rev_cycle_pos"] = sorted(out["alt_rev_cycle_pos"])
    out["cycle_frac_sorted"] = sorted(out["cycle_frac"])
    out["read_len_hist"] = dict(out["read_len_hist"])
    out["mismatch_pos_alt"] = {str(k): v for k, v in sorted(out["mismatch_pos_alt"].items())}
    out["mismatch_pos_ref_top"] = {str(k): v for k, v in sorted(out["mismatch_pos_ref"].items(), key=lambda kv: -kv[1])[:12]}
    return out

def main():
    res = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        res[label] = probe(bam, label)
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0232/custom_probe.json", "w") as fh:
        json.dump(res, fh, indent=2)
    for label in res:
        r = res[label]
        print(f"== {label} ==")
        print(" alt read count:", len(r["alt_reads"]))
        print(" alt cycle (1-based query idx):", r["alt_cycle_pos"])
        print(" reverse-read cycle-from-seq-start:",
              r["alt_rev_cycle_pos"])
        print(" cycle_frac:", r["cycle_frac_sorted"])
        print(" read lengths:", r["read_len_hist"])
        print(" alt starts:", r["alt_reads_share_start"])
        print(" alt-read window mismatch positions (offset from site):", r["mismatch_pos_alt"])
        print(" ref-read top window mismatch offsets:", r["mismatch_pos_ref_top"])
        for rr in r["alt_reads"]:
            print(f"  {rr['name']} rev={rr['rev']} bq={rr['bq']} mq={rr['mapq']} cyc={rr['cycle']}/{rr['qlen']} nm={rr['nm']} dup={rr['dup']} start={rr['start']} mate={rr['mate_start']} ctx={rr['ctx']}")

if __name__ == "__main__":
    main()