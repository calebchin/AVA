"""Supplementary custom view for VAR0157 chr15:50509430 C>G.

Adds to the shared extractor output: full per-read identity for all reads at the
locus (name, mate info, fragment grouping, read position of each mismatch),
neighbor-context mismatch check (+/-50bp) across all reads, and the same quick
counts in the normal. Derived from bam_access.open_tumor()/open_normal().
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr15", 50509430, "C", "G"
POS0 = POS - 1  # 0-based
WINDOW = 50
out = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}

def read_view(read):
    """Per-read mismatch map within +/-WINDOW of POS."""
    mm = []
    qpos = None
    rp = read.reference_start
    qi = 0
    for op, ln in read.cigartuples or []:
        if op in (0, 7, 8):  # M/=/X consume both
            if rp <= POS0 < rp + ln:
                off = POS0 - rp
                qpos = qi + off
            # mismatch scan in window
            if rp + ln >= POS0 - WINDOW and rp <= POS0 + WINDOW:
                rseq = read.reference_sequence if hasattr(read, "reference_sequence") else None
                for j in range(ln):
                    gp = rp + j
                    if POS0 - WINDOW <= gp <= POS0 + WINDOW and gp != POS0:
                        b = read.query_sequence[qi + j]
                        r = ref_base(gp)
                        if r and b != "N" and b != r:
                            mm.append({"pos": gp + 1, "base": b, "ref": r})
            rp += ln
            qi += ln
        elif op == 1:  # I
            # insertions before the variant
            if rp and POS0 - WINDOW <= rp <= POS0 + WINDOW:
                pass
            qi += ln
        elif op in (2, 3):  # D/N consume ref
            if rp <= POS0 <= rp + ln - 1:
                mm.append({"pos": rp + 1, "type": "D", "len": ln})
            rp += ln
        elif op == 4:
            qi += ln
        elif op == 5:
            pass
    return qpos, mm

def get_reference(bam, chrom, start0, end0):
    return list(bam.fetch_reference(chrom, start0, end0).upper())

tum = bam_access.open_tumor()
# cache reference bases around the locus from the BAM's embedded reference
ref_region = dict()
it_ref = tum.pileup(CHROM, POS0 - WINDOW, POS0 + WINDOW + 1, truncate=False, stepper="nofilter")
# use pysam reference via fastq region: simpler — use tum.fetch and getref? AlignmentFile has 'get_reference_sequence'
try:
    refseq = tum.get_reference_sequence()
except Exception:
    refseq = None
# Use pileup's reference info instead: build ref bases via 'reference' per pileup column
col_ref = {}
for col in tum.pileup(CHROM, POS0 - WINDOW, POS0 + WINDOW + 1, stepper="nofilter", min_base_quality=0):
    col_ref[col.reference_pos] = col.reference_base if hasattr(col, "reference_base") else None

def ref_base(pos0):
    return col_ref.get(pos0)

rows = []
frag_starts = {}
for read in tum.fetch(CHROM, POS0 - WINDOW, POS0 + WINDOW + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        rows.append({"name": read.query_name, "flag_skip": True})
        continue
    if not (read.reference_start <= POS0 < read.reference_end):
        continue
    qpos, mm = read_view(read)
    altb = read.query_sequence[qpos] if qpos is not None else None
    bq = read.query_qualities[qpos] if qpos is not None else None
    key = (read.reference_start, read.flag & 0x40, read.flag & 0x80)
    rows.append({
        "name": read.query_name,
        "flag": read.flag,
        "start": read.reference_start,
        "end": read.reference_end,
        "strand": "-" if read.is_reverse else "+",
        "mapq": read.mapping_quality,
        "nm": read.get_tag("NM") if read.has_tag("NM") else None,
        "base_at_pos": altb,
        "bq_at_pos": int(bq) if bq is not None else None,
        "qpos_of_base": qpos,
        "dist_to_left_end": qpos if qpos is not None else None,
        "dist_to_right_end": (read.query_length - 1 - qpos) if qpos is not None else None,
        "other_mm_in_window": mm,
        "mate_start": read.next_reference_start,
        "dup": read.is_duplicate,
    })
    if altb == ALT:
        frag_starts.setdefault((read.reference_start, read.next_reference_start), []).append(read.query_name)

out["pileup_counts"] = {}
for samp, opener in (("tumor", lambda: tum), ("normal", bam_access.open_normal)):
    bam = opener()
    cnt = {"ref": 0, "alt": 0, "other": 0, "fwd": 0, "rev": 0, "alt_fwd": 0, "alt_rev": 0, "depth": 0}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, stepper="nofilter", min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for rd in col.pileups:
            if rd.is_del or rd.is_refskip:
                continue
            q = rd.alignment.query_sequence[rd.query_position]
            cnt["depth"] += 1
            if q == REF:
                cnt["ref"] += 1
            elif q == ALT:
                cnt["alt"] += 1
            else:
                cnt["other"] += 1
            if rd.alignment.is_reverse:
                cnt["rev"] += 1
                if q == ALT: cnt["alt_rev"] += 1
            else:
                cnt["fwd"] += 1
                if q == ALT: cnt["alt_fwd"] += 1
        break
    out["pileup_counts"][samp] = cnt

out["tumor_reads_at_locus"] = rows
out["alt_fragments_est"] = [{"key": list(k), "reads": v} for k, v in frag_starts.items()]
out["alt_read_names"] = [r["name"] for r in rows if r.get("base_at_pos") == ALT]

# reference base sanity
out["ref_base_from_bam"] = ref_base(POS0)

print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0157/evidence_custom.json", "w") as f:
    json.dump(out, f, indent=1)