# Custom read-level views for VAR0015 (chr20:63405816 G>A)
# Uses the shared read-only bam_access helper; writes nothing outside this dir.
import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import collections
from pysam import AlignmentFile
try:
    from bam_access import open_tumor, open_normal
except ModuleNotFoundError:
    import importlib.util
    spec = importlib.util.spec_from_file_location("bam_access", "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts/bam_access.py")
    bam_access = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bam_access)
    open_tumor, open_normal = bam_access.open_tumor, bam_access.open_normal

CHROM, POS_1B = "chr20", 63405816
POS0 = POS_1B - 1
REF, ALT = "G", "A"
OUT = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    rec = {}
    # reference sequence context around the locus (from the BAM's reference itself)
    try:
        refseq = bam.fetch(CHROM, POS0 - 60, POS0 + 60)
        # fetch returns reads; use the file's reference via get_reference if available
    except Exception:
        pass
    # read lengths and pileup in a +/-30bp window
    win_reads = list(bam.fetch(CHROM, POS0 - 30, POS0 + 31))
    lens = [r.query_length for r in win_reads if not r.is_secondary and not r.is_supplementary]
    rec["read_len"] = {"min": min(lens), "median": st.median(lens), "max": max(lens)} if lens else None
    # per-position mismatch counts within window (only reads spanning position)
    mismatch_by_pos = {}
    alt_reads = []
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate and False:
            continue
        if r.is_unmapped:
            continue
        matches = r.get_aligned_pairs(matches_only=True)
        pos_at = None
        for qpos, rpos in matches:
            if rpos == POS0:
                pos_at = (qpos, rpos)
                break
        if pos_at is None:
            continue
        qpos, _ = pos_at
        base = r.query_sequence[qpos].upper()
        rec_entry = {
            "qname": r.query_name,
            "base": base,
            "is_reverse": r.is_reverse,
            "bq": r.query_qualities[qpos],
            "mapq": r.mapping_quality,
            "qpos_from_left": qpos,
            "dist_from_read_end": min(qpos, r.query_length - 1 - qpos),
            "read_len": r.query_length,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "is_duplicate": r.is_duplicate,
            "mate_info": None,
        }
        try:
            mate = r.next_reference_start
            mstart = mate
            rec_entry["mate_pos"] = mstart
        except Exception:
            pass
        # distance of this base from nearest read end in full-read coords
        if base == ALT:
            alt_reads.append(rec_entry)
        # base id for window mismatch counting: include in window loop only if within window
        if POS0 - 30 <= POS0 <= POS0 + 30:
            pass
        rec.setdefault("reads", []).append(rec_entry)
    # window mismatch scan (per position, primary reads): count non-ref bases in +/-20bp
    counts = collections.defaultdict(collections.Counter)
    for r in bam.fetch(CHROM, POS0 - 20, POS0 + 20):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            if POS0 - 20 <= rpos <= POS0 + 20:
                counts[rpos][r.query_sequence[qpos].upper()] += 1
    rec["window_counts"] = {str(p): dict(c) for p, c in sorted(counts.items())}
    start_counts = collections.Counter(x["qname"] for x in rec.get("reads", []))
    rec["alt_reads"] = alt_reads
    # alt-fragment pairing: distinct start positions
    rec["alt_qnames"] = [a["qname"] for a in alt_reads]
    OUT[name] = rec
    bam.close()

# summarize
for name, rec in OUT.items():
    alts = rec["alt_reads"]
    print(f"--- {name} ---")
    print("read_len:", rec["read_len"])
    print("n_alt_reads:", len(alts))
    for a in alts:
        print("  ", a)
    print("alt qnames distinct:", len(set(rec["alt_qnames"])), "of", len(rec["alt_qnames"]))
    # window: nonref bases per position near locus
    wc = rec.get("window_counts", {})
    for p, c in sorted(wc.items(), key=lambda kv: abs(int(kv[0]) - POS0)):
        total = sum(c.values())
        nonref = total - c.get(ref_base_for(p), 0) if False else None
    # just print the +/-5bp around the locus
    for p in range(POS0 - 5, POS0 + 6):
        if str(p) in wc:
            print(f"  win {int(p)+1}: {dict(wc[str(p)])}")

def ref_base_for(p):
    return None