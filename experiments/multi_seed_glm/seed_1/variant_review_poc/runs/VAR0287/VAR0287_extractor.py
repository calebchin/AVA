"""VAR0287 custom features (my modified copy; supersede pass fixed the insertion-shift bug):
- cigar-walk based base calling at the locus (robust to indels)
- reference trinucleotide context (deamination/CpG check)
- per-real-alt-read mismatch offsets vs consensus (indel-free reads only)
"""
import sys, json, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr4", 46701462  # 0-based
out = {}

def cigar_walk_base(read, pos0):
    ref = read.reference_start
    qi = 0
    if read.cigartuples:
        for op, ln in read.cigartuples:
            if op in (0, 7, 8):
                if ref <= pos0 < ref + ln:
                    return read.query_sequence[qi + (pos0 - ref)], read.query_qualities[qi + (pos0 - ref)]
                ref += ln; qi += ln
            elif op in (1, 4):
                qi += ln
            elif op in (2, 3):
                if ref <= pos0 < ref + ln:
                    return None, None
                ref += ln
    return None, None

def consensus_context(bam, half=2, tries=5):
    counts = {off: {} for off in range(-half, half + 1)}
    for attempt in range(tries):
        try:
            for read in bam.fetch(CHROM, POS - half, POS + half + 1):
                if (read.is_unmapped or read.is_secondary or read.is_supplementary
                        or read.is_duplicate):
                    continue
                base, bq = cigar_walk_base(read, POS + off) if False else (None, None)
            break
        except OSError:
            time.sleep(2)
    # simple version: only primary non-indel-spanning reads, walk per offset
    for attempt in range(tries):
        try:
            for read in bam.fetch(CHROM, POS - half * 4, POS + half * 4 + 1):
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                    continue
                for off in range(-half, half + 1):
                    base, bq = cigar_walk_base(read, POS + off)
                    if base is None:
                        counts[off].setdefault("DEL", 0); counts[off]["DEL"] += 1
                    else:
                        counts[off][base] = counts[off].get(base, 0) + 1
            return {off: dict(sorted(c.items(), key=lambda kv: -kv[1])) for off, c in counts.items()}
        except OSError:
            time.sleep(2)
    return {"error": "remote fetch failed after retries"}

def position_detail(bam):
    ref_c = alt_t = other = 0
    flag_counts = {}
    alt_reads = []
    for read in bam.fetch(CHROM, POS, POS + 1):
        if read.is_unmapped:
            continue
        key = "dup" if read.is_duplicate else "sec" if read.is_secondary else "supp" if read.is_supplementary else "primary"
        if key != "primary":
            flag_counts[key] = flag_counts.get(key, 0) + 1
            continue
        base, bq = cigar_walk_base(read, POS)
        if base is None:
            other += 1  # deletion/N spanning site
            continue
        if base == "C":
            ref_c += 1
        elif base == "T":
            alt_t += 1
            alt_reads.append({
                "strand": "-" if read.is_reverse else "+",
                "bq": bq,
                "mapq": read.mapping_quality,
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "cigar": read.cigarstring,
                "start": read.read_start if hasattr(read, "read_start") else read.reference_start,
                "mate_start": read.next_reference_start,
                "tlen": read.template_length,
                "proper_pair": bool(read.is_proper_pair),
                "dup": bool(read.is_duplicate),
            })
        else:
            other += 1 if False else 0
    return {"ref_C": ref_c, "alt_T": alt_t, "other_or_del": other, "flag_counts": flag_counts, "alt_reads": alt_reads}

def alt_mismatch_offsets(bam, win=40, tries=5):
    """Consensus over primary non-indel reads (full read spans), then per-real-alt-read mismatches."""
    import collections
    ref = {}
    for attempt in range(tries):
        try:
            for read in bam.fetch(CHROM, POS - win, POS + win + 1):
                if (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate):
                    continue
                if read.cigartuples and any(op in (1, 2) for op, _ in read.cigartuples):
                    continue  # skip indel-bearing reads (zip-shift safety; they are few)
                for rpos, q in zip(read.get_reference_positions(full_length=True), read.query_sequence):
                    if rpos is not None:
                        ref.setdefault(rpos, collections.Counter())[q.upper()] += 1
            break
        except OSError:
            if attempt == tries - 1:
                return {"error": "remote fetch failed after retries"}
            time.sleep(2)
    pseudo = {p: c.most_common(1)[0][0] for p, c in ref.items()}
    detail = []
    for read in bam.fetch(CHROM, POS, POS + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        base, bq = cigar_walk_base(read, POS)
        if base != "T" or (bq or 0) < 20:
            continue
        mism = [r - POS for r, q in zip(read.get_reference_positions(full_length=True), read.query_sequence)
                if r in pseudo and q.upper() != pseudo[r]]
        detail.append({
            "strand": "-" if read.is_reverse else "+",
            "bq": bq, "mapq": read.mapping_quality,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "n_local_mismatch": len(mism),
            "mismatch_offsets": sorted(mism),
            "start": read.reference_start,
            "mate_start": read.next_reference_start,
        })
    return detail

tumor, normal = open_tumor(), open_normal()

def safe(fn, *a, **kw):
    for attempt in range(5):
        try:
            return fn(*a, **kw)
        except (OSError, ValueError) as e:
            if attempt == 4:
                return {"error": str(e)}
            time.sleep(2)

out["method_note"] = "cigar-walk base calling; indel-bearing reads excluded from consensus to avoid query-index shift false alt calls"
out["context"] = {"tumor_consensus": safe(consensus_context, tumor), "normal_consensus": safe(consensus_context, normal)}
out["tumor_detail"] = safe(position_detail, tumor)
out["normal_detail"] = safe(position_detail, normal)
out["tumor_alt_mismatch_detail"] = safe(alt_mismatch_offsets, tumor)
out["normal_alt_mismatch_detail"] = safe(alt_mismatch_offsets, normal)

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0287/evidence.json"
with open(path) as f:
    ev = json.load(f)
ev["custom_features_v2"] = out
ev.pop("custom_features", None)
with open(path, "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(out, indent=2))