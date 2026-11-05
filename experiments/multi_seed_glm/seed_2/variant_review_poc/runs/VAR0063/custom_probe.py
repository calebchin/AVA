"""Custom probe for VAR0063: template independence, cycle position, mate/overlap check.

Differences vs shared extractor: adds query_name, mate alignment start, whether the
alt base falls on the first or last sequenced cycle of the read, and full read-level
context (neighbouring mismatches) for alt reads. Read-only otherwise.
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import json
import bam_access

CHROM, POS0, REF, ALT = "chr11", 1873866, "A", "G"


import time


def probe(bam, label, tries=6):
    for attempt in range(tries):
        try:
            out = _probe_once(bam, label)
            if attempt:
                print(f"[retry ok] {label} attempt {attempt + 1}")
            return out
        except Exception as e:  # transient remote-stream failures retry
            print(f"[retry] {label} attempt {attempt + 1}: {e}")
            time.sleep(3)
    raise RuntimeError(f"probe failed after {tries} attempts: {label}")


def _probe_once(bam, label):
    out = {"label": label, "alt_reads": [], "ref_reads": []}
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            qpos = None
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.query_sequence is None:
                continue
            for qp, rp in aln.get_aligned_pairs(matches_only=False):
                if rp == POS0 and qp is not None:
                    qpos = qp
                    break
            if qpos is None:
                continue  # deletion/skip at target
            base = aln.query_sequence[qpos].upper()
            if base not in (REF, ALT):
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            cycle_first = qpos == 0
            cycle_last = qpos == qlen - 1
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            rec = dict(
                qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                is_rev=aln.is_reverse, read1=aln.is_read1, read2=aln.is_read2,
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                qpos=qpos, qlen=qlen, first_cycle=cycle_first, last_cycle=cycle_last,
                mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0
                            else None),
                pair_same_frag=(aln.next_reference_start is not None and
                                aln.is_proper_pair),
            )
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            out["alt_reads" if base == ALT else "ref_reads"].append(rec)
    return out


def main():
    report = {}
    for bam, label, key in ((bam_access.open_tumor(), "tumor", "tumor"),
                            (bam_access.open_normal(), "normal", "normal")):
        p = probe(bam, label)
        alts = p["alt_reads"]
        names = [r["qname"] for r in alts]
        qnames_unique = len(set(names))
        # unique templates: pair reads whose names match and are read1/read2 of each other
        templates = {r["qname"] for r in alts}
        p["n_alt"] = len(alts)
        p["n_unique_qnames"] = qnames_unique
        p["n_unique_templates"] = len(templates)
        p["unique_ref_starts_alt"] = sorted({r["ref_start"] for r in alts})
        report[key] = p
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/"
              "variant_review_poc/runs/VAR0063/custom_probe.json", "w") as f:
        json.dump(report, f, indent=2)
    for key in ("tumor", "normal"):
        p = report[key]
        print(f"== {key}: alt={p['n_alt']} unique_qnames={p['n_unique_qnames']} "
              f"templates={p['n_unique_templates']} starts={p['unique_ref_starts_alt']}")
        for r in p["alt_reads"]:
            print("   ", json.dumps(r))


if __name__ == "__main__":
    main()