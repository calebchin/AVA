#!/usr/bin/env python
"""VAR0237 third view (my workdir): MD-tag mismatch fingerprint of the reads at
and around the candidate site, to tell whether the 6 T-supporting reads are
locally misaligned (mismatch cluster) or cleanly aligned.  Uses the shared
bam_access helper read-only.  MD/CIGAR come from the BAM itself, no FASTA needed.
"""
import json, re, sys, time

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr20"
POS1 = 29359345
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0237/VAR0237_md.json"


def get_tag(aln, tag, default=None):
    try:
        return aln.get_tag(tag)
    except KeyError:
        return default


def md_mismatch_positions(read1_pos, cigar, md, refseq_len_cap=100000):
    """Return list of 1-based reference positions of mismatches implied by MD."""
    if md is None or cigar is None:
        return None
    pos = read1_pos  # 0-based ref start of first aligned base
    toks = re.findall(r"(\d+|[A-Z]+|\^[A-Z]+)", md)
    mism = []
    try:
        ops = cigar
        ci = 0
        # walk CIGAR to align MD tokens with ref consumption
        for tok in toks:
            if tok.isdigit():
                pos += int(tok)
            elif tok.startswith("^"):
                pos += len(tok) - 1
            else:  # mismatch letters, could be multi
                for ch in tok:
                    mism.append(pos + 1)  # 1-based
                    pos += 1
        return mism
    except Exception:
        return None


def retry(fn, tries=8, pause=10):
    last = None
    for attempt in range(1, tries + 1):
        try:
            return fn()
        except Exception as e:
            last = e
            print(f"[retry {attempt}/{tries}] {type(e).__name__}: {e}", file=sys.stderr)
            time.sleep(pause)
    raise last


def load_reads(bam, pos0, pos0_end):
    rows = {}
    for aln in bam.fetch(CHROM, pos0, pos0_end):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or aln.is_unmapped:
            continue
        md = get_tag(aln, "MD")
        rows[aln.query_name] = dict(
            mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
            ref_start=int(aln.reference_start),
            cigartuples=aln.cigartuples, md=md,
            nm=get_tag(aln, "NM"),
        )
    return rows


def main():
    out = dict(locus=f"{CHROM}:{POS1}")
    bt = bam_access.open_tumor()
    # site reads (target column)
    def site():
        rows = []
        for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                             max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                rows.append(dict(qname=a.query_name, base=a.query_sequence[pr.query_position].upper(),
                                 bq=int(a.query_qualities[pr.query_position]) if a.query_qualities else None,
                                 mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                                 ref_start=int(a.reference_start), nm=get_tag(a, "NM"),
                                 md=get_tag(a, "MD"), ciga=a.cigartuples))
        return rows
    site_rows = retry(site)
    for r in site_rows:
        r["md_mism"] = md_mismatch_positions(r["ref_start"], r["ciga"], r["md"])
        r["ciga"] = None  # drop big tuples from output
    out["tumor_site"] = site_rows

    # ref-read baseline: MQ<20 and NM>=3 counts among the 38 G-called reads
    ref_rows = [r for r in site_rows if r["base"] == "G"]
    out["ref_baseline"] = dict(
        n=len(ref_rows), mq_lt20=sum(1 for r in ref_rows if r["mapq"] < 20),
        mq0=sum(1 for r in ref_rows if r["mapq"] == 0),
        nm_ge3=sum(1 for r in ref_rows if r["nm"] is not None and r["nm"] >= 3),
        nm_ge2=sum(1 for r in ref_rows if r["nm"] is not None and r["nm"] >= 2),
        md_mism_ge2=sum(1 for r in ref_rows if r["md_mism"] is not None and len(r["md_mism"]) >= 2))

    # window reads at +/-10bp to characterize the local subpopulation and the
    # 29359346 "other" cluster
    def window_reads():
        return load_reads(bt, POS0 - 10, POS0 + 11)
    win = retry(window_reads)
    for r in win.values():
        r["cigartuples"] = None
        r["md_mism"] = md_mismatch_positions(r["ref_start"], r["cigartuples"], r["md"])
    out["window_md"] = {k: v["md_mism"] for k, v in sorted(win.items())}
    bt.close()
    bn = bam_access.open_normal()
    def nsite():
        rows = []
        for col in bn.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                             max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                rows.append(dict(qname=a.query_name, base=a.query_sequence[pr.query_position].upper(),
                                 mapq=int(a.mapping_quality), nm=get_tag(a, "NM"), md=get_tag(a, "MD")))
        return rows
    nrows = retry(nsite)
    for r in nrows:
        r["md_mism"] = md_mismatch_positions(POS0, None, r["md"])
    nr = [r for r in nrows if r["base"] == "G"]
    out["normal_ref_baseline"] = dict(n=len(nr), mq_lt20=sum(1 for r in nr if r["mapq"] < 20),
                                      nm_ge3=sum(1 for r in nr if r["nm"] is not None and r["nm"] >= 3),
                                      md_mism_ge2=sum(1 for r in nr if r["md_mism"] is not None and len(r["md_mism"]) >= 2))
    bn.close()
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print(json.dumps({k: out[k] for k in ("ref_baseline", "normal_ref_baseline")}, indent=2))
    print("alt read MD mismatch positions:")
    for r in site_rows:
        if r["base"] == "T":
            print(" T", r["qname"], "mapq=%s nm=%s" % (r["mapq"], r["nm"]), "mism@ref:", r["md_mism"])


if __name__ == "__main__":
    main()