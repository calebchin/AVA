import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr9", 133438313, "A", "C"
p0 = POS - 1  # 0-based

out = {}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    info = {
        "pileup_strand": {},          # base -> [fwd, rev]
        "neighbor_pileup": {},        # offset -> {base: [fwd,rev]}
        "alt_reads": [],
        "ref_fwd_frac": None,
    }
    for r in fh.fetch(CHROM, p0 - 1, p0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pos = r.reference_start
        # walk CIGAR to find query offset at POS
        qoff = None
        refp = pos
        for op, ln in r.cigartuples:
            if op in (0, 7, 8):  # M/=/X consume both
                if refp <= p0 < refp + ln:
                    qoff = (p0 - refp) + sum(l for o, l in r.cigartuples[:r.cigartuples.index((op, ln))] if o in (0,1,7,8))
                    break
                refp += ln
            elif op == 1:
                pass
            elif op in (2, 3):
                if refp <= p0 < refp + ln:
                    break  # deletion at site
                refp += ln
            else:
                pass
        if qoff is None:
            continue
        base = seq[qoff].upper()
        strand = "+" if not r.is_reverse else "-"
        d = info["pileup_strand"].setdefault(base, [0, 0])
        d[0 if strand == "+" else 1] += 1
        # neighbors
        for off in (-2, -1, 1, 2):
            rp = p0 + off
            qi = None
            refp2 = pos
            acc = 0
            cur = None
            for op, ln in r.cigartuples:
                if op in (0, 7, 8):
                    if refp2 <= rp < refp2 + ln:
                        qi = acc + (rp - refp2)
                        break
                    refp2 += ln; acc += ln
                elif op == 1:
                    refp2 += ln if False else 0; acc += ln
                elif op in (2, 3):
                    refp2 += ln
            if qi is not None and qi < len(seq):
                b = seq[qi].upper()
                nd = info["neighbor_pileup"].setdefault(off, {})
                nd.setdefault(b, [0, 0])
                nd[b][0 if strand == "+" else 1] += 1
        if base == ALT:
            rec = {"strand": strand, "bq": int(qual[qoff]), "mapq": r.mapping_quality,
                   "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                   "start": r.reference_start,
                   "mate_start": r.next_reference_start if r.next_reference_id >= 0 else None,
                   "read_len": r.query_length,
                   "fragment": r.query_name}
            # both mates covering site?
            try:
                mate = fh.mate(r)
                rec["mate_same_site"] = bool(mate and not mate.is_unmapped and mate.reference_start <= p0 < mate.reference_end)
            except Exception:
                rec["mate_same_site"] = None
            if rec["mate_same_site"]:
                try:
                    m = fh.mate(r)
                    seqm = m.query_sequence
                    rec["mate_base"] = seqm[qoff].upper() if qoff < len(seqm) else None
                    rec["mate_bq"] = int(m.query_qualities[qoff]) if qoff < len(m.query_qualities) else None
                except Exception:
                    pass
            info["alt_reads"].append(rec)
    ref = info["pileup_strand"].get(REF, [0, 0])
    info["ref_fwd_frac_at_site"] = (ref[0] / sum(ref)) if sum(ref) else None
    out[name] = info

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0077/custom_context.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str)[:4000])
