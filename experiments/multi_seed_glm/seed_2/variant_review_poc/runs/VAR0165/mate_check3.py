import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 31087591
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0165/mates.json"

def snap(a):
    """Record everything we need from an alignment immediately (pysam reuses the object)."""
    site = None
    if a.query_sequence is not None:
        for q, p in a.get_aligned_pairs():
            if q is not None and p == POS0 and a.query_sequence is not None:
                site = dict(base=a.query_sequence[q].upper(),
                            bq=int(a.query_qualities[q]) if a.query_qualities else None)
    return dict(name=a.query_name, rev=a.is_reverse, read2=bool(a.is_read2),
                ref_start=int(a.reference_start), ref_end=int(a.reference_end),
                mapq=int(a.mapping_quality), insert=int(a.template_length),
                site=site)

res = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    byname = {}
    for aln in bam.fetch("chr5", POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        s = snap(aln)
        byname.setdefault(s["name"], []).append(s)
    rows = list(byname.values())
    # alt fragments: an alignment of the fragment carries C at site
    alt_frags = [rs for rs in rows if any(r["site"] and r["site"]["base"] == "C" for r in rs)]
    detail = []
    for rs in alt_frags:
        alt_read = next(r for r in rs if r["site"] and r["site"]["base"] == "C")
        others = [dict(read2=r["read2"], ref_start=r["ref_start"], ref_end=r["ref_end"],
                       spans_site=r["ref_start"] <= POS0 < r["ref_end"],
                       site_base=r["site"]["base"] if r["site"] else None,
                       site_bq=r["site"]["bq"] if r["site"] else None)
                  for r in rs if r is not alt_read]
        detail.append(dict(name=alt_read["name"], alt_read=dict(
            rev=alt_read["rev"], read2=alt_read["read2"], ref_start=alt_read["ref_start"],
            ref_end=alt_read["ref_end"], bq=alt_read["site"]["bq"],
            insert=alt_read["insert"]), others=others))
    res[tag] = dict(n_frags_on_site=len(rows), n_alt_frags=len(alt_frags),
                    n_alt_frags_with_mate_spanning=sum(
                        1 for d in detail if any(o["spans_site"] for o in d["others"])),
                    detail=detail)
    bam.close()
with open(OUT, "w") as fh:
    json.dump(res, fh, indent=2)
for tag in ("tumor", "normal"):
    r = res[tag]
    print(f"[{tag}] fragments_on_site={r['n_frags_on_site']} alt_fragments={r['n_alt_frags']} "
          f"alt_frags_with_mate_spanning_site={r['n_alt_frags_with_mate_spanning']}")
    for d in r["detail"]:
        print("   ALT frag", d["name"][:14], "alt_read=", d["alt_read"], "others=", d["others"])
