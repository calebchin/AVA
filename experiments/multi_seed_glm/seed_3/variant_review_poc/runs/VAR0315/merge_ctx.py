import json
ev=json.load(open("evidence.json"))
ctx=json.load(open("VAR0315_context.json"))
def compact(rows):
    alts=[r for r in rows if r["is_alt"]]; refs=[r for r in rows if not r["is_alt"]]
    def stat(rs): return {"n":len(rs),"mean_off_consensus":round(sum(r["disagree"] for r in rs)/max(1,len(rs)),3),"max":max([r['disagree'] for r in rs],default=0),"n_ge2":sum(1 for r in rs if r['disagree']>=2)}
    return stat(alts), stat(refs)
ta, tr = compact(ctx["tumor"]); na, nr = compact(ctx["normal"])
ev["derived_extra"] = {
  "method": "custom copy: consensus-based off-consensus mismatch count per read within +/-12bp of chr19:21712231 (VAR0315_extractcontext.py ctx4.py); consensus per column from nofilter pileup",
  "tumor_alt_reads_off_consensus": ta,
  "tumor_ref_reads_off_consensus": tr,
  "normal_all_reads_off_consensus": nc if False else (na, nr),
  "normal_site_consensus": "G (42 reads, median BQ 42, 0 disagreements anywhere in +/-12bp window)",
  "tumor_site_counts_nofilter": "A=47, G=24",
  "interpretation": "no misalignment cluster around locus; alt reads carry essentially no additional mismatches beyond the variant itself"
}
json.dump(ev, open("evidence.json","w"), indent=2)
print("ok")
