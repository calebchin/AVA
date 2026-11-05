import sys, os, json, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr3", 188956628
POS0 = POS1 - 1
REF, ALT = "G", "T"
OUTD = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0159"

def md_mismatches(aln):
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None, None
    i = 0; out = []
    j = 0; num = ""
    while j < len(md):
        c = md[j]
        if c.isdigit():
            num += c; j += 1; continue
        if c.isalpha():
            if num:
                i += int(num); num = ""
            out.append(i); i += 1
            while j < len(md) and md[j].isalpha():
                j += 1
            continue
        if c == '^':
            j += 1
            while j < len(md) and md[j].isalpha():
                j += 1
            continue
        j += 1
    return len(out), out

def probe(bam, name):
    res = {"sample": name, "reads": []}
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None: continue
            seq = aln.query_sequence
            if seq is None: continue
            base = seq[qpos].upper()
            if base not in (REF, ALT): continue
            nm, mm_off = md_mismatches(aln)
            L = aln.query_length or len(seq)
            ctx = seq[max(0, qpos-12):qpos] + "[" + base + "]" + seq[qpos+1:qpos+13]
            res["reads"].append(dict(
                qname=aln.query_name, base=base, strand=("-" if aln.is_reverse else "+"),
                ref_start=int(aln.reference_start), cigar=aln.cigarstring, read_len=L,
                qpos=qpos, qpos_from_end=L-1-qpos,
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                mapq=int(aln.mapping_quality), nm_tag=nm, md_mm_offsets=mm_off,
                is_dup=aln.is_duplicate, is_sec=aln.is_secondary, is_supp=aln.is_supplementary,
                mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
                mate_rev=aln.mate_is_reverse, flag=aln.flag, read_context=ctx))
    return res

def run_sample(which, fn):
    path = os.path.join(OUTD, f"probe_{which}.json")
    if os.path.exists(path):
        with open(path) as fh: return json.load(fh)
    for attempt in range(5):
        try:
            bam = fn(); r = probe(bam, which); bam.close()
            with open(path, "w") as fh: json.dump(r, fh, indent=2)
            return r
        except Exception as e:
            print(f"attempt {attempt+1} for {which} failed: {e}", flush=True)
            time.sleep(5)
    raise RuntimeError(f"{which} failed after retries")

out = {}
out["tumor"] = run_sample("tumor", bam_access.open_tumor)
out["normal"] = run_sample("normal", bam_access.open_normal)

# summarize: ref-read variant-offset distribution in 20bp bins, split by strand
for s in ("tumor", "normal"):
    r = out[s]
    fwd, rev, alts = [], [], []
    for rd in r["reads"]:
        if rd["base"] == ALT: alts.append(rd)
        elif rd["strand"] == "+": fwd.append(rd["qpos"])
        else: rev.append(rd["qpos"])
    print(f"== {s}: alt reads: {len(alts)}")
    for a in sorted(alts, key=lambda x: (x["ref_start"], x["qname"])):
        print("  ", {k: a[k] for k in ("qname","strand","ref_start","read_len","qpos","qpos_from_end","bq","mapq","nm_tag","cigar","mate_start","mate_rev","is_dup","read_context")})
        print("      md mismatch offsets:", a["md_mm_offsets"])
    def bins(v):
        b = {}
        for o in v: b[o//20*20] = b.get(o//20*20, 0) + 1
        return dict(sorted(b.items()))
    print("   ref offset (from read start, fwd-strand ref reads) bins:", bins(fwd))
    print("   ref offset bins (fwd-coord, rev-strand ref reads) bins:", bins(rev))
