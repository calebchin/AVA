import json
P = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0311/evidence.json"
d = json.load(open(P))
d["custom_derived_md"] = {
  "note": "Derived via custom probes (custom_probe.py, custom_probe2.py) using bam_access; MD tag + read geometry per alt read.",
  "changes_made": "No extractor modification; added two supplemental probes reading MD tags, read lengths, softclip, mate positions for every read carrying the alt base, and ref-read mismatch background.",
  "tumor_alt_reads_md": [
    {"ref_start":57955917,"read_len":110,"md":"109A0","interp":"alt base is offset 109/110 = the FINAL base of the read; its only mismatch","mapq":49,"softclip":0},
    {"ref_start":57955960,"read_len":80,"md":"66A12C0","interp":"80bp read (vs ~150bp typical); 2 mismatches (A@66=variant, C@78 2bp from 3' end); both in last 14 bases","mapq":50,"softclip":0},
    {"ref_start":57955977,"read_len":58,"md":"11T37A8","interp":"58bp read with 3 mismatches (T@11, A@49=variant 8bp from end, ...); heavy mismatch burden","mapq":40,"softclip":0},
    {"ref_start":57956009,"read_len":53,"md":"17A20","interp":"53bp read, 15bp softclip, MAPQ18, extra mismatch at offset 17","mapq":18,"softclip":15}
  ],
  "normal_alt_reads_md": [
    {"ref_start":57955987,"read_len":45,"md":"11C27A5","interp":"45bp read with 2 mismatches; variant A@39 is 5bp from read end","mapq":40,"softclip":0}
  ],
  "tumor_ref_read_background": "Ref reads are ~150bp, MD='150' etc., NM=0, MAPQ 48-60; alt-read read lengths 110/80/58/53 and 45 (normal) vs typical 150 -> all alt support from anomalously short, degraded reads.",
  "background_error_reads_in_ref": [
    {"sample":"tumor","ref_start":57955891,"md":"101T34","note":"ref read with an end-proximal T error at offset 101/138"},
    {"sample":"tumor","ref_start":57955943,"md":"106A41","note":"ref read with an end-proximal A error at offset 106/148"}
  ],
  "typical_read_len_ref": "~128-151bp"
}
json.dump(d, open(P,"w"), indent=2)
print("ok")
