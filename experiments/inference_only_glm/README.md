# Inference-only experiment (no agent loop): GLM 5.3 Flash via Ollama, 5 seeds

One LLM call per variant per seed: no tools, no code execution. The extractor runs once outside
the model; its output is formatted compactly and pasted into the prompt.

  variants_unlabeled.csv     340 loci (no labels)
  features/<id>.json|.txt    raw extractor output / compact text given to the model (shared by all seeds)
  prompt_template.txt        same wording as the agentic sub-agent prompt, minus tool/workspace parts
  scripts/                   extract_all.py, format_features.py, run_inference.py, make_manifest.py
  seed_N/runs/<id>/          adjudication.json {reasoning_trace, verdict_object}, raw_response.json, prompt.txt
  seed_N/manifest.csv        per-seed manifest (from make_manifest.py)

Run:   ./run_seed.sh N [workers]        (N = 1..5; seeds can run concurrently)
Score: python3 ../AVA/evaluation/evaluate.py inference_only_glm/seed_N/runs --labels <LABELED.csv> --out-dir ../eval_inference_glm/seed_N
       (keep labels and scored outputs OUTSIDE this folder)

Notes: Ollama options = {"seed": N}; temperature and thinking are at the model defaults (thinking = max).
Invalid/unparseable output (or a transport error such as HTTP 502) is retried with the same seed, up to 4 attempts;
JSON wrapped in ```json fences is accepted. Every failed attempt is recorded in raw_response.json (prior_errors).
