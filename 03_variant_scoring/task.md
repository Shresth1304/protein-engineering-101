# Assignment 3 — Scoring mutations (zero-shot variant effect)

**Goal:** the core loop of ML-guided protein engineering — predict whether a
point mutation is likely tolerated, *without any lab data*, using ESM-2.

For a mutation A→B at position *i*, the **masked-marginal** score is:

```
score = log P(B | sequence context) − log P(A | sequence context)
```

- **positive** → the model prefers the mutant (often neutral or beneficial)
- **strongly negative** → likely destabilising

This is the exact quantity behind the ESM-1v / ESM-2 zero-shot benchmarks.

## What to produce
A script that takes `--fasta` (wild type) and `--mutations S65T,F64L,...`
(1-based `<wt><pos><mut>`) and prints a score per mutation.

## Run the reference solution
```bash
pip install torch transformers        # CPU build is fine
python solution.py --fasta ../data/avGFP.fasta --mutations S65T,F64L,E222G
```

## Try this
`S65T` and `F64L` are the famous mutations that created **EGFP** (enhanced GFP).
A good model should *not* penalise them. With the tiny 8M model you will see
them score as tolerated or preferred — a real-world sanity check. The small
model is noisy on individual sites; a larger checkpoint sharpens the signal.

## Stretch goals
- Scan every position with every amino acid and output a full mutation
  heat-map (a "deep mutational scan" in silico).
- Rank a list of candidate mutations and pick the top 10 to "test".
- Compare 8M vs 35M vs 150M model scores on the same mutations.

## Why it matters
Wet-lab mutagenesis is slow and expensive. A zero-shot score lets you triage
thousands of candidate mutations on a laptop and spend bench time only on the
promising ones.
