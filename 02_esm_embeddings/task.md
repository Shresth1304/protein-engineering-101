# Assignment 2 — Protein language-model embeddings

**Goal:** turn a protein sequence into a fixed-length numeric vector using
**ESM-2**, Meta's open-source protein language model. These embeddings are the
feature input for most modern protein-ML tasks.

We use the smallest checkpoint, `esm2_t6_8M_UR50D` (~30 MB, 320-dim output), so
everything runs on a laptop CPU in seconds. The model is pulled from Hugging
Face on first run and cached.

## What to produce
A script that takes `--fasta` and prints one embedding vector per sequence
(mean of the final hidden layer over residues), with an optional `--save` to
write a NumPy matrix.

## Run the reference solution
```bash
pip install torch transformers numpy   # CPU build is fine
python solution.py --fasta ../data/avGFP.fasta
python solution.py --fasta ../data/avGFP.fasta --save gfp_emb.npy
```

Expect `embedding dim 320` for GFP.

## Stretch goals
- Embed several proteins and compute cosine similarity between them.
- Swap in a bigger checkpoint (`esm2_t12_35M_UR50D`) and compare.
- Use the per-residue embeddings (not the mean) as input to a simple classifier.

## Why it matters
A pretrained protein language model has already learned the "grammar" of
natural proteins from millions of sequences. Its embeddings let you do
similarity search, clustering and property prediction without training a model
from scratch.
