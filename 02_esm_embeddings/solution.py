#!/usr/bin/env python3
"""Assignment 2 - Protein language-model embeddings with ESM-2 (CPU only).

Loads the smallest ESM-2 model (esm2_t6_8M_UR50D, ~30 MB) from Hugging Face,
runs one forward pass per sequence, and prints a single fixed-length embedding
vector per protein (mean over residues of the last hidden layer). These vectors
are the input features for almost every modern protein-ML task: clustering,
similarity, property regression.

First run downloads the weights (~30 MB) once, then caches them. No GPU needed.

Run:
    python solution.py --fasta ../data/avGFP.fasta
    python solution.py --fasta ../data/avGFP.fasta --save emb.npy
"""
import argparse

import numpy as np
import torch
from transformers import AutoModel, AutoTokenizer

MODEL_NAME = "facebook/esm2_t6_8M_UR50D"


def read_fasta(path: str):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def main() -> None:
    ap = argparse.ArgumentParser(description="ESM-2 mean embeddings for each sequence.")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--save", help="Optional .npy path to save the embedding matrix.")
    args = ap.parse_args()

    torch.set_num_threads(max(1, torch.get_num_threads()))
    print(f"Loading {MODEL_NAME} on CPU (downloads once, ~30 MB) ...")
    tok = AutoTokenizer.from_pretrained(MODEL_NAME)
    model = AutoModel.from_pretrained(MODEL_NAME)
    model.eval()

    names, vectors = [], []
    for name, seq in read_fasta(args.fasta):
        enc = tok(seq, return_tensors="pt", truncation=True, max_length=1024)
        with torch.no_grad():
            out = model(**enc)
        # Drop the special <cls>/<eos> tokens, then mean over residues.
        hidden = out.last_hidden_state[0, 1:-1]
        vec = hidden.mean(dim=0).numpy()
        names.append(name)
        vectors.append(vec)
        print(f"{name:30s} embedding dim {vec.shape[0]}  "
              f"norm {np.linalg.norm(vec):.2f}  first5 {np.round(vec[:5], 3)}")

    if args.save and vectors:
        np.save(args.save, np.vstack(vectors))
        print(f"\nSaved {len(vectors)} x {vectors[0].shape[0]} matrix to {args.save}")


if __name__ == "__main__":
    main()
