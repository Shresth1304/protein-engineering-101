#!/usr/bin/env python3
"""Assignment 3 - Scoring point mutations with ESM-2 (CPU only).

This is the heart of ML-guided protein engineering: given a wild-type sequence,
predict whether a point mutation is likely tolerated. We use the "masked-marginal"
score - for mutation A->B at position i:

    score = log P(B | context) - log P(A | context)

A positive score means the model prefers the mutant over the wild type at that
site (often correlated with neutral/beneficial); a strongly negative score
flags a likely-destabilising mutation. This is exactly the quantity used in the
ESM-1v / ESM-2 zero-shot variant-effect benchmarks.

Run (score a few GFP mutations):
    python solution.py --fasta ../data/avGFP.fasta --mutations S65T,F64L,E222G

Mutation format is <wildtype><1-based position><mutant>, e.g. S65T.
"""
import argparse

import torch
from transformers import AutoModelForMaskedLM, AutoTokenizer

MODEL_NAME = "facebook/esm2_t6_8M_UR50D"


def read_first_fasta(path: str):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                seq.append(line)
    return name, "".join(seq)


def main() -> None:
    ap = argparse.ArgumentParser(description="ESM-2 masked-marginal mutation scores.")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--mutations", required=True,
                    help="Comma-separated, e.g. S65T,F64L,E222G (1-based positions).")
    args = ap.parse_args()

    name, wt = read_first_fasta(args.fasta)
    print(f"Wild type: {name}  ({len(wt)} residues)\n")

    print(f"Loading {MODEL_NAME} on CPU (downloads once, ~30 MB) ...")
    tok = AutoTokenizer.from_pretrained(MODEL_NAME)
    model = AutoModelForMaskedLM.from_pretrained(MODEL_NAME)
    model.eval()

    mutations = [m.strip() for m in args.mutations.split(",") if m.strip()]

    print(f"\n{'mutation':10s} {'score':>8s}   interpretation")
    print("-" * 48)
    for mut in mutations:
        wt_aa, pos, mut_aa = mut[0], int(mut[1:-1]), mut[-1]
        if not 1 <= pos <= len(wt):
            print(f"{mut:10s} {'--':>8s}   position out of range")
            continue
        if wt[pos - 1] != wt_aa:
            print(f"{mut:10s} {'--':>8s}   wild type at {pos} is {wt[pos - 1]}, not {wt_aa}")
            continue

        # Mask the target position and read the model's distribution there.
        masked = wt[:pos - 1] + tok.mask_token + wt[pos:]
        enc = tok(masked, return_tensors="pt", truncation=True, max_length=1024)
        mask_idx = (enc["input_ids"][0] == tok.mask_token_id).nonzero(as_tuple=True)[0].item()
        with torch.no_grad():
            logits = model(**enc).logits[0, mask_idx]
        logp = torch.log_softmax(logits, dim=-1)
        score = (logp[tok.convert_tokens_to_ids(mut_aa)]
                 - logp[tok.convert_tokens_to_ids(wt_aa)]).item()

        verdict = ("model prefers mutant" if score > 0.5
                   else "likely tolerated" if score > -2
                   else "likely destabilising")
        print(f"{mut:10s} {score:>8.2f}   {verdict}")
    print()


if __name__ == "__main__":
    main()
