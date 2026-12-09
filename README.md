# protein-engineering-101

Entry-level, **CPU-only**, open-source protein engineering assignments you run
in the terminal. Three progressive tasks take you from basic sequence analysis
to scoring mutations with a protein language model — the same workflow used in
modern ML-guided protein design, shrunk to run on a laptop in seconds.

Everything here uses mainstream open-source tools:
[BioPython](https://biopython.org/),
[PyTorch](https://pytorch.org/),
[Hugging Face Transformers](https://huggingface.co/docs/transformers), and
Meta's [ESM-2](https://huggingface.co/facebook/esm2_t6_8M_UR50D) protein
language model (smallest 8M checkpoint, ~30 MB).

## The assignments

| # | Folder | What you learn | Needs download? |
|---|--------|----------------|-----------------|
| 1 | [`01_sequence_basics`](01_sequence_basics/) | Parse a FASTA; compute MW, pI, charge, hydropathy | no |
| 2 | [`02_esm_embeddings`](02_esm_embeddings/) | Turn a sequence into an ESM-2 embedding vector | ~30 MB, once |
| 3 | [`03_variant_scoring`](03_variant_scoring/) | Score point mutations zero-shot (variant effect) | reuses #2 |

Each folder has a `task.md` (the assignment, with stretch goals) and a working
`solution.py` reference.

## Setup

```bash
git clone https://github.com/Shresth1304/protein-engineering-101.git
cd protein-engineering-101
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

If `pip install torch` cannot find a wheel on your platform, use the official
CPU index once:

```bash
pip install torch --index-url https://download.pytorch.org/whl/cpu
```

## Quick start

```bash
# 1 — sequence properties (no download)
python 01_sequence_basics/solution.py --fasta data/avGFP.fasta

# 2 — embeddings (downloads the 30 MB model on first run)
python 02_esm_embeddings/solution.py --fasta data/avGFP.fasta

# 3 — score the classic EGFP mutations
python 03_variant_scoring/solution.py --fasta data/avGFP.fasta --mutations S65T,F64L,E222G
```

## Sample protein

`data/avGFP.fasta` is Green Fluorescent Protein (UniProt P42212), 238 residues —
the textbook model protein for engineering. Point any script at your own FASTA
with `--fasta`.

## Notes

- **CPU only.** The 8M ESM-2 model runs comfortably without a GPU. It is small,
  so individual mutation scores are noisy; the `task.md` stretch goals show how
  to step up to larger checkpoints once you are comfortable.
- **Verified.** All three `solution.py` scripts were run end-to-end on CPU
  before publishing.
- **Where to go next:** inverse folding with
  [ProteinMPNN](https://github.com/dauparas/ProteinMPNN) and structure
  prediction with [ESMFold](https://github.com/facebookresearch/esm) are the
  natural follow-ons once these three click.

## License

MIT — see [LICENSE](LICENSE).
