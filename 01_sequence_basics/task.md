# Assignment 1 — Sequence basics

**Goal:** read a protein FASTA and compute the properties a protein engineer
checks first. No machine-learning model, no download — pure BioPython. This is
your warm-up.

## What to produce
A script that takes `--fasta` and prints, per sequence:
- length, molecular weight, theoretical pI
- net charge at pH 7
- aromaticity, instability index, GRAVY (hydropathy)
- the most hydrophobic sliding window (Kyte–Doolittle)

## Run the reference solution
```bash
pip install biopython
python solution.py --fasta ../data/avGFP.fasta
```

## Check yourself
For GFP you should see MW ≈ 26,900 Da and pI ≈ 5.7. Those are the published
values — if your numbers match, your parsing and cleaning are correct.

## Stretch goals
- Add a `--ph` flag and plot net charge across pH 2–12 (a titration curve).
- Report the amino-acid composition and flag over-represented residues.
- Handle a multi-FASTA and rank sequences by predicted stability.

## Why it matters
Molecular weight, pI and hydropathy decide how you express, purify and store a
protein. Getting these right from sequence alone is step zero of any
engineering campaign.
