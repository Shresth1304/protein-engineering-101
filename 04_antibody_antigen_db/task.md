# Assignment 4 — Build a mini antigen-antibody complex database

**Goal:** rebuild, at laptop scale, the pipeline behind curated structural
databases of antigen-antibody complexes (such as AACDB or SAbDab): pull
structures from the PDB, work out which chain is the antibody and which is the
antigen, compute the **epitope** (antigen residues at the interface) and the
**paratope** (antibody residues at the interface), and store it all in a
database you can query from the terminal.

## Folder structure

```
04_antibody_antigen_db/
├── task.md              ← this file
├── pdb_ids.txt          ← input: one PDB ID per line (edit me)
├── run_pipeline.sh      ← terminal: whole pipeline in one command
├── solution.py          ← same CLI as `python -m aacdb_lite`
├── aacdb_lite/          ← the Python package
│   ├── fetch.py         ← 1. download mmCIF files from RCSB
│   ├── chains.py        ← 2. metadata + classify chains (heavy / light / antigen)
│   ├── interface.py     ← 3. epitope & paratope (distance + buried SASA)
│   ├── db.py            ← 4. SQLite schema
│   ├── build.py         ← glue: one structure → database rows
│   └── cli.py           ← terminal commands: build / stats / query / show / export
├── structures/          ← (generated) cached .cif files
├── aacdb_lite.sqlite    ← (generated) the database
└── exports/             ← (generated) CSV tables + chains.fasta
```

## Run it

```bash
bash run_pipeline.sh                 # everything, using pdb_ids.txt
```

Or step by step:

```bash
python -m aacdb_lite build                       # download + build (~30 s for 9 entries)
python -m aacdb_lite stats                       # counts, mean epitope size, residue composition
python -m aacdb_lite query --antigen lysozyme --max-res 2.5
python -m aacdb_lite query --type nanobody
python -m aacdb_lite show 1VFB_BA_C              # residue-level epitope + paratope
python -m aacdb_lite export                      # CSV + FASTA into exports/
sqlite3 aacdb_lite.sqlite "SELECT * FROM complexes LIMIT 5;"   # raw SQL
```

A complex ID reads `PDB_<heavy><light>_<antigen>`, e.g. `1VFB_BA_C` = heavy
chain B + light chain A bound to antigen chain C. Nanobodies have no light
chain: `1MEL_A_L`.

## How each step works

1. **Fetch.** Downloads `https://files.rcsb.org/download/<ID>.cif.gz`. Files are
   cached, so re-runs are offline.
2. **Classify chains.** Antibody variable domains carry conserved framework
   motifs: heavy chains `W[VIFAL][RK][QKR] … WG.G`, light chains
   `W[YFL][QLH]Q … FG.G`. Heavy chains with no light chain in the entry are
   treated as nanobodies (VHH). Heavy and light chains are paired by contact count.
   Protein chains that touch an antibody are antigens. Species and names come
   from the mmCIF entity records.
3. **Interface.** Two common definitions are computed and both are kept:
   - *distance*: any heavy atom within 4.0 Å of the partner (`--cutoff`)
   - *buried SASA*: residue loses > 1 Å² of solvent-accessible surface on
     binding (`--min-dsasa`, Shrake-Rupley in BioPython)
   In `show` output, `D` means distance, `S` means SASA and `DS` means both.
4. **Crystal-packing filter.** Crystals pack copies against each other. An
   antibody is kept for an antigen chain only if its contact count is at least
   50 % of that antigen's best partner.

## Things to look at
- `show` any complex. How many residues are `S` but not `D`? Why does the SASA
  definition give a bigger epitope?
- `stats` lists the epitope residue composition. Which residues dominate, and
  why are charged and polar residues so common on epitopes?
- Rebuild with `--cutoff 5.0` and compare epitope sizes.

## Stretch goals
- **Scale up.** Export PDB IDs from SAbDab or an RCSB "antibody" search into
  `pdb_ids.txt` and build a few hundred entries.
- **Proper numbering.** Replace the regex classifier with
  [ANARCI](https://github.com/oxpig/ANARCI) (IMGT/Kabat numbering). Then label
  every paratope residue by CDR (H1–H3, L1–L3) and measure how much of the
  paratope is CDR-H3.
- **Redundancy.** Cluster antigens by sequence identity (e.g. MMseqs2) and keep
  one representative per antibody/antigen pair.
- **Annotation QC.** Curated databases fix wrong species and name labels in PDB
  entries. Flag entries whose two antibody chains report different organisms.
- **Non-protein antigens.** Haptens, glycans and nucleic acids are skipped now.
  Add ligand contacts.
- **Web view.** Put a small Flask or Streamlit search page over the SQLite file.

## Why it matters
Epitope and paratope tables are the training data for epitope prediction,
antibody design and developability models. A curated, residue-level table is
the starting point for any ML project on antibodies.
