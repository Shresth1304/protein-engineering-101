"""aacdb_lite - a tiny, CPU-only antigen-antibody complex database builder.

Pipeline (mirrors how curated databases such as AACDB are built):
    fetch     download mmCIF structures from the RCSB PDB
    chains    classify each chain: antibody heavy / light / nanobody / antigen
    interface epitope + paratope residues (distance cutoff AND buried SASA)
    db        store complexes, chains and interface residues in SQLite
    cli       terminal entry point: python -m aacdb_lite <command>
"""
__version__ = "0.1.0"
