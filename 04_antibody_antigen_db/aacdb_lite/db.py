"""SQLite storage: one file, three tables, queryable from Python or the sqlite3 CLI."""
import sqlite3
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS entries (
    pdb_id TEXT PRIMARY KEY, title TEXT, method TEXT, resolution REAL, release_date TEXT
);
CREATE TABLE IF NOT EXISTS chains (
    pdb_id TEXT, chain_id TEXT, entity_id TEXT, role TEXT,
    description TEXT, organism TEXT, length INTEGER, sequence TEXT,
    PRIMARY KEY (pdb_id, chain_id)
);
CREATE TABLE IF NOT EXISTS complexes (
    complex_id TEXT PRIMARY KEY,          -- e.g. 1VFB_AB_C  (pdb _ antibody chains _ antigen chain)
    pdb_id TEXT, ab_type TEXT,            -- Fab/Fv | nanobody | scFv
    heavy_chain TEXT, light_chain TEXT, antigen_chain TEXT,
    antigen_name TEXT, antigen_organism TEXT, antibody_organism TEXT,
    n_paratope INTEGER, n_epitope INTEGER, buried_area REAL
);
CREATE TABLE IF NOT EXISTS interface_residues (
    complex_id TEXT, side TEXT,           -- paratope | epitope
    chain_id TEXT, resnum INTEGER, icode TEXT, resname TEXT,
    min_dist REAL, d_sasa REAL, by_distance INTEGER, by_sasa INTEGER
);
CREATE INDEX IF NOT EXISTS ix_res_complex ON interface_residues(complex_id);
"""


def connect(path: Path) -> sqlite3.Connection:
    con = sqlite3.connect(str(path))
    con.row_factory = sqlite3.Row
    con.executescript(SCHEMA)
    return con


def delete_entry(con, pdb_id: str) -> None:
    """Remove an entry so a rebuild never leaves duplicates."""
    ids = [r[0] for r in con.execute("SELECT complex_id FROM complexes WHERE pdb_id=?", (pdb_id,))]
    con.executemany("DELETE FROM interface_residues WHERE complex_id=?", [(i,) for i in ids])
    for table in ("complexes", "chains", "entries"):
        con.execute(f"DELETE FROM {table} WHERE pdb_id=?", (pdb_id,))
