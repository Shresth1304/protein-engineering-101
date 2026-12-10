#!/usr/bin/env bash
# End-to-end terminal pipeline: download -> build database -> summarise -> query -> export.
# Usage:  bash run_pipeline.sh [pdb_ids.txt]
set -euo pipefail
cd "$(dirname "$0")"
IDS="${1:-pdb_ids.txt}"

echo "== 1. Download structures + build the SQLite database =="
python3 -m aacdb_lite build --ids "$IDS"

echo; echo "== 2. Database summary =="
python3 -m aacdb_lite stats

echo; echo "== 3. Example query: lysozyme complexes at <= 2.5 A =="
python3 -m aacdb_lite query --antigen lysozyme --max-res 2.5

FIRST=$(python3 -c "import sqlite3; print(sqlite3.connect('aacdb_lite.sqlite').execute('SELECT complex_id FROM complexes LIMIT 1').fetchone()[0])")
echo; echo "== 4. Epitope / paratope of $FIRST =="
python3 -m aacdb_lite show "$FIRST"

echo "== 5. Export CSV + FASTA =="
python3 -m aacdb_lite export

# The database is plain SQLite, so the sqlite3 shell works too (if installed):
if command -v sqlite3 >/dev/null; then
  echo; echo "== 6. Raw SQL: largest interfaces =="
  sqlite3 -header -column aacdb_lite.sqlite \
    "SELECT complex_id, antigen_name, buried_area FROM complexes ORDER BY buried_area DESC LIMIT 5;"
fi
