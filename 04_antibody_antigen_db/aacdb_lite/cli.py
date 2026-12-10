"""Terminal interface:  python -m aacdb_lite <command> [options]

    fetch   --ids pdb_ids.txt                 download mmCIF files
    build   --ids pdb_ids.txt                 fetch (if needed) + build the database
    stats                                     summary of what is in the database
    query   [--antigen TEXT] [--organism TEXT] [--type Fab/Fv|nanobody|scFv] [--max-res 3.0]
    show    COMPLEX_ID                        list epitope + paratope residues
    export  --out-dir exports                 CSV tables + FASTA of every chain
"""
import argparse
import csv
import sys
from pathlib import Path

from . import db
from .build import build_entry
from .fetch import fetch, read_id_list

HERE = Path(__file__).resolve().parent.parent


def cmd_fetch(args):
    for pdb_id in read_id_list(args.ids):
        try:
            print(f"{pdb_id}  ->  {fetch(pdb_id, args.cif_dir)}")
        except RuntimeError as exc:
            print(f"WARNING {exc}", file=sys.stderr)


def cmd_build(args):
    con = db.connect(args.db)
    ids = read_id_list(args.ids)
    total = 0
    for i, pdb_id in enumerate(ids, 1):
        try:
            path = fetch(pdb_id, args.cif_dir)
            n = build_entry(con, path, pdb_id, args.cutoff, args.min_dsasa)
            total += n
            print(f"[{i}/{len(ids)}] {pdb_id}: {n} antigen-antibody complex(es)")
        except Exception as exc:  # one bad entry must not stop a long build
            print(f"[{i}/{len(ids)}] {pdb_id}: SKIPPED ({exc})", file=sys.stderr)
    print(f"\nDone: {total} complexes from {len(ids)} entries  ->  {args.db}")


def _print_rows(rows, columns):
    rows = [[("" if r[c] is None else str(r[c])) for c in columns] for r in rows]
    widths = [max([len(c)] + [len(r[i]) for r in rows]) for i, c in enumerate(columns)]
    print("  ".join(c.ljust(w) for c, w in zip(columns, widths)))
    print("  ".join("-" * w for w in widths))
    for r in rows:
        print("  ".join(v.ljust(w) for v, w in zip(r, widths)))


def cmd_stats(args):
    con = db.connect(args.db)
    one = lambda sql: con.execute(sql).fetchone()[0]
    print(f"Entries       : {one('SELECT COUNT(*) FROM entries')}")
    print(f"Complexes     : {one('SELECT COUNT(*) FROM complexes')}")
    print(f"Mean epitope  : {one('SELECT ROUND(AVG(n_epitope),1) FROM complexes')} residues")
    print(f"Mean paratope : {one('SELECT ROUND(AVG(n_paratope),1) FROM complexes')} residues")
    print(f"Mean buried   : {one('SELECT ROUND(AVG(buried_area),0) FROM complexes')} A^2 per side\n")
    _print_rows(con.execute("SELECT ab_type, COUNT(*) n FROM complexes GROUP BY ab_type ORDER BY n DESC"),
                ["ab_type", "n"])
    print()
    _print_rows(con.execute("SELECT antigen_organism, COUNT(*) n FROM complexes "
                            "GROUP BY antigen_organism ORDER BY n DESC"), ["antigen_organism", "n"])
    print("\nEpitope amino-acid composition (top 10):")
    _print_rows(con.execute("SELECT resname, COUNT(*) n FROM interface_residues WHERE side='epitope' "
                            "GROUP BY resname ORDER BY n DESC LIMIT 10"), ["resname", "n"])


def cmd_query(args):
    con = db.connect(args.db)
    sql = ("SELECT c.complex_id, c.ab_type, c.antigen_name, c.antigen_organism, e.resolution, "
           "c.n_epitope, c.n_paratope, c.buried_area FROM complexes c JOIN entries e USING (pdb_id) WHERE 1=1")
    params = []
    if args.antigen:
        sql += " AND c.antigen_name LIKE ?"; params.append(f"%{args.antigen}%")
    if args.organism:
        sql += " AND c.antigen_organism LIKE ?"; params.append(f"%{args.organism}%")
    if args.type:
        sql += " AND c.ab_type = ?"; params.append(args.type)
    if args.max_res:
        sql += " AND e.resolution <= ?"; params.append(args.max_res)
    if args.pdb:
        sql += " AND c.pdb_id = ?"; params.append(args.pdb.upper())
    _print_rows(con.execute(sql + " ORDER BY e.resolution", params),
                ["complex_id", "ab_type", "antigen_name", "antigen_organism", "resolution",
                 "n_epitope", "n_paratope", "buried_area"])


def cmd_show(args):
    con = db.connect(args.db)
    c = con.execute("SELECT * FROM complexes WHERE complex_id=?", (args.complex_id,)).fetchone()
    if c is None:
        sys.exit(f"No complex {args.complex_id}. Try: python -m aacdb_lite query")
    print(f"{c['complex_id']}: {c['ab_type']} (H={c['heavy_chain']} L={c['light_chain'] or '-'}) "
          f"vs {c['antigen_name']} [{c['antigen_organism']}] chain {c['antigen_chain']}\n")
    for side in ("epitope", "paratope"):
        rows = con.execute("SELECT * FROM interface_residues WHERE complex_id=? AND side=? "
                           "ORDER BY chain_id, resnum", (args.complex_id, side)).fetchall()
        print(f"{side.upper()} ({len(rows)} residues; D = within cutoff, S = buried SASA)")
        _print_rows([{**dict(r), "res": f"{r['resname']}{r['resnum']}{r['icode']}",
                      "def": ("D" if r["by_distance"] else "") + ("S" if r["by_sasa"] else "")}
                     for r in rows], ["chain_id", "res", "min_dist", "d_sasa", "def"])
        print()


def cmd_export(args):
    con = db.connect(args.db)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for table in ("entries", "chains", "complexes", "interface_residues"):
        cur = con.execute(f"SELECT * FROM {table}")
        with open(args.out_dir / f"{table}.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow([d[0] for d in cur.description])
            w.writerows(cur)
    with open(args.out_dir / "chains.fasta", "w") as fh:
        for r in con.execute("SELECT * FROM chains WHERE role != 'other'"):
            fh.write(f">{r['pdb_id']}_{r['chain_id']} role={r['role']} {r['description']}\n{r['sequence']}\n")
    print(f"Wrote CSV tables and chains.fasta to {args.out_dir}/")


def main(argv=None):
    p = argparse.ArgumentParser(prog="aacdb_lite", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--db", type=Path, default=HERE / "aacdb_lite.sqlite", help="SQLite database file")
    p.add_argument("--cif-dir", type=Path, default=HERE / "structures", help="where mmCIF files are cached")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("fetch"); s.add_argument("--ids", type=Path, default=HERE / "pdb_ids.txt")
    s.set_defaults(func=cmd_fetch)
    s = sub.add_parser("build"); s.add_argument("--ids", type=Path, default=HERE / "pdb_ids.txt")
    s.add_argument("--cutoff", type=float, default=4.0, help="contact distance in Angstrom")
    s.add_argument("--min-dsasa", type=float, default=1.0, help="buried SASA threshold in A^2")
    s.set_defaults(func=cmd_build)
    sub.add_parser("stats").set_defaults(func=cmd_stats)
    s = sub.add_parser("query")
    s.add_argument("--antigen"); s.add_argument("--organism"); s.add_argument("--pdb")
    s.add_argument("--type", choices=["Fab/Fv", "nanobody", "scFv"])
    s.add_argument("--max-res", type=float)
    s.set_defaults(func=cmd_query)
    s = sub.add_parser("show"); s.add_argument("complex_id"); s.set_defaults(func=cmd_show)
    s = sub.add_parser("export"); s.add_argument("--out-dir", type=Path, default=HERE / "exports")
    s.set_defaults(func=cmd_export)

    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
