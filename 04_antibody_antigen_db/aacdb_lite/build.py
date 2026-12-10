"""Turn one mmCIF file into database rows."""
from Bio.PDB import MMCIFParser

from . import db
from .chains import read_entry
from .interface import contact_count, interface

PAIR_MIN_CONTACTS = 10     # residue pairs needed to call a VH/VL pair
ANTIGEN_MIN_CONTACTS = 5   # residue pairs needed to call a chain an antigen
# Crystals pack neighbouring copies against each other. For each antigen chain keep
# only antibodies whose contact count is at least this fraction of its best partner,
# so lattice contacts are dropped but genuine two-antibody "sandwich" complexes stay.
RELATIVE_CONTACTS = 0.5


def antibody_units(model, entry):
    """Group antibody chains into units: (heavy, light) pairs, nanobodies, scFvs."""
    present = {c.id for c in model}
    roles = {cid: ch.role for cid, ch in entry.chains.items() if cid in present}
    heavy = [c for c, r in roles.items() if r == "heavy"]
    light = [c for c, r in roles.items() if r == "light"]
    units = [("scFv", c, "") for c, r in roles.items() if r == "heavy+light"]
    free_light = set(light)
    for h in heavy:
        scored = sorted(((contact_count(model, [h], [l]), l) for l in free_light), reverse=True)
        if scored and scored[0][0] >= PAIR_MIN_CONTACTS:
            free_light.discard(scored[0][1])
            units.append(("Fab/Fv", h, scored[0][1]))
        elif not light:
            units.append(("nanobody", h, ""))
    return units


def build_entry(con, cif_path, pdb_id, cutoff=4.0, min_dsasa=1.0) -> int:
    """Parse, classify, compute interfaces and store. Returns number of complexes."""
    entry = read_entry(cif_path, pdb_id)
    model = next(iter(MMCIFParser(QUIET=True).get_structure(pdb_id, str(cif_path))))
    present = {c.id for c in model}

    units = antibody_units(model, entry)
    ab_chain_ids = {c for _, h, l in units for c in (h, l) if c}
    candidates = [c for c, ch in entry.chains.items()
                  if c in present and c not in ab_chain_ids and ch.role == "other"]

    complexes = []
    for ag in candidates:
        scored = [(contact_count(model, [c for c in (h, l) if c], [ag], cutoff), ab_type, h, l)
                  for ab_type, h, l in units]
        best = max((n for n, *_ in scored), default=0)
        for n, ab_type, h, l in scored:
            if n >= ANTIGEN_MIN_CONTACTS and n >= RELATIVE_CONTACTS * best:
                complexes.append((ab_type, h, l, ag))
                entry.chains[ag].role = "antigen"

    db.delete_entry(con, entry.pdb_id)
    con.execute("INSERT INTO entries VALUES (?,?,?,?,?)",
                (entry.pdb_id, entry.title, entry.method, entry.resolution, entry.release_date))
    con.executemany("INSERT INTO chains VALUES (?,?,?,?,?,?,?,?)", [
        (entry.pdb_id, c.chain_id, c.entity_id, c.role, c.description, c.organism, len(c.sequence), c.sequence)
        for c in entry.chains.values()])

    for ab_type, h, l, ag in complexes:
        ab = [c for c in (h, l) if c]
        paratope, epitope, area = interface(model, ab, [ag], cutoff, min_dsasa)
        cid = f"{entry.pdb_id}_{h}{l}_{ag}"
        agc, hc = entry.chains[ag], entry.chains[h]
        con.execute("INSERT INTO complexes VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                    (cid, entry.pdb_id, ab_type, h, l, ag, agc.description, agc.organism,
                     hc.organism, len(paratope), len(epitope), area))
        con.executemany("INSERT INTO interface_residues VALUES (?,?,?,?,?,?,?,?,?,?)", [
            (cid, side, r.chain_id, r.resnum, r.icode, r.resname,
             None if r.min_dist is None else round(r.min_dist, 2), r.d_sasa, int(r.by_distance), int(r.by_sasa))
            for side, rows in (("paratope", paratope), ("epitope", epitope)) for r in rows])
    con.commit()
    return len(complexes)
