"""Epitope / paratope residues from a 3-D structure.

Two standard definitions, both computed, so you can compare them:
  * distance : any heavy atom within `cutoff` Angstrom of the partner (default 4.0)
  * buried SASA : residue loses > `min_dsasa` A^2 of solvent-accessible surface
    when the partner is present (Shrake-Rupley, as in BioPython)
"""
from collections import defaultdict
from dataclasses import dataclass

from Bio.PDB import NeighborSearch
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model


@dataclass
class ResidueHit:
    chain_id: str
    resnum: int
    icode: str
    resname: str
    min_dist: float | None = None
    d_sasa: float = 0.0
    by_distance: bool = False
    by_sasa: bool = False


def _protein_atoms(chain):
    """Heavy atoms of standard/modified amino-acid residues (no water, ligands, H)."""
    for res in chain:
        if res.id[0] == "W" or "CA" not in res:
            continue
        for atom in res:
            if atom.element not in ("H", "D"):
                yield atom


def _key(res):
    return (res.get_parent().id, res.id[1], res.id[2].strip())


def contact_count(model, chains_a, chains_b, cutoff=4.0) -> int:
    """Number of residue pairs in contact between two chain groups."""
    atoms_b = [a for c in chains_b for a in _protein_atoms(model[c])]
    if not atoms_b:
        return 0
    ns = NeighborSearch(atoms_b)
    pairs = set()
    for c in chains_a:
        for atom in _protein_atoms(model[c]):
            for other in ns.search(atom.coord, cutoff):
                pairs.add((_key(atom.get_parent()), _key(other.get_parent())))
    return len(pairs)


def _sub_model(model, chain_ids):
    """A fresh Structure holding copies of the given chains (protein heavy atoms only)."""
    s, m = Structure("sub"), Model(0)
    s.add(m)
    for cid in chain_ids:
        ch = model[cid].copy()
        for res in list(ch):
            if res.id[0] == "W" or "CA" not in res:
                ch.detach_child(res.id)
                continue
            for atom in list(res):
                if atom.element in ("H", "D"):
                    res.detach_child(atom.id)
        m.add(ch)
    return s


def _residue_sasa(structure):
    ShrakeRupley().compute(structure, level="R")
    return {_key(r): r.sasa for r in structure.get_residues()}


def interface(model, ab_chains, ag_chains, cutoff=4.0, min_dsasa=1.0):
    """Return (paratope, epitope, buried_area) for an antibody vs antigen chain group."""
    hits: dict[tuple, ResidueHit] = {}

    def hit(res):
        k = _key(res)
        if k not in hits:
            hits[k] = ResidueHit(k[0], k[1], k[2], res.get_resname())
        return hits[k]

    # 1) distance definition
    ab_atoms = [a for c in ab_chains for a in _protein_atoms(model[c])]
    ns = NeighborSearch(ab_atoms)
    for c in ag_chains:
        for atom in _protein_atoms(model[c]):
            for other in ns.search(atom.coord, cutoff):
                d = float(atom - other)
                for h in (hit(atom.get_parent()), hit(other.get_parent())):
                    h.by_distance = True
                    h.min_dist = d if h.min_dist is None else min(h.min_dist, d)

    # 2) buried-SASA definition
    complex_sasa = _residue_sasa(_sub_model(model, list(ab_chains) + list(ag_chains)))
    index = {_key(r): r for c in list(ab_chains) + list(ag_chains) for r in model[c]}
    alone = {**_residue_sasa(_sub_model(model, ab_chains)), **_residue_sasa(_sub_model(model, ag_chains))}
    buried = 0.0
    for k, s_alone in alone.items():
        delta = s_alone - complex_sasa.get(k, s_alone)
        if delta > min_dsasa:
            buried += delta
            h = hit(index[k])
            h.d_sasa, h.by_sasa = round(delta, 1), True
    for k, h in hits.items():
        if not h.by_sasa and k in alone:
            h.d_sasa = round(max(0.0, alone[k] - complex_sasa.get(k, alone[k])), 1)

    side = defaultdict(list)
    for h in sorted(hits.values(), key=lambda h: (h.chain_id, h.resnum, h.icode)):
        side["paratope" if h.chain_id in ab_chains else "epitope"].append(h)
    # buried area of the interface = half the total SASA lost by both sides
    return side["paratope"], side["epitope"], round(buried / 2, 1)
