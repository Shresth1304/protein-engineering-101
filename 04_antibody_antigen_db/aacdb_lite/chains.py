"""Read entry metadata from an mmCIF file and classify every protein chain.

Classification is a transparent sequence heuristic (no external tools):
conserved framework motifs of antibody variable domains.

    heavy (VH) : FR2 'W[VIFAL][RK][QKR]'   and FR4 'WG.G'
    light (VL) : FR2 'W[YFL][QLH]Q'   and FR4 'FG.G'

A structure with heavy-like chains but no light chain is treated as a
single-domain antibody (nanobody / VHH). Any other protein chain that touches
an antibody is a candidate antigen. Production databases use HMM numbering
(ANARCI); see task.md for that upgrade.
"""
import re
from dataclasses import dataclass, field

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

HEAVY_FR2 = re.compile(r"W[VIFAL][RK][QKR]")
HEAVY_FR4 = re.compile(r"WG.G")
LIGHT_FR2 = re.compile(r"W[YFL][QLH]Q")
LIGHT_FR4 = re.compile(r"FG.G")


@dataclass
class Chain:
    chain_id: str
    entity_id: str
    description: str
    organism: str
    sequence: str
    role: str = "other"  # heavy | light | heavy+light (scFv) | antigen | other


@dataclass
class Entry:
    pdb_id: str
    title: str = ""
    method: str = ""
    resolution: float | None = None
    release_date: str = ""
    chains: dict[str, Chain] = field(default_factory=dict)


def _as_list(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _clean(text: str) -> str:
    return "" if text in (None, "?", ".") else str(text).strip()


def classify_sequence(seq: str, description: str = "") -> str:
    """Return heavy / light / heavy+light / other for one chain sequence."""
    if len(seq) < 70:  # too short for a variable domain (peptides -> antigen candidates)
        return "other"
    # Scan the sequence window by window so an scFv (VH-linker-VL) shows both.
    heavy = bool(HEAVY_FR2.search(seq) and HEAVY_FR4.search(seq))
    light = bool(LIGHT_FR2.search(seq) and LIGHT_FR4.search(seq))
    # FR2 must come before FR4 within ~110 residues to count as one V domain.
    heavy = heavy and _ordered(seq, HEAVY_FR2, HEAVY_FR4)
    light = light and _ordered(seq, LIGHT_FR2, LIGHT_FR4)
    if heavy and light:
        return "heavy+light"
    if heavy:
        return "heavy"
    if light:
        return "light"
    return "other"


def _ordered(seq: str, first: re.Pattern, second: re.Pattern) -> bool:
    for m1 in first.finditer(seq):
        for m2 in second.finditer(seq, m1.end()):
            if 40 <= m2.start() - m1.start() <= 110:
                return True
    return False


def read_entry(cif_path, pdb_id: str) -> Entry:
    d = MMCIF2Dict(str(cif_path))
    entry = Entry(pdb_id=pdb_id.upper())
    entry.title = _clean(_as_list(d.get("_struct.title"))[0] if d.get("_struct.title") else "")
    entry.method = ";".join(_as_list(d.get("_exptl.method")))
    for key in ("_refine.ls_d_res_high", "_em_3d_reconstruction.resolution", "_reflns.d_resolution_high"):
        vals = [v for v in _as_list(d.get(key)) if _clean(v)]
        if vals:
            try:
                entry.resolution = float(vals[0])
                break
            except ValueError:
                pass
    dates = _as_list(d.get("_pdbx_audit_revision_history.revision_date"))
    entry.release_date = dates[0] if dates else ""

    descriptions = dict(zip(_as_list(d.get("_entity.id")), _as_list(d.get("_entity.pdbx_description"))))
    organisms: dict[str, str] = {}
    for prefix, col in (("_entity_src_gen", "pdbx_gene_src_scientific_name"),
                        ("_entity_src_nat", "pdbx_organism_scientific"),
                        ("_pdbx_entity_src_syn", "organism_scientific")):
        for eid, org in zip(_as_list(d.get(f"{prefix}.entity_id")), _as_list(d.get(f"{prefix}.{col}"))):
            if _clean(org):
                organisms.setdefault(eid, _clean(org))

    for eid, ptype, strands, seq in zip(_as_list(d.get("_entity_poly.entity_id")),
                                        _as_list(d.get("_entity_poly.type")),
                                        _as_list(d.get("_entity_poly.pdbx_strand_id")),
                                        _as_list(d.get("_entity_poly.pdbx_seq_one_letter_code_can"))):
        if "polypeptide" not in ptype:
            continue  # skip DNA/RNA/sugar polymers
        seq = re.sub(r"\s+", "", seq)
        desc = _clean(descriptions.get(eid, ""))
        role = classify_sequence(seq, desc)
        for cid in strands.split(","):
            entry.chains[cid.strip()] = Chain(cid.strip(), eid, desc, organisms.get(eid, ""), seq, role)
    return entry
