#!/usr/bin/env python3
"""Assignment 1 - Sequence basics with BioPython (CPU only, no model download).

Reads a protein FASTA and reports the physicochemical properties an engineer
looks at first: length, molecular weight, theoretical pI, net charge, aromaticity,
instability index, and GRAVY (grand average of hydropathy). Also flags the most
hydrophobic 19-residue window, a quick proxy for a membrane-spanning / buried
stretch.

Run:
    python solution.py --fasta ../data/avGFP.fasta
"""
import argparse

from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis


def analyse(seq: str) -> None:
    # ProteinAnalysis cannot handle ambiguous/non-standard letters, so drop them.
    clean = "".join(c for c in seq.upper() if c in "ACDEFGHIKLMNPQRSTVWY")
    dropped = len(seq) - len(clean)
    pa = ProteinAnalysis(clean)

    print(f"Residues (standard) : {len(clean)}" + (f"  ({dropped} non-standard dropped)" if dropped else ""))
    print(f"Molecular weight    : {pa.molecular_weight():,.1f} Da")
    print(f"Theoretical pI      : {pa.isoelectric_point():.2f}")
    print(f"Net charge at pH 7  : {pa.charge_at_pH(7.0):+.2f}")
    print(f"Aromaticity         : {pa.aromaticity():.3f}")
    print(f"Instability index   : {pa.instability_index():.1f}  "
          f"({'unstable' if pa.instability_index() > 40 else 'stable'} in vitro, cutoff 40)")
    print(f"GRAVY (hydropathy)  : {pa.gravy():+.3f}  "
          f"({'overall hydrophobic' if pa.gravy() > 0 else 'overall hydrophilic'})")

    frac = pa.secondary_structure_fraction()
    print(f"Secondary-structure fraction  helix {frac[0]:.2f} / turn {frac[1]:.2f} / sheet {frac[2]:.2f}")

    # Most hydrophobic sliding window (Kyte-Doolittle, window 19).
    window = 19
    if len(clean) >= window:
        scores = pa.protein_scale(_kd(), window, edge=1.0)
        peak = max(range(len(scores)), key=lambda i: scores[i])
        print(f"Most hydrophobic {window}-mer starts at residue {peak + 1} "
              f"(KD {scores[peak]:+.2f}): {clean[peak:peak + window]}")


def _kd() -> dict:
    """Kyte-Doolittle hydropathy scale."""
    return {
        "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5,
        "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
        "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
        "Y": -1.3, "V": 4.2,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Report protein physicochemical properties.")
    ap.add_argument("--fasta", required=True, help="Path to a protein FASTA file.")
    args = ap.parse_args()

    for record in SeqIO.parse(args.fasta, "fasta"):
        print(f"\n>>> {record.id}  {record.description[len(record.id):].strip()}")
        analyse(str(record.seq))
    print()


if __name__ == "__main__":
    main()
