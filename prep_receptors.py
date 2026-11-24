"""Build one comparable receptor per HSP90 N-terminal domain structure.

Every structure is superposed onto 2VCI first, so one docking box serves them all.
Cofactors (ADP, magnesium) and the bound inhibitor are removed everywhere.

ONE DELIBERATE DEPARTURE FROM THE SIRT2 PROTOCOL: the site waters are kept.
HSP90 binds resorcinol inhibitors through a conserved water network -- in 2VCI
a phenol oxygen of AUY922 hydrogen-bonds to a water that bridges to Asp93,
Gly97 and Thr184, the canonical recognition triad. Stripping the waters, as the
SIRT2 study did, removes the anchor: re-docking AUY922 into its own crystal then
returns 6.29 A instead of 0.86 A. The control has to pass before any comparison
means anything, so waters within WATER_CUTOFF of the reference ligand are kept.

The cost is a confound, stated plainly in the README: each receptor keeps its
own waters, so structures differ in water placement as well as in protein
conformation, and water positions are themselves shaped by the ligand that was
bound when the structure was solved.
"""
import os

import numpy as np

import docking as D

REF_ID, REF_CHAIN, LIGAND = "2VCI", "A", "2GJ"

# pdb, chain, its own ligand, Tanimoto to AUY922 (Morgan r=2, 1024 bits), note
RECEPTORS = [
    ("2VCI", "A", "2GJ", 1.000, "AUY922 itself (reference, 2.00 A)"),
    ("2VCJ", "A", "2EQ", 0.797, "chloro analogue of AUY922 (2.50 A)"),
    ("2XJX", "A", "XJX", 0.359, "onalespib, resorcinol isoindoline (1.66 A)"),
    ("2BSM", "A", "BSM", 0.333, "resorcinylic pyrazole amide (2.05 A)"),
    ("2CCS", "A", "4BH", 0.169, "small pyrazole resorcinol (1.79 A)"),
    ("2FWZ", "A", "H71", 0.137, "PU-H71, purine (2.10 A)"),
    ("1BYQ", "A", "ADP", 0.090, "ADP + Mg, the natural ligand (1.50 A)"),
    ("1YET", "A", "GDM", 0.076, "geldanamycin, macrocyclic (1.90 A)"),
]


WATER_CUTOFF = 6.0          # angstroms from any reference-ligand heavy atom


def _xyz(line):
    return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])


def protein_and_site_water(src_lines, chain, ref_xyz):
    keep = [l for l in src_lines if l.startswith("ATOM") and l[21] == chain
            and l[16] in (" ", "A")]
    keep += [l for l in src_lines if l.startswith("HETATM")
             and l[17:20].strip() == "HOH"
             and np.linalg.norm(_xyz(l) - ref_xyz, axis=1).min() < WATER_CUTOFF]
    return keep


def build(pdb_id, chain, ref_xyz=None):
    """Superpose onto the reference, then keep the protein chain and site waters."""
    os.makedirs(D.WORK, exist_ok=True)
    if ref_xyz is None:
        from check_site import reference_ligand
        ref_xyz = reference_ligand().GetConformer().GetPositions()
    if pdb_id == REF_ID:
        lines, rms, n = D.read_pdb(pdb_id), 0.0, None
    else:
        fit, rms, n = D.superpose(pdb_id, chain, REF_ID, REF_CHAIN,
                                  os.path.join(D.WORK, f"{pdb_id}_fit.pdb"))
        lines = open(fit).readlines()
    kept = protein_and_site_water(lines, chain, ref_xyz)
    out = os.path.join(D.WORK, f"rec_{pdb_id}.pdb")
    open(out, "w").write("".join(kept) + "END\n")
    n_wat = sum(1 for l in kept if l.startswith("HETATM"))
    return out, rms, n_wat


if __name__ == "__main__":
    from check_site import reference_ligand
    ref_xyz = reference_ligand().GetConformer().GetPositions()
    for pid, ch, lig, tan, note in RECEPTORS:
        p, rms, nw = build(pid, ch, ref_xyz)
        q = D.prepare_receptor(p)
        print(f"{pid} (T={tan:.3f}): Ca RMSD {rms:.2f} A, {nw:2d} site waters "
              f"-> {os.path.basename(q)}")
