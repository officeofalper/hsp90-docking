"""Before docking: does every structure's own ligand occupy the same site?

If a receptor's pocket were somewhere else, the shared docking box would be
over empty space and any failure would be an artefact of the setup rather
than of the conformation.
"""
import os

import numpy as np
from rdkit import Chem

import docking as D
from prep_receptors import LIGAND, REF_ID, RECEPTORS

AUY922 = "CCNC(=O)c1noc(c2cc(C(C)C)c(O)cc2O)c1c3ccc(CN4CCOCC4)cc3"


def reference_ligand():
    _, lig_pdb = D.split(REF_ID, LIGAND, chain="A")
    return D.ligand_from_pdb(lig_pdb, template_smiles=AUY922)


if __name__ == "__main__":
    cry = reference_ligand()
    ref = cry.GetConformer().GetPositions()
    ref_c = ref.mean(axis=0)
    centre, size = D.box_from_ligand(cry, padding=8.0)
    print(f"Referans ligand {LIGAND}: {cry.GetNumHeavyAtoms()} agir atom")
    print(f"Kutu merkezi {centre.round(2)}, boyut {size.round(1)}\n")
    print(f"{'yapi':<6} {'ligand':<6} {'hizalama':>9} {'merkez farki':>13} "
          f"{'kutuda':>10} {'medyan yakinlik':>16}")
    print("-" * 70)
    for pid, ch, lig, tan, note in RECEPTORS:
        rec_pdb, rms, _ = D.read_pdb(pid), None, None
        _, rms, _ = (None, 0.0, None) if pid == REF_ID else (None, None, None)
        from prep_receptors import build
        _, rms, _ = build(pid, ch)
        src = (D.read_pdb(pid) if pid == REF_ID
               else open(os.path.join(D.WORK, f"{pid}_fit.pdb")).readlines())
        xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                        for l in src if l.startswith("HETATM")
                        and l[17:20].strip() == lig and l[21] == ch
                        and l[76:78].strip() not in ("H",)])
        if not len(xyz):
            print(f"{pid:<6} {lig:<6}  LIGAND BULUNAMADI"); continue
        d = np.linalg.norm(xyz[:, None, :] - ref[None, :, :], axis=2).min(axis=1)
        inbox = int((np.abs(xyz - centre) <= size / 2).all(axis=1).sum())
        print(f"{pid:<6} {lig:<6} {rms:>8.2f}A {np.linalg.norm(xyz.mean(axis=0)-ref_c):>12.2f}A "
              f"{inbox:>5}/{len(xyz):<4} {np.median(d):>14.2f}A")
