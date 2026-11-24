"""Recount the pocket-fit clash, this time including the site waters that were
kept in each receptor. The original count read only ATOM records, so it measured
protein-only overlap while docking saw protein + waters. If the mechanism claim
survives only because waters were excluded, it is not a finding."""
import json, os
import numpy as np
import docking as D
from prep_receptors import RECEPTORS, build
from check_site import reference_ligand

HARD = 2.5

def heavy(path, waters):
    out = []
    for l in open(path):
        if l[76:78].strip() == "H":
            continue
        if l.startswith("ATOM"):
            out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        elif waters and l.startswith("HETATM") and l[17:20].strip() == "HOH":
            out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(out)

cry = reference_ligand()
lig = np.array([cry.GetConformer().GetAtomPosition(i)
                for i, a in enumerate(cry.GetAtoms()) if a.GetAtomicNum() > 1])
old = {r["pdb"]: r for r in json.load(open(os.path.join(D.FIG, "results.json")))["fit"]}
rows = []
print(f"{'pdb':6} {'T':>6} {'protein':>8} {'+water':>7} {'minD':>6}  docking RMSD")
for pid, chain, own, tan, note in RECEPTORS:
    rec_pdb, _, _ = build(pid, chain)
    n_p = int((np.linalg.norm(lig[:, None, :] - heavy(rec_pdb, False)[None], axis=2).min(1) < HARD).sum())
    d_w = np.linalg.norm(lig[:, None, :] - heavy(rec_pdb, True)[None], axis=2).min(1)
    n_w = int((d_w < HARD).sum())
    rows.append({"pdb": pid, "tan": tan, "clash_protein": n_p, "clash_with_water": n_w,
                 "min_dist": round(float(d_w.min()), 2)})
    print(f"{pid:6} {tan:6.3f} {n_p:8d} {n_w:7d} {d_w.min():6.2f}")
json.dump(rows, open(os.path.join(D.FIG, "clash_with_water.json"), "w"), indent=1)
