"""
Does the ligand-similarity rule found on SIRT2 transfer to HSP90?

The SIRT2 study (github.com/officeofalper/sirt-docking) ended with a rule:
when choosing among co-crystal structures of a target, prefer the one whose
bound ligand is most similar to your compound. On that target the separation
was perfect -- every receptor at Tanimoto >= 0.46 placed the ligand within
0.6 A, every receptor at T <= 0.24 was 8-10 A wrong.

That was one target, and SIRT2 was chosen because its induced fit is dramatic:
the ligand opens a pocket that does not otherwise exist. HSP90's N-terminal
domain is a different case. The ATP site is always there; what moves is the
lid over it, and different inhibitor chemotypes are reported to leave it in
different conformations. If the rule is about docking it should reappear here.
If it is about SIRT2 it should not.

AUY922 (ligand 2GJ of 2VCI) is docked into eight HSP90 structures whose own
ligands span Tanimoto 1.00 to 0.08. Same protocol as the SIRT2 study: protein
chain only, one shared box, conformer generated from scratch, five seeds.
"""
import json
import os
import subprocess

import numpy as np

import docking as D
from check_site import reference_ligand
from prep_receptors import RECEPTORS, build

SEEDS = [1, 2, 3, 4, 5]
EXHAUSTIVENESS = 16
N_MODES = 9
HARD, CLOSE = 2.5, 3.0
OUT = os.path.join(D.FIG, "results.json")


def receptor_heavy_atoms(pdb_path):
    """Every heavy atom the docking actually sees, waters included.

    This must match what goes into the PDBQT. An earlier version read only
    ATOM records, so it counted protein overlap while Vina was docking against
    protein *plus* the retained site waters. On this target that is not a
    detail: it inverted the clash-vs-RMSD correlation from +0.80 to -0.08 and
    produced a "the mechanism does not transfer" result that was an artefact
    of the mismatch. See README section 4.
    """
    out = []
    for l in open(pdb_path):
        if l[76:78].strip() == "H":
            continue
        if l.startswith("ATOM") or (l.startswith("HETATM")
                                    and l[17:20].strip() == "HOH"):
            out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(out)


def score_only(receptor_pdbqt, ligand_pdbqt, centre, size):
    r = subprocess.run([D.VINA, "--receptor", receptor_pdbqt, "--ligand", ligand_pdbqt,
                        "--score_only",
                        "--center_x", f"{centre[0]:.3f}", "--center_y", f"{centre[1]:.3f}",
                        "--center_z", f"{centre[2]:.3f}", "--size_x", f"{size[0]:.1f}",
                        "--size_y", f"{size[1]:.1f}", "--size_z", f"{size[2]:.1f}"],
                       capture_output=True, text=True)
    for line in r.stdout.splitlines():
        if line.startswith("Estimated Free Energy of Binding"):
            return float(line.split(":")[1].split()[0])
    raise RuntimeError(r.stdout[-400:] + r.stderr[-400:])


def main():
    os.makedirs(D.FIG, exist_ok=True)
    cry = reference_ligand()
    centre, size = D.box_from_ligand(cry, padding=8.0)
    lig_xyz = np.array([cry.GetConformer().GetAtomPosition(i)
                        for i, a in enumerate(cry.GetAtoms()) if a.GetAtomicNum() > 1])
    cry_pdbqt = D.prepare_ligand(cry, os.path.join(D.WORK, "auy922_crystal.pdbqt"),
                                 embed=False)
    lig = D.prepare_ligand(cry, os.path.join(D.WORK, "auy922.pdbqt"), embed=True)

    fit, res = [], {}
    if os.path.exists(OUT):
        prev = json.load(open(OUT)); fit, res = prev["fit"], prev["results"]

    for pid, chain, own, tan, note in RECEPTORS:
        if pid in res:
            continue
        rec_pdb, rms, _ = build(pid, chain)
        rec = D.prepare_receptor(rec_pdb)

        near = np.linalg.norm(lig_xyz[:, None, :] -
                              receptor_heavy_atoms(rec_pdb)[None, :, :], axis=2).min(axis=1)
        fit.append({"pdb": pid, "own_ligand": own, "tanimoto": tan, "note": note,
                    "fit_rmsd": rms, "n_hard": int((near < HARD).sum()),
                    "n_close": int((near < CLOSE).sum()), "min_dist": float(near.min()),
                    "score_only": score_only(rec, cry_pdbqt, centre, size),
                    "n_lig_atoms": int(len(lig_xyz)),
                    "nearest": [round(float(v), 3) for v in near]})
        f = fit[-1]
        print(f"  {pid} (T={tan:.3f}) cakisan {f['n_hard']:2d}/{f['n_lig_atoms']}, "
              f"kristal poz {f['score_only']:+9.2f} kcal/mol", flush=True)

        runs = []
        for seed in SEEDS:
            path = os.path.join(D.WORK, f"dock_{pid}_s{seed}.pdbqt")
            scores = D.dock(rec, lig, centre, size, path,
                            exhaustiveness=EXHAUSTIVENESS, n_modes=N_MODES, seed=seed)
            poses = D.poses_from_pdbqt(path)
            rmsds = D.rmsd_to_crystal(poses, cry)
            runs.append({"seed": seed, "scores": scores[:len(rmsds)], "rmsds": rmsds})
            print(f"    seed {seed}: top {scores[0]:6.2f} kcal/mol, "
                  f"RMSD {rmsds[0]:6.2f} A (best {min(rmsds):6.2f} A)", flush=True)
        res[pid] = {"own_ligand": own, "tanimoto": tan, "note": note, "runs": runs}
        top = np.array([r["rmsds"][0] for r in runs])
        sc = np.array([r["scores"][0] for r in runs])
        print(f"  => {pid}: skor {sc.mean():6.2f}, RMSD medyan {np.median(top):6.2f} A, "
              f"basari {100*(top < D.SUCCESS_RMSD).mean():3.0f}%\n", flush=True)
        json.dump({"fit": fit, "results": res}, open(OUT, "w"), indent=1)
    print("done")


if __name__ == "__main__":
    main()
