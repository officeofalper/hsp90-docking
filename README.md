# Does a Docking Rule Travel? Testing a SIRT2 Result on HSP90

> **Disclaimer.** This repository runs **standard, published docking software on public crystal structures**. Nothing here is a new scientific finding, and none of it was done in a laboratory. It exists for one purpose: to take a rule I derived on one protein and find out whether it survives on another.

**Author:** Alper Öztürk

**The claim being tested:** [sirt-docking](https://github.com/officeofalper/sirt-docking) ended with a rule — *when choosing among co-crystal structures of a target, prefer the one whose bound ligand is most similar to your compound.* On SIRT2 the separation was perfect: all five receptors at Tanimoto ≥ 0.46 placed the ligand correctly — median RMSD 0.52 Å, worst case 0.90 Å — while all three at T ≤ 0.24 were 8–10 Å wrong.

**The short answer:** the correlation survives and is if anything stronger (ρ = −0.83 here against −0.69 on SIRT2), and so does the steric mechanism behind it (ρ = +0.80 against +0.85) — but **the clean separation does not**. The rule is narrower than I wrote it, though not in the way I first reported: see Section 4.3, which corrects an earlier version of this file.

**Related paper:** Öztürk, A. (2026). AI-Assisted Drug Discovery: Predicting Protein–Ligand Interactions and Identifying Candidate Therapeutic Molecules. *Next Frontier For Life Sciences and AI*, 10(1). https://doi.org/10.62802/nflsai.110

**Companion projects:** [sirt-docking](https://github.com/officeofalper/sirt-docking) (where the rule came from), [binding-affinity-leakage](https://github.com/officeofalper/binding-affinity-leakage), [cancer-flux-balance](https://github.com/officeofalper/cancer-flux-balance), [tme-glucose-competition](https://github.com/officeofalper/tme-glucose-competition).

---

## 1. Why HSP90

SIRT2 was an extreme case, chosen for that reason: SirReal2 opens a pocket that does not exist in the unbound enzyme. A rule derived from an extreme case may describe only that case.

HSP90's N-terminal domain is a different kind of target. The ATP site is always there. What moves is the lid over it, and different inhibitor chemotypes are reported to leave it in different conformations. So the phenomenon exists — but its cause is not the same. If the rule is about docking, it should reappear. If it is about SIRT2, it should not.

AUY922 is the reference ligand: a resorcinylic isoxazole amide, 34 heavy atoms, 7 rotatable bonds — close in size and flexibility to SirReal2 (29 atoms, 6 bonds), so the docking problem itself is comparable.

## 2. The protocol did not transfer either, and that came first

The SIRT2 study stripped every receptor to the protein chain alone: no cofactors, no waters. On SIRT2 that isolated the variable of interest. On HSP90 it destroys the binding event.

HSP90 recognises resorcinol inhibitors **through a conserved water network**. In 2VCI a phenol oxygen of AUY922 hydrogen-bonds to a water that bridges to **Asp93, Gly97 and Thr184** — the canonical recognition triad — and a second phenol oxygen reaches Leu48 and Ser52 the same way. Remove the waters and the anchor goes with them:

| Waters kept (within … of the reference ligand) | Number | Re-docking AUY922 into its own crystal |
|---|---|---|
| none — the SIRT2 protocol | 0 | **6.29 Å** |
| 4 Å | 9 | 0.96 Å |
| **6 Å — used here** | **13** | **0.86 Å** |

This matters beyond the inconvenience. **The only reason it was caught is that the self-docking control was there.** Without it, a 6 Å result would have been reported as "the rule does not hold on HSP90", which would have been false and would have looked like a finding.

**The cost, stated plainly:** each receptor now keeps its own waters, so the structures differ in water placement as well as in protein conformation — and water positions are themselves shaped by whichever ligand was bound when the structure was solved. Those two cannot be separated in this design. Section 6 says what would separate them.

## 3. Method

Eight human HSP90α N-terminal domain structures, each a single chain, each superposed onto 2VCI by Cα Kabsch alignment (fitted RMSD 0.20–1.71 Å). Receptors keep the protein chain and site waters; the bound inhibitor, ADP and magnesium are removed. One docking box serves all eight: centred on the AUY922 crystal pose, padded by 8 Å.

Before anything was docked, every structure's own ligand was checked to occupy the same site: all heavy atoms inside the box, centroids 0–2.2 Å from the AUY922 centroid, median nearest-atom distances 0–1.8 Å.

AutoDock Vina 1.2.5, exhaustiveness 16, 9 modes, seeds 1–5. The ligand conformer is generated from scratch, so the program is not handed the answer. RMSD is symmetry-aware (`rdMolAlign.CalcRMS`), with no realignment.

| PDB | Resolution | Ligand that shaped the pocket | Tanimoto to AUY922 |
|---|---|---|---|
| **2VCI** | 2.00 Å | 2GJ — AUY922 itself | 1.000 |
| **2VCJ** | 2.50 Å | 2EQ — chloro analogue | 0.797 |
| **2XJX** | 1.66 Å | XJX — onalespib, resorcinol isoindoline | 0.359 |
| **2BSM** | 2.05 Å | BSM — resorcinylic pyrazole amide | 0.333 |
| **2CCS** | 1.79 Å | 4BH — small pyrazole resorcinol | 0.169 |
| **2FWZ** | 2.10 Å | H71 — PU-H71, a purine | 0.137 |
| **1BYQ** | 1.50 Å | ADP, the natural ligand | 0.090 |
| **1YET** | 1.90 Å | GDM — geldanamycin, macrocyclic | 0.076 |

Tanimoto is computed on Morgan fingerprints, radius 2, 1024 bits — the same settings as SIRT2 and as the [binding-affinity-leakage](https://github.com/officeofalper/binding-affinity-leakage) project.

## 4. Results

| Receptor | Tanimoto | Clashes | protein only | Crystal-pose energy | Score | RMSD | Correct |
|---|---|---|---|---|---|---|---|
| 2VCI | 1.000 | 1 / 34 | 1 | −9.89 | −9.84 | **0.87 Å** | **100%** |
| 2VCJ | 0.797 | 1 / 34 | 1 | −8.22 | −9.34 | **0.83 Å** | **100%** |
| **2XJX** | **0.359** | **9 / 34** | 0 | +10.49 | −8.08 | **5.11 Å** | **0%** |
| **2BSM** | **0.333** | **3 / 34** | 1 | −6.18 | −9.85 | **1.06 Å** | **80%** |
| 2CCS | 0.169 | 12 / 34 | 2 | +26.00 | −6.12 | 12.51 Å | 0% |
| 2FWZ | 0.137 | 19 / 34 | 1 | +41.50 | −7.91 | 6.31 Å | 0% |
| 1BYQ | 0.090 | 17 / 34 | 0 | +41.35 | −6.62 | 12.65 Å | 0% |
| 1YET | 0.076 | 6 / 34 | 1 | +1.70 | −7.62 | 6.83 Å | 0% |

**Clashes** counts ligand heavy atoms within 2.5 Å of a receptor heavy atom when the crystal pose is placed into that receptor — protein *and* the retained site waters, which is what Vina docks against. The **protein only** column is the same count with waters excluded; the gap between the two columns is the subject of Section 4.3.

### 4.1 The trend holds

Spearman ρ = **−0.83** (p = 0.010) for similarity against RMSD, stronger than the −0.69 measured on SIRT2. At the extremes the rule behaves exactly as advertised: the two structures shaped by AUY922 or a one-atom variant of it succeed; everything below T = 0.17 fails.

### 4.2 The separation does not

On SIRT2 the two groups did not overlap at all. Here they do, and the two structures that overlap are the two that matter:

> **2XJX (T = 0.359) fails at 5.11 Å. 2BSM (T = 0.333) succeeds at 1.06 Å.**

The *more* similar ligand gives the *worse* receptor. And these two sit precisely in the band — 0.24 to 0.46 — where SIRT2 had no structures at all, so this is the first look at the range the SIRT2 study could only bracket. What it shows is that the band is not a threshold; it is a region where Tanimoto stops ordering the structures.

The chemistry explains it. 2BSM is AUY922 with the isoxazole swapped for a pyrazole and the morpholinomethyl arm for a methoxy: the resorcinol–amide core and its binding mode are preserved, so the pocket it leaves behind is the right shape. Onalespib also carries a resorcinol, but joins it to an isoindoline through a different geometry, so it occupies the site differently. Morgan fingerprints count shared substructure; they do not know which part of the molecule shapes the pocket.

### 4.3 The mechanism does transfer — and getting here required correcting my own error

**What the first version of this file said.** I reported ρ = −0.08 (p = 0.846) for clash count against docking RMSD on HSP90, against +0.85 on SIRT2, and concluded that the mechanism did not transfer: that HSP90 receptors accept the crystal pose with almost no overlap and fail anyway, so the failure must be a scoring problem rather than an accessibility one.

**That was an artefact of my own bookkeeping.** The function counting clashes read only `ATOM` records. The site waters I had just spent Section 2 deciding to keep are `HETATM` records. So the docking ran against protein + 13 waters while the clash count measured protein alone. The two numbers described different receptors.

Counted consistently — every heavy atom Vina actually sees:

| | Clash count against docking RMSD |
|---|---|
| SIRT2 | ρ = **+0.85** (p = 0.008) |
| HSP90, protein atoms only *(the error)* | ρ = −0.08 (p = 0.846) |
| **HSP90, protein + retained waters** | ρ = **+0.80** (p = 0.017) |

On both targets the failures are **steric**: the correct pose is physically obstructed, and docking reports that it cannot place the ligand there. The mechanism transfers.

**What changes is where the obstruction lives.** On SIRT2 it is protein: the selectivity pocket is not open, and the failing receptors overlap the crystal pose by 6 to 9 of 29 heavy atoms with `score_only` energies of +24 to +57 kcal/mol. On HSP90 the protein is almost never in the way — the ATP site pre-exists — but the **conserved water network is**. 2XJX overlaps the crystal pose at 9 atoms, every one of them a water; 2FWZ at 19 and 1BYQ at 17, likewise almost entirely waters.

This also explains Section 4.2 better than the chemistry argument alone did. 2BSM keeps AUY922's resorcinol–amide core and its binding mode, so it leaves the water network close to the shape AUY922 needs: 3 overlapping atoms, and docking succeeds. Onalespib carries a resorcinol but presents it from an isoindoline, reorganising those waters: 9 overlapping atoms, and docking fails. Tanimoto ranks onalespib as the more similar ligand because Morgan fingerprints count shared substructure; they do not know that the part of the molecule which reshapes the site is the part that differs.

**So the corrected claim is narrower than my first draft of the SIRT2 rule, but for a different reason than I originally wrote.** Ligand similarity predicts whether the correct pose can physically exist in a structure, on both targets. What it does not do is tell you *which features of the ligand shape the site* — and when the site includes an ordered water network, a whole-molecule fingerprint ranks the wrong structure first. That is why the separation fails at 2XJX/2BSM while the underlying correlation holds.

**Why this is in the README rather than quietly fixed.** I found it while building the figures for this repository, after the result was written up. The original claim was the most striking thing in the study, which is exactly the kind of claim that deserves the hardest check. `experiment.py` now carries the corrected definition with a comment explaining why it matters; `figures/results.json` keeps both counts.

### 4.4 Two predictions, both half right

Both were written down before the docking ran. Chemotype reasoning said 2BSM and 2XJX would succeed; transferring the SIRT2 threshold said both would fail. 2BSM went to the first, 2XJX to the second. Neither rule wins, which is the honest summary of the whole experiment.

A third prediction — that HSP90 failures would be milder than SIRT2's because the pocket pre-exists — came out mixed: 2XJX, 2FWZ and 1YET land at 5–7 Å, but 2CCS and 1BYQ are 12.5 Å out. The reasoning behind it was wrong in any case: the pocket does pre-exist, but Section 4.3 shows the obstruction simply moved to the waters.

### 4.5 A note on the scores

As on SIRT2, the score does not identify the failures. 2BSM (correct) scores −9.85 and 2VCI (correct) −9.84, but 2XJX (5.11 Å wrong) scores −8.08 — only 1.8 kcal/mol worse, and better than several structures one might trust. 2BSM is also the only receptor with a large seed-to-seed spread in score (SD 1.69 against 0.01–0.14 elsewhere), which is the one place where run-to-run variance would have warned a careful user that something was marginal.

## 5. What this does not show

- **One ligand per target, two targets.** Everything here comes from AUY922 on HSP90 and SirReal2 on SIRT2. Two points do not define a trend across proteins.
- **Eight structures.** The correlations are reported with p-values; the argument rests on the 2XJX/2BSM inversion, which is a single comparison.
- **Waters are the main confound, and Section 4.3 makes them load-bearing.** Each receptor carries its own crystallographic waters, and those positions were refined against the ligand that structure was solved with. So "the ligand shapes the site" and "the ligand shapes the water network" are the same statement here, and this design cannot separate them. Item 1 of Section 6 is the experiment that would.
- **The clash count is resolution-sensitive.** How many waters a structure has modelled at all depends on its resolution (1.50–2.50 Å across this set), so part of the spread in the clash column may be how much water was resolved rather than how the network is arranged. I have not controlled for this.
- **Four of the eight come from two groups** (Vernalis and Astex), so chemical similarity and procedural similarity are partly entangled — the same caveat as on SIRT2.
- **Tanimoto is size-sensitive.** AUY922 is large, so every smaller ligand loses many bits regardless of how well its core matches. The HSP90 similarity values are compressed relative to SIRT2's for this reason alone, and the two scales are not directly comparable.
- **Nothing here measures enrichment**, only pose accuracy for one known binder.

## 6. What I would do next

1. **Separate waters from conformation — now the first thing to do.** Re-run with 2VCI's waters transferred onto every superposed receptor, so that every receptor differs in protein conformation but shares one water network. Section 4.3 says the obstruction on HSP90 is water; this is the test of whether that is a real feature of the structures or an artefact of which waters each crystallographer resolved. A second arm, docking with waters removed from the clash count *and* from the receptor, would separate "waters block the pose" from "waters are needed for the pose".
2. **Replace Tanimoto with something that knows about binding mode.** Maximum common substructure restricted to the pocket-contacting atoms, or a shape-overlap measure, would distinguish 2BSM from 2XJX — which whole-molecule fingerprints cannot.
3. **A third target**, now with a sharper question than before. Both targets here fail sterically, so what remains untested is the refined claim from Section 4.3: that similarity tracks physical availability of the pose, and loses its separating power exactly when the feature shaping the site is one a whole-molecule fingerprint does not weight. A target whose pocket is shaped by a cofactor or a metal, rather than a side chain or a water, would test that.

## 7. Running it

```bash
pip install -r requirements.txt
# AutoDock Vina 1.2.5 and Open Babel on the PATH
# structures/ needs: 2VCI 2VCJ 2XJX 2BSM 2CCS 2FWZ 1BYQ 1YET

python prep_receptors.py   # superpose, strip, keep site waters
python check_site.py       # confirm every ligand occupies the same site
python experiment.py       # 8 receptors x 5 seeds (~45 min; resumable)
python figures.py          # figure 1, and the comparison with SIRT2
```

`VINA_BIN` overrides the path to the Vina executable. `figures.py` reads the SIRT2 summary from a sibling checkout of `sirt-docking`; without it, panels B and C are skipped.

## 8. References

Structures:

- Brough, P.A., Aherne, W., Barril, X., et al. (2008). 4,5-Diarylisoxazole Hsp90 chaperone inhibitors: potential therapeutic agents for the treatment of cancer. *Journal of Medicinal Chemistry*, 51, 196–218. https://doi.org/10.1021/jm701018h — 2VCI, 2VCJ.
- Woodhead, A.J., Angove, H., Carr, M.G., et al. (2010). Discovery of (2,4-dihydroxy-5-isopropylphenyl)-[5-(4-methylpiperazin-1-ylmethyl)-1,3-dihydroisoindol-2-yl]methanone (AT13387), a novel inhibitor of the molecular chaperone Hsp90 by fragment based drug design. *Journal of Medicinal Chemistry*, 53, 5956–5969. https://doi.org/10.1021/jm100060b — 2XJX.
- Dymock, B.W., Barril, X., Brough, P.A., et al. (2005). Novel, potent small-molecule inhibitors of the molecular chaperone Hsp90 discovered through structure-based design. *Journal of Medicinal Chemistry*, 48, 4212–4215. https://doi.org/10.1021/jm050355z — 2BSM.
- Barril, X., Beswick, M.C., Collier, A., et al. (2006). 4-Amino derivatives of the Hsp90 inhibitor CCT018159. *Bioorganic & Medicinal Chemistry Letters*, 16, 2543–2548. https://doi.org/10.1016/j.bmcl.2006.01.099 — 2CCS.
- Immormino, R.M., Kang, Y., Chiosis, G., & Gewirth, D.T. (2006). Structural and quantum chemical studies of 8-aryl-sulfanyl adenine class Hsp90 inhibitors. *Journal of Medicinal Chemistry*, 49, 4953–4960. https://doi.org/10.1021/jm060297x — 2FWZ.
- Obermann, W.M., Sondermann, H., Russo, A.A., Pavletich, N.P., & Hartl, F.U. (1998). In vivo function of Hsp90 is dependent on ATP binding and ATP hydrolysis. *Journal of Cell Biology*, 143, 901–910. https://doi.org/10.1083/jcb.143.4.901 — 1BYQ.
- Stebbins, C.E., Russo, A.A., Schneider, C., Rosen, N., Hartl, F.U., & Pavletich, N.P. (1997). Crystal structure of an Hsp90-geldanamycin complex: targeting of a protein chaperone by an antitumor agent. *Cell*, 89, 239–250. https://doi.org/10.1016/s0092-8674(00)80203-2 — 1YET.

Software:

- Eberhardt, J., Santos-Martins, D., Tillack, A.F., & Forli, S. (2021). AutoDock Vina 1.2.0. *Journal of Chemical Information and Modeling*, 61, 3891–3898. https://doi.org/10.1021/acs.jcim.1c00203
- Trott, O., & Olson, A.J. (2010). AutoDock Vina. *Journal of Computational Chemistry*, 31, 455–461. https://doi.org/10.1002/jcc.21334
- O'Boyle, N.M., Banck, M., James, C.A., et al. (2011). Open Babel: an open chemical toolbox. *Journal of Cheminformatics*, 3, 33. https://doi.org/10.1186/1758-2946-3-33
- RDKit: open-source cheminformatics. https://www.rdkit.org
- Meeko, Forli Lab. https://github.com/forlilab/Meeko
