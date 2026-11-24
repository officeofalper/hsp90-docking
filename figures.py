"""Does the SIRT2 rule transfer? HSP90 against SIRT2, side by side."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

import docking as D

SIRT2 = "/home/claude/sirt-docking/figures/v4_summary.json"


def load():
    hsp = json.load(open(os.path.join(D.FIG, "summary.json")))
    sirt = json.load(open(SIRT2))["rows"] if os.path.exists(SIRT2) else []
    sirt = [{"pdb": r["pdb"], "tan": r["tanimoto"], "rmsd": r["rmsd"],
             "clash": r["clash"], "success": r["success"], "score": r["score"]}
            for r in sirt]
    return hsp, sirt


def panel(ax, rows, xkey, title, xlabel, nmax):
    ok = [r for r in rows if r["success"] > 0.5]
    bad = [r for r in rows if r["success"] <= 0.5]
    for grp, c in ((ok, D.COLOURS["holo"]), (bad, D.COLOURS["warn"])):
        ax.scatter([r[xkey] for r in grp], [r["rmsd"] for r in grp], s=140,
                   color=c, zorder=3, edgecolors="white", linewidths=1.5)
    ax.axhline(D.SUCCESS_RMSD, color=D.COLOURS["ink"], ls="--", lw=1.2)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Docking RMSD, top pose ($\\AA$)")
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_ylim(-0.6, nmax)
    ax.spines[["top", "right"]].set_visible(False)
    return ok, bad


def main():
    hsp, sirt = load()
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.7))

    # A -- HSP90 on the similarity axis
    ok, bad = panel(ax[0], hsp, "tan", "A  HSP90: the trend holds, the separation does not",
                    "Tanimoto similarity of the pocket-shaping ligand", 14)
    for r in hsp:
        dx = -11 if r["pdb"] in ("2XJX",) else 10
        ax[0].annotate(r["pdb"], (r["tan"], r["rmsd"]), fontsize=9,
                       textcoords="offset points", xytext=(dx, -4),
                       ha="right" if dx < 0 else "left")
    lo = min(r["tan"] for r in ok); hi = max(r["tan"] for r in bad)
    ax[0].axvspan(lo, hi, color=D.COLOURS["warn"], alpha=.13, zorder=1)
    ax[0].annotate("the two swap places:\nthe MORE similar ligand\ngives the worse receptor",
                   ((lo + hi) / 2, 8.6), fontsize=8.5, ha="center",
                   color=D.COLOURS["warn"])

    # B -- SIRT2 for comparison
    if sirt:
        panel(ax[1], sirt, "tan", "B  SIRT2: separation was perfect",
              "Tanimoto similarity of the pocket-shaping ligand", 14)
        for r in sirt:
            ax[1].annotate(r["pdb"], (r["tan"], r["rmsd"]), fontsize=9,
                           textcoords="offset points", xytext=(10, -4))
        g = (max(r["tan"] for r in sirt if r["success"] <= .5),
             min(r["tan"] for r in sirt if r["success"] > .5))
        ax[1].axvspan(*g, color=D.COLOURS["grey"], alpha=.14, zorder=1)
        ax[1].annotate("clean gap", ((g[0] + g[1]) / 2, 6.0), fontsize=8.5,
                       ha="center", color=D.COLOURS["grey"])

    # C -- the mechanism transfers, once the clash count matches what Vina saw
    for rows, c, name, m in ((sirt, D.COLOURS["apo"], "SIRT2", "o"),
                             (hsp, D.COLOURS["other"], "HSP90", "s")):
        if not rows:
            continue
        ax[2].scatter([r["clash"] for r in rows], [r["rmsd"] for r in rows], s=130,
                      marker=m, color=c, zorder=3, edgecolors="white",
                      linewidths=1.4, label=name)
    ax[2].axhline(D.SUCCESS_RMSD, color=D.COLOURS["ink"], ls="--", lw=1.2)
    ax[2].set_xlabel("Crystal pose: heavy atoms overlapping the receptor\n"
                     "(HSP90: protein + retained site waters)")
    ax[2].set_ylabel("Docking RMSD, top pose ($\\AA$)")
    ax[2].set_title("C  Why: both targets fail sterically", loc="left",
                    fontweight="bold")
    ax[2].legend(frameon=False, fontsize=9.5)
    ax[2].spines[["top", "right"]].set_visible(False)
    ax[2].annotate("on HSP90 the obstruction is\nthe water network, not the protein\n"
                   r"($\rho$ = +0.80; protein atoms alone: $-$0.08)",
                   (5.0, 1.0), fontsize=8.5, color=D.COLOURS["other"])

    fig.suptitle(D.NOTE, fontsize=9, color=D.COLOURS["grey"], x=0.995, ha="right")
    fig.tight_layout()
    fig.savefig(os.path.join(D.FIG, "fig1_transfer.png"), dpi=150)
    plt.close(fig)

    rh = stats.spearmanr([r["tan"] for r in hsp], [r["rmsd"] for r in hsp])
    ch = stats.spearmanr([r["clash"] for r in hsp], [r["rmsd"] for r in hsp])
    print(f"HSP90  T-RMSD rho = {rh.statistic:+.2f} (p={rh.pvalue:.3f})   "
          f"clash-RMSD rho = {ch.statistic:+.2f} (p={ch.pvalue:.3f})")
    if sirt:
        rs = stats.spearmanr([r["tan"] for r in sirt], [r["rmsd"] for r in sirt])
        cs = stats.spearmanr([r["clash"] for r in sirt], [r["rmsd"] for r in sirt])
        print(f"SIRT2  T-RMSD rho = {rs.statistic:+.2f} (p={rs.pvalue:.3f})   "
              f"clash-RMSD rho = {cs.statistic:+.2f} (p={cs.pvalue:.3f})")
    print("\nfigures/fig1_transfer.png")


if __name__ == "__main__":
    main()
