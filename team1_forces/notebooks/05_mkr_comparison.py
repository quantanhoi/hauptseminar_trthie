"""Plot the MKR potential sweep and cross-check its DLVO energies."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.constants import kB
from src.plots import save_fig, setup_style
from src.potentials import ProtocellForces


def main():
    mkr = pd.read_csv(ROOT / "data/processed/sweep_potential_mkr.csv")
    assert not mkr.duplicated(["material", "A_H", "salt_mM", "T_K", "model"]).any()

    checks = []
    for row in mkr.loc[mkr.model.eq("dlvo")].itertuples():
        model = ProtocellForces(
            A_H=row.A_H, lambda_D=row.lambda_D_nm * 1e-9, T=row.T_K
        )
        for feature in ("contact", "outer"):
            distance = getattr(row, f"L_{feature}_nm")
            expected = getattr(row, f"U_{feature}_kT")
            if pd.notna(distance) and pd.notna(expected):
                actual = model.U_dlvo(distance * 1e-9) / (kB * row.T_K)
                checks.append((feature, expected, actual))
    check = pd.DataFrame(checks, columns=["feature", "mkr", "ours"])
    max_error = np.max(np.abs(check.mkr - check.ours))
    assert max_error < 1e-12

    setup_style()
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    colors = {50: "tab:blue", 100: "tab:orange", 200: "tab:green"}
    styles = {"dlvo": "-", "dlvo_ret": "--"}
    markers = {"dlvo": "o", "dlvo_ret": "s"}

    # A_H = 1e-21 occurs under both material labels with identical values.
    reference = mkr[(mkr.T_K == 298.15) & (mkr.salt_mM == 100)].drop_duplicates(
        ["A_H", "model"]
    )
    ax = axes[0, 0]
    for model, group in reference.groupby("model"):
        group = group.sort_values("A_H")
        ax.plot(
            group.A_H / 1e-21,
            -group.U_min_kT,
            styles[model],
            marker=markers[model],
            label=model,
        )
    ax.set(xscale="log", yscale="log", xlabel="$A_H$ ($10^{-21}$ J)",
           ylabel="Well depth $-U_{min}$ ($k_BT$)",
           title="MKR deepest minimum, 298.15 K, 100 mM")
    ax.legend()

    for ax, metric, ylabel, title in (
        (axes[0, 1], "U_outer_kT", "$U_{outer}$ ($k_BT$)", "Outer-well energy"),
        (axes[1, 0], "L_outer_nm", "$L_{outer}$ (nm)", "Outer-well position"),
    ):
        current = mkr[mkr.T_K == 298.15].drop_duplicates(["A_H", "salt_mM", "model"])
        for (salt, model), group in current.groupby(["salt_mM", "model"]):
            group = group.dropna(subset=[metric]).sort_values("A_H")
            ax.plot(
                group.A_H / 1e-21,
                group[metric],
                styles[model],
                color=colors[salt],
                marker=markers[model],
                label=f"{model}, {salt} mM",
            )
        ax.set(xscale="log", xlabel="$A_H$ ($10^{-21}$ J)", ylabel=ylabel,
               title=f"MKR {title.lower()}, 298.15 K")
        ax.legend(fontsize=8)

    ax = axes[1, 1]
    for feature, group in check.groupby("feature"):
        ax.scatter(group.ours, group.mkr, label=feature, alpha=0.75)
    limits = [min(check.ours.min(), check.mkr.min()) * 1.05,
              max(check.ours.max(), check.mkr.max()) + 5]
    ax.plot(limits, limits, "k--", linewidth=1, label="identity")
    ax.set(xlim=limits, ylim=limits, xlabel="Our $U_{DLVO}$ at MKR distance ($k_BT$)",
           ylabel="MKR energy ($k_BT$)", aspect="equal",
           title=f"DLVO cross-check: {len(check)} values, max |error| = {max_error:.1e}")
    ax.legend()

    fig.tight_layout()
    path = save_fig(fig, "15_sweep_potential_mkr")
    print(f"Saved {path}")
    print(f"DLVO values checked: {len(check)}; maximum absolute error: {max_error:.3e} kBT")


if __name__ == "__main__":
    main()
