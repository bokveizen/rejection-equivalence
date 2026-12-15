#!/usr/bin/env python3
"""Plot mean additional rejection ratios from the completed real-profile census."""

import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

base = Path(__file__).parent
summary = json.loads((base / "summary.json").read_text())
ks = [2, 5, 8, 10]
rows = {(r["k"], r["stronger"]): r for r in summary["separation_from_jr"]}
x = np.arange(len(ks))
width = 0.24
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": 10,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)
fig, ax = plt.subplots(figsize=(6.6, 3.2), layout="constrained")
for j, (notion, label, color) in enumerate(
    [
        ("core+", r"$\mathrm{core}^{+}$", "#65529A"),
        ("fjr+", r"$\mathrm{FJR}^{+}$", "#356854"),
        ("core", r"$\mathrm{core}$", "#1F4E79"),
    ]
):
    ys = np.array([100 * rows[(k, notion)]["mean_additional_share"] for k in ks])
    bars = ax.bar(x + (j - 1) * width, ys, width, color=color, label=label, zorder=3)
    ax.bar_label(bars, labels=[f"{v:.1f}" for v in ys], padding=3, fontsize=9)
ax.set_xticks(x, ks)
ax.set_xlabel(r"Committee size $k$")
ax.set_ylabel("Mean additional rejection ratio\nover JR (%)")
ax.set_ylim(0, 100)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.yaxis.grid(True, color="#e4e7eb", linewidth=0.7, zorder=0)
ax.spines[["top", "right"]].set_visible(False)
ax.spines[["bottom", "left"]].set_color("#6b7280")
ax.tick_params(axis="both", length=3, color="#6b7280")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncols=3, frameon=False)
out = base.parent / "figures" / "real_additional_share.pdf"
fig.savefig(
    out,
    metadata={
        "Title": "Mean additional rejection ratios over JR in real approval profiles",
        "Subject": "Equal-weight means over comparison-specific informative profiles; completed census",
    },
)
fig.savefig(out.with_suffix(".png"), dpi=180)
plt.close(fig)
print(out)
