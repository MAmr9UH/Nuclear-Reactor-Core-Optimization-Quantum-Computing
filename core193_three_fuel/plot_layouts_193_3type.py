"""Plot the best three-fuel layouts (figures/fig_layouts_193_3type.png)."""
import json
import os
import matplotlib.pyplot as plt
from core193 import build_core

POS, EDGES = build_core()
COL = {0: "#3a9a5b", 1: "#e0a030", 2: "#2b2f36"}
res = json.load(open("results_qubo_3type.json"))
panels = [("65/64/64 lam=1.5", "65 / 64 / 64, λ = 1.5"),
          ("65/64/64 lam=5.0", "65 / 64 / 64, λ = 5"),
          ("49/72/72 lam=1.5", "49 / 72 / 72, λ = 1.5")]
fig, axes = plt.subplots(1, 3, figsize=(13, 4.9))
for ax, (key, title) in zip(axes, panels):
    t = res[key]["layout"]
    for i, j in EDGES:
        same = t[i - 1] == t[j - 1]
        (x1, y1), (x2, y2) = POS[i], POS[j]
        ax.plot([x1, x2], [-y1, -y2], color="#d62828" if same else "#cccccc", lw=3 if same else 1, zorder=1)
    for i, (x, y) in POS.items():
        ax.scatter(x, -y, s=70, color=COL[t[i - 1]], zorder=2)
    ax.set_title(f"fresh / once / twice-burned: {title}\nQUBO annealing: {res[key]['pairs']} same-type pairs", fontsize=11)
    ax.set_aspect("equal"); ax.axis("off")
handles = [plt.Line2D([], [], marker="o", ls="", color=COL[k], markersize=9, label=l)
           for k, l in enumerate(["fresh", "once-burned", "twice-burned"])]
handles.append(plt.Line2D([], [], color="#d62828", lw=3, label="same-type neighbours"))
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False)
fig.tight_layout(rect=(0, 0.07, 1, 0.93))
os.makedirs("figures", exist_ok=True)
fig.savefig("figures/fig_layouts_193_3type.png", dpi=150)
