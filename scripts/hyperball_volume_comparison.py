from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"

data = np.genfromtxt(RESULTS / "ball_results.csv", delimiter=",", names=True)
n = data["n"]
exact = data["exact"]

methods = [
    ("grid", "grid (brute force)", "s"),
    ("nested", "nested integrals", "o"),
    ("cube", "nested, fixed limits", "^"),
    ("mc", "Monte Carlo", "x"),
]

fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))

ax1.plot(n, exact, "k-", label="exact")
for key, label, marker in methods:
    ax1.plot(n, data[key], marker, mfc="none", label=label)
ax1.set_xlabel("n")
ax1.set_ylabel("volume")
ax1.set_xticks(n)
ax1.legend()
ax1.grid(alpha=0.3)

for key, label, marker in methods:
    ax2.semilogy(
        n,
        np.abs(data[key] - exact) / ((data[key] + exact) / 2),
        marker + "-",
        mfc="none",
        label=label,
    )
ax2.set_xlabel("n")
ax2.set_ylabel("symmetric relative difference")
ax2.set_xticks(n)
ax2.legend()
ax2.grid(alpha=0.3)

fig1.tight_layout()
fig1.savefig(RESULTS / "ball_plot.png", dpi=150)

fig2, ax3 = plt.subplots(figsize=(7, 4.5))
for key, label, marker in methods:
    (line,) = ax3.semilogy(n, data["t_" + key], marker + "-", mfc="none", label=label)
    if key != "mc":
        ax3.semilogy(n, data["fit_" + key], "--", color=line.get_color())
ax3.plot([], [], "k--", label="exponential fit")
ax3.set_xlabel("n")
ax3.set_ylabel("time, ms")
ax3.set_xticks(n)
ax3.legend()
ax3.grid(alpha=0.3)

fig2.tight_layout()
fig2.savefig(RESULTS / "ball_time.png", dpi=150)

plt.show()
