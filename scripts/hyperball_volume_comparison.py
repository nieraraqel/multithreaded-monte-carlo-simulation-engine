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

# Absolute error eps(n) = |I - I_exact|. The deterministic methods have no
# value above MAX_GRID_DIM / MAX_INTEGRAL_DIM, so those cells stay empty.
fig3, ax4 = plt.subplots(figsize=(7, 4.5))
for key, label, marker in methods:
    ax4.semilogy(
        n,
        data["eps_" + key],
        marker + "-",
        mfc="none",
        label="Monte Carlo (one run)" if key == "mc" else label,
    )
ax4.set_xlabel("n")
ax4.set_ylabel("absolute error |I - I_exact|")
ax4.set_xticks(n)
ax4.legend()
ax4.grid(alpha=0.3)

fig3.tight_layout()
fig3.savefig(RESULTS / "ball_eps.png", dpi=150)

# Empirical error of the estimated cube fraction p = V / 2^n versus its
# exact binomial standard error, both without the 2^n factor:
#   p_hat = N' / N,  se_p = sqrt(p_hat * (1 - p_hat) / N).
fig6, ax7 = plt.subplots(figsize=(7, 4.5))
ax7.semilogy(
    n,
    data["eps_mc"] / (2.0 ** n),
    "x-",
    label="|p_mc - p_exact| (one run)",
)
ax7.semilogy(
    n,
    data["se_mc"],
    "o--",
    mfc="none",
    label="sqrt(p_hat * (1 - p_hat) / N)",
)
ax7.set_xlabel("n")
ax7.set_ylabel("Monte Carlo error of fraction p = V / 2^n")
ax7.set_xticks(n)
ax7.legend()
ax7.grid(alpha=0.3)

fig6.tight_layout()
fig6.savefig(RESULTS / "ball_mc_error.png", dpi=150)

# Cost of one unit of accuracy, T * eps. Limited to the dimensions where the
# brute-force grid is evaluated, so every method appears in every row.
merit = n <= 7
merit_n = n[merit].astype(int)

fig4, ax5 = plt.subplots(figsize=(7, 4.5))
for key, label, marker in methods:
    ax5.semilogy(
        merit_n,
        (data["t_" + key] * data["eps_" + key])[merit],
        marker + "-",
        mfc="none",
        label=label,
    )
ax5.set_xlabel("n")
ax5.set_ylabel("T * |I - I_exact|, ms")
ax5.set_xticks(merit_n)
ax5.legend()
ax5.grid(alpha=0.3)

fig4.tight_layout()
fig4.savefig(RESULTS / "ball_merit.png", dpi=150)

# Speedup of the optional parallel mode: serial time / parallel time for the
# same method and the same amount of work (same m and same N). Below n ~ 5 the
# parallel version is dominated by the
# start-up of the thread team, so the curve dips below 1 there.
parallel_csv = RESULTS / "ball_results_parallel.csv"
if parallel_csv.exists():
    parallel = np.genfromtxt(parallel_csv, delimiter=",", names=True)

    fig5, ax6 = plt.subplots(figsize=(7, 4.5))
    for key, label, marker in methods:
        t_serial = data["t_" + key]
        t_parallel = parallel["t_" + key]
        ok = (
            np.isfinite(t_serial)
            & np.isfinite(t_parallel)
            & (t_serial > 0)
            & (t_parallel > 0)
        )
        ax6.semilogy(
            n[ok],
            (t_serial / t_parallel)[ok],
            marker + "-",
            mfc="none",
            label=label,
        )
    ax6.axhline(1.0, color="k", lw=0.8, ls=":", label="no speedup")
    ax6.set_xlabel("n")
    ax6.set_ylabel("speedup, T_serial / T_parallel")
    ax6.set_xticks(n)
    ax6.legend()
    ax6.grid(alpha=0.3)

    fig5.tight_layout()
    fig5.savefig(RESULTS / "ball_speedup.png", dpi=150)

plt.show()
