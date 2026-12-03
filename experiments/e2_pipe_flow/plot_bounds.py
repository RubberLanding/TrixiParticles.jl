"""Refined runs of E2 (`--settings=fixed`) between the uniform runs at their coarse and fine spacing.

    python3 experiments/e2_pipe_flow/plot_bounds.py

Reads `results/full` and writes `figures/bounds.png`. The error is the particle L2 velocity error
in the measurement region 0.2 < x < 0.8, averaged over t = 2 to 3. One run per point.
"""
import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results", "full")
FINE = [0.02, 0.01, 0.005]  # fine spacings of the refined runs, ratio 2


def error_and_particles(run):
    with open(os.path.join(RESULTS, run, "metrics.csv")) as f:
        rows = list(csv.DictReader(f))
    window = [r for r in rows if 2.0 <= float(r["time"]) <= 3.0]
    error = 100 * sum(float(r["v_l2_fluid_1"]) for r in window) / len(window)
    particles = sum(float(r["n_particles_fluid_1"]) for r in window) / len(window)
    return error, particles


def uniform(dx):
    return error_and_particles(f"fixed_uniform_dx{dx:g}")


def refined(prefix, dx):
    return error_and_particles(f"fixed_{prefix}_refined_max{2 * dx:g}_min{dx:g}")


REFINED = [("hexfine", "refined, copied child velocity", "s", "tab:blue", -0.12),
           ("hexgrad", "refined, gradient child velocity", "D", "tab:orange", 0.12)]
GREY = "0.35"

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.1))

# Left: for each refined level, the uniform runs at its coarse and fine spacing as bounds
for i, dx in enumerate(FINE):
    e_coarse, _ = uniform(2 * dx)
    e_fine, _ = uniform(dx)
    left.plot([i, i], [e_coarse, e_fine], "-", c=GREY, lw=6, alpha=0.15, solid_capstyle="butt")
    left.plot(i, e_coarse, "o", mfc="white", mec=GREY, ms=8,
              label="uniform at the coarse spacing" if i == 0 else None)
    left.plot(i, e_fine, "o", c=GREY, ms=8, label="uniform at the fine spacing" if i == 0 else None)
    left.annotate(f"{2 * dx:g}", (i, e_coarse), xytext=(-10, 0), textcoords="offset points",
                  ha="right", va="center", fontsize=8, color=GREY)
    left.annotate(f"{dx:g}", (i, e_fine), xytext=(-10, 0), textcoords="offset points",
                  ha="right", va="center", fontsize=8, color=GREY)
    for prefix, label, marker, color, offset in REFINED:
        e, _ = refined(prefix, dx)
        left.plot(i + offset, e, marker, c=color, ms=7, label=label if i == 0 else None)
for prefix, label, marker, color, offset in REFINED:
    left.plot([i + offset for i in range(len(FINE))], [refined(prefix, dx)[0] for dx in FINE],
              "-", c=color, lw=1, alpha=0.5)
left.set_xticks(range(len(FINE)), [f"{2 * dx:g} / {dx:g}" for dx in FINE])
left.set_xlim(-0.6, len(FINE) - 0.4)
left.set_xlabel("refined run: coarse / fine spacing (ratio 2)")
left.set_yscale("log")
left.set_ylabel("particle velocity L2 error [%]")
left.set_title("Refined run between its uniform bounds")
left.legend(fontsize=8, loc="upper right")

# Right: error against the number of fluid particles
dxs = [0.04] + FINE
points = [uniform(dx) for dx in dxs]
right.loglog([n for _, n in points], [e for e, _ in points], "o-", c=GREY, label="uniform")
for (e, n), dx in zip(points, dxs):
    right.annotate(f"{dx:g}", (n, e), xytext=(-8, -4), textcoords="offset points", fontsize=8,
                   ha="right", va="top", color=GREY)
for prefix, label, marker, color, _ in REFINED:
    points = [refined(prefix, dx) for dx in FINE]
    right.loglog([n for _, n in points], [e for e, _ in points], marker + "-", c=color,
                 label=label)
    if prefix == "hexgrad":
        for (e, n), dx in zip(points, FINE):
            right.annotate(f"{2 * dx:g} / {dx:g}", (n, e), xytext=(8, -6),
                           textcoords="offset points", fontsize=8, va="top", color=color)
right.set_xlabel("number of fluid particles (mean over t = 2 to 3)")
right.set_title("Error against cost")
right.legend(fontsize=8, loc="upper right")
for ax in (left, right):
    ax.grid(True, which="both", alpha=0.3)

fig.suptitle("E2 plane Poiseuille flow, open channel, Re = 100, refined at the walls and the "
             "ends (hexagonal, fine start), one run per point", fontsize=10)
fig.text(0.5, 0.005,
         "The measurement region 0.2 < x < 0.8 is mostly the coarse core of the refined run. "
         "The curvature of the Poiseuille profile is the same everywhere,\nso the core does "
         "not benefit from the fine walls: a refined run close to the coarse bound is expected "
         "here and is not a failure of the refinement.\nOnly at the coarsest level, where the "
         "wall error dominates, do the fine walls bring the refined run close to the fine "
         "bound. At 0.01 / 0.005 it is above the coarse bound.",
         ha="center", va="bottom", fontsize=8, style="italic")
fig.tight_layout(rect=(0, 0.08, 1, 1))
os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
fig.savefig(os.path.join(HERE, "figures", "bounds.png"), dpi=130)
