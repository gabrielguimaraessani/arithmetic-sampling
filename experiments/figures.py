"""Generate vector figures from CSV tables in the working directory."""

import csv
import numpy as np

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt

mpl.rcParams.update(
    {
        "font.size": 9,
        "font.family": "DejaVu Sans",
        "axes.labelcolor": "#294461",
        "text.color": "#132C46",
        "xtick.color": "#364963",
        "ytick.color": "#364963",
        "pdf.fonttype": 42,
    }
)
ink = "#173248"
teal = "#00786c"
orange = "#bd522c"
blue = "#547594"


def read(f):
    with open(f + ".csv") as fd:
        return list(csv.DictReader(fd))


def clean(a):
    a.spines[["top", "left", "right"]].set_visible(False)
    a.spines["bottom"].set_color("#adbdc9")
    a.tick_params(length=0, pad=4, labelsize=8)
    a.grid(axis="y", ls="-", color="#DCE4EA", lw=0.6)
    a.set_axisbelow(True)


def title(a, t):
    a.set_title(t, loc="left", fontsize=9.4, fontweight="bold", pad=9)


from scipy.special import spence


def G(x):
    return spence(1 - np.exp(1j * np.pi * x)).imag / np.pi


x = np.linspace(0, 1.0, 501)
f, ax = plt.subplots(1, 2, figsize=(7.12, 2.4), layout="constrained")
for a in ax:
    clean(a)

a = ax[0]
title(a, "Limiting logarithmic profiles")
a.plot(x, G(x), lw=1.9, color=teal, label=r"$G(t)$   above")
a.plot(x, G(1 - x), lw=1.7, ls="--", color=orange, label=r"$G(1-t)$   below")
a.set_ylim(0, 0.38)
a.set_xlabel("Displacement / period digit")
a.set_xticks([0, 1 / 3, 2 / 3, 1], ["0", "1/3", "2/3", "1"])
a.legend(
    fontsize=8,
    loc="lower center",
    frameon=True,
    edgecolor="white",
    facecolor="white",
    framealpha=0.98,
)
a = ax[1]
title(a, "Adjacent degrees at the first even convergent")
rows = [r for r in read("orbits_checks") if r["index"] == "2" and r["r"] == "1"]
for col, label, key in (
    (teal, r"$B_{q+1}$", "log_B_plus"),
    (orange, r"$B_{q-1}$", "log_B_minus"),
):
    a.plot(
        [int(d["m"]) for d in rows],
        [np.exp(float(d[key])) for d in rows],
        lw=1.4,
        color=col,
        label=label,
        marker="o",
        ms=3,
    )
a.set(xscale="log", yscale="log", xlabel="Period digit", ylim=(0.45, 1.2e7))
a.set_xticks([8, 32, 128, 512, 2048], ["8", "32", "128", "512", "2048"])
a.set_yticks([1, 100, 1e4, 1e6])
a.legend(frameon=False, fontsize=8)
f.savefig("profiles.pdf", metadata={"CreationDate": None})
plt.close(f)
cdf = read("limit_cdf")
samples = read("distribution_samples")
f, ax = plt.subplots(1, 2, figsize=(7.15, 2.68), layout="constrained")
for h, a, ms in [(1, ax[0], [84, 4096]), (2, ax[1], [32, 256])]:
    clean(a)
    title(a, ["One phase", "Two phases"][h - 1])
    x, y = zip(
        *[(float(v["gain"]), float(v["probability"])) for v in cdf if int(v["h"]) == h]
    )
    a.plot(x, y, color=ink, lw=2, label="Limit")
    for m, col, ls in zip(ms, [orange, teal], ["--", "-"]):
        vals = sorted(
            [
                float(v["log_gain_over_m"])
                for v in samples
                if int(v["m"]) == m and int(v["h"]) == h
            ]
        )
        a.step(
            vals,
            np.arange(1, len(vals) + 1) / len(vals),
            where="post",
            color=col,
            ls=ls,
            lw=1.25,
            label=f"m = {m}",
        )
    a.set_ylabel("Cumulative probability" if h == 1 else "")
    a.set_xlabel("Log gain / period digit")
    a.set_ylim(-0.02, 1.02)
    a.set_xlim(0, 0.34 * h)
    a.legend(loc="upper left", frameon=False, fontsize=8)
f.savefig("phase-laws.pdf", metadata={"CreationDate": None})
plt.close(f)
