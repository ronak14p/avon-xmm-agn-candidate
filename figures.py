import csv

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from run import read


def draw():
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#749298",
            "axes.labelcolor": "#163545",
            "text.color": "#163545",
            "axes.titlelocation": "left",
            "axes.titleweight": "bold",
            "pdf.fonttype": 42,
        }
    )
    rows = list(csv.DictReader(open("xmm_screen.csv")))
    c = next(csv.DictReader(open("candidates.csv")))
    navy = "#124666"
    orange = "#c34b20"
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.9), layout="constrained")
    a.scatter(
        [float(x["color"]) for x in rows],
        [float(x["flux"]) for x in rows],
        s=9,
        color=navy,
        alpha=0.37,
        lw=0,
        rasterized=True,
    )
    a.errorbar(
        float(c["W1_W2"]),
        float(c["Flux8"]),
        xerr=float(c["color_err"]),
        yerr=float(c["e_Flux8"]),
        fmt="o",
        color=orange,
        ms=5,
        capsize=2,
    )
    a.set(
        yscale="log",
        ylabel=r"0.2–12 keV flux (erg cm$^{-2}$ s$^{-1}$)",
        xlabel="AllWISE W1 − W2 (Vega mag)",
        title="a   Stationary matches",
    )
    a.text(0.97, 0.94, f"N = {len(rows)}", transform=a.transAxes, ha="right", va="top")
    b.set(
        title="b   Positions relative to Gaia",
        xlabel="East offset (arcsec)",
        ylabel="North offset (arcsec)",
        xlim=(0.54, -0.54),
        ylim=(-0.54, 0.54),
    )
    b.axhline(0, c="#c7d3d7", lw=0.7)
    b.axvline(0, c="#c7d3d7", lw=0.7)
    cat = next(v for v in read("cat0") if v["Name"].strip() == c["catwise"])
    for label, t, r, d, off in [
        ("Gaia", c, "ra", "dec", (5, -12)),
        ("4XMM", c, "RA_ICRS", "DE_ICRS", (5, -10)),
        ("AllWISE", c, "RAJ2000", "DEJ2000", (6, 0)),
        ("CatWISE", cat, "RA_ICRS", "DE_ICRS", (5, 6)),
    ]:
        x = (float(t[r]) - float(c["ra"])) * 3600 * np.cos(np.deg2rad(float(c["dec"])))
        y = (float(t[d]) - float(c["dec"])) * 3600
        b.plot(x, y, "o", ms=5, c=orange if label == "4XMM" else navy)
        b.annotate(label, (x, y), xytext=off, textcoords="offset points", fontsize=8)
    b.set_aspect("equal")
    fig.savefig("matches.pdf", metadata={"CreationDate": None})
    plt.close(fig)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.6), layout="constrained")
    fields = list(csv.DictReader(open("xmm_fields.csv")))
    for ax, f, title in [
        (a, fields[-2], "a   Field 5  /  XXL North"),
        (b, fields[-1], "b   Field 6  /  XXL South"),
    ]:
        x = np.geomspace(0.35, 3.4, 120)
        n = int(f["controls"])
        ax.loglog(
            x,
            -np.expm1(-np.pi * x * x * float(f["density_arcsec2"])),
            color=navy,
            label="Uniform sky",
        )
        ax.scatter(
            [0.5, 1, 3],
            [int(f[k]) / n for k in ["hits05", "hits1", "hits3"]],
            color=orange,
            label="Shifted positions",
            zorder=3,
        )
        ax.set(
            title=title,
            xlabel="Match radius (arcsec)",
            xticks=[0.5, 1, 2, 3],
            xticklabels=["0.5", "1", "2", "3"],
            ylim=(4e-5, 0.01),
        )
        ax.minorticks_off()
        ax.grid(axis="y", alpha=0.2)
    a.set_ylabel("Chance of a red neighbor")
    a.legend(frameon=False, fontsize=8)
    fig.savefig("controls.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    draw()
