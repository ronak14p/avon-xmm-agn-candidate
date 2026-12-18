"""Replay the Avon field search. Paths are relative to the release root."""

import csv
import gzip
import hashlib
import io
import json
import sys
import tarfile
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

from pulsars import pulsars
from snapshot import extract

FIELDS = [
    (60, -50, 2),
    (90, -45, 2),
    (120, -45, 1),
    (45, -55, 2.5),
    (125, -41, 1),
    (35, -5, 2),
    (352, -55, 2),
]


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def cache(key, path, root=Path("data")):
    root.mkdir(exist_ok=True)
    out = root / (key + ".gz")
    if key in ("main", "GDR3", "CW2020", "LS10"):
        from mpe import subset

        b = subset(
            path, key, [r["IAUName"] for i in range(5) for r in read(str(i) + "x")]
        )
    elif key.startswith("live"):
        b = path.read_bytes()
    elif key.startswith("xxl"):
        text = path.read_text()
        assert "IX_52_3xlsopts" in text and "Error=" not in text
        b = (
            "\n".join(
                s
                for s in text.splitlines()
                if not s.startswith("#") or s.startswith("#Table")
            )
            + "\n"
        ).encode()
    elif key == "sim":
        rows = extract(path, FIELDS)
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
        b = buf.getvalue().encode()
    elif key == "atnf":
        with tarfile.open(path) as t:
            b = t.extractfile("psrcat_tar/psrcat.db").read()
    elif key == "mag" or key.endswith("g"):
        b = path.read_bytes()
    else:
        text = path.read_text()
        assert (
            "#Table" in text and "Error=" not in text and "truncat" not in text.lower()
        )
        lines = [s for s in text.splitlines() if s.strip() and not s.startswith("#")]
        header = "\t".join(
            s.split("\t")[1] for s in text.splitlines() if s.startswith("#Column")
        )
        assert (lines and lines[0] == header) or (
            not lines
            and key in ("2mq", "2r90", "2c75", "4mq", "4r90", "4c75", "4xm", "5x")
        )
        b = ("\n".join([header] + lines[3:]) + "\n").encode()
    out.write_bytes(gzip.compress(b, compresslevel=4, mtime=0))
    return out


def fetch():
    import tempfile

    import requests

    with tempfile.TemporaryDirectory(dir=".") as tmp:
        for k, m in json.loads(Path("manifest.json").read_text()).items():
            p = Path(tmp) / "download"
            with requests.get(m["url"], stream=True, timeout=300) as r:
                r.raise_for_status()
                with p.open("wb") as f:
                    for block in r.iter_content(1 << 20):
                        f.write(block)
            if k == "sim":
                assert sha(p) == m["download_sha256"]
            dest = cache(k, p, Path(tmp))
            if gzip.decompress(dest.read_bytes()) != gzip.decompress(
                Path(m["file"]).read_bytes()
            ):
                raise RuntimeError("Archive contents changed: " + k)
            print(k, "reproduced")


def raw(k):
    return gzip.decompress(Path("data/" + k + ".gz").read_bytes()).decode()


def read(k):
    return list(
        csv.DictReader(
            io.StringIO(raw(k)),
            delimiter="," if k == "sim" or k.endswith("g") else "\t",
        )
    )


def xyz(a, b):
    a, b = np.deg2rad([a, b])
    return (
        np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]).T
        * 206264.806
    )


def coords(rows, a="RAJ2000", b="DEJ2000"):
    return xyz([float(i[a]) for i in rows], [float(i[b]) for i in rows])


def astro(t):
    z = np.array(
        [float(t[k]) / float(t[k + "_error"]) for k in ("parallax", "pmra", "pmdec")]
    )
    a, b, c = [
        float(t[k + "_corr"]) for k in ["parallax_pmra", "parallax_pmdec", "pmra_pmdec"]
    ]
    return z, z @ np.linalg.solve([[1, a, b], [a, 1, c], [b, c, 1]], z)


def write(name, rows):
    with open(name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def designation(a, d):
    def sex(v):
        n = int(abs(v) * 3600)
        return f"{n // 3600:02}{n // 60 % 60:02}{n % 60:02}"

    return "AVON-Q-J" + sex(a / 15) + ("+" if d >= 0 else "-") + sex(d)


def red(w):
    return (
        w["ccf"] == "0000"
        and w["ex"] == "0"
        and w["qph"][:2] == "AA"
        and w["qph"][2] in "AB"
        and float(w["W1mag"]) - float(w["W2mag"]) >= 0.60
        and 2 < float(w["W2mag"]) - float(w["W3mag"]) < 4
    )


def index(k):
    from collections import defaultdict

    out = defaultdict(list)
    for r in csv.DictReader(io.StringIO(raw(k))):
        out[r["IAUNAME"]].append(r)
    return out


def field(j, simbad, psr, mag, catalogs):
    key = str(j)
    x, w, g = [read(key + k) for k in ("x", "w", "g")]
    X, W, G = coords(x, "RA_ICRS", "DE_ICRS"), coords(w), coords(g, "ra", "dec")
    assert max(map(len, [x, w, g])) < 500000
    trees = [cKDTree(coords(read(key + k))) for k in ["mq", "r90", "c75"]]
    wt, gt = cKDTree(W), cKDTree(G)
    dw, iw = wt.query(X, 2)
    dg, ig = gt.query(W[iw[:, 0]], 2)
    R = W[[red(t) for t in w]]
    rt = cKDTree(R)
    ra, dec, r = FIELDS[j]
    area = 2 * np.pi * (1 - np.cos(np.deg2rad(r + 0.02))) * 206264.806**2
    # Isotropic control displacements of 25-60 arcsec, within the archive margin.
    rng = np.random.default_rng(737 + j)
    a, b = np.deg2rad([[float(t[k]) for t in x] for k in ["RA_ICRS", "DE_ICRS"]])
    east = np.array([-np.sin(a), np.cos(a), np.zeros_like(a)]).T
    north = np.cross(X / 206264.806, east)
    hits = []
    for _ in range(200):
        theta = rng.uniform(0, 2 * np.pi, len(x))
        offset = np.sqrt(rng.uniform(25**2, 60**2, len(x)))
        shifted = (
            X
            + east * (offset * np.cos(theta))[:, None]
            + north * (offset * np.sin(theta))[:, None]
        )
        hits.append(int((rt.query(shifted, distance_upper_bound=4)[0] <= 4).sum()))
    stats = dict(
        field=j,
        x=len(x),
        wise=len(w),
        gaia=len(g),
        red=len(R),
        mq=trees[0].n,
        r90=trees[1].n,
        c75=trees[2].n,
        shift_hits=sum(hits),
        shift_trials=200 * len(x),
        x_clean=0,
        ir=0,
        astro=0,
        veto_clear=0,
    )
    audit = []
    out = []
    for i, s in enumerate(x):
        name = s["IAUName"]
        m = catalogs["main"][name][0]
        if (
            float(m["DET_LIKE_0"]) < 12
            or float(m["EXT"]) != 0
            or any(int(v) for k, v in m.items() if k.startswith("FLAG"))
        ):
            continue
        stats["x_clean"] += 1
        u, t = w[iw[i, 0]], g[ig[i, 0]]
        if dw[i, 0] > 4 or dw[i, 1] < 10 or not red(u):
            continue
        stats["ir"] += 1
        if (
            dg[i, 0] > 0.7
            or dg[i, 1] < 6
            or not t["parallax"]
            or t["duplicated_source"] != "false"
            or float(t["ruwe"]) >= 1.4
        ):
            continue
        z, h = astro(t)
        if not 0 <= h <= 7.815:
            continue
        stats["astro"] += 1
        pos = G[ig[i, 0]]
        p = SkyCoord(float(t["ra"]) * u_deg, float(t["dec"]) * u_deg)
        at, mg = [p.separation(c).deg.min() for c in (psr, mag)]
        sep = [tree.query(pos)[0] for tree in [simbad] + trees]
        flags = [
            k
            for k, v in zip(
                ["SIMBAD", "Milliquas", "R90", "C75", "ATNF", "McGill"],
                sep + [at * 3600, mg * 3600],
            )
            if v <= (60 if k in ["ATNF", "McGill"] else 10)
        ]
        if t["in_qso_candidates"] == "true":
            flags.append("Gaia_QSO")
        col = float(u["W1mag"]) - float(u["W2mag"])
        audit.append(
            dict(
                field=j,
                xray=name,
                source_id=t["source_id"],
                color=round(col, 4),
                flux=float(s["MLFlux1"]),
                chi2=round(h, 4),
                veto="|".join(flags) or "clear",
            )
        )
        if flags:
            continue
        stats["veto_clear"] += 1
        prev = {k: catalogs[k][name] for k in ["GDR3", "CW2020", "LS10"]}
        ga = next(
            (v for v in prev["GDR3"] if v["GDR3_source_id_1"] == t["source_id"]), None
        )
        ls = next((v for v in prev["LS10"] if v["NWAY_match_flag"] == "1"), None)
        cw = next((v for v in prev["CW2020"] if v["NWAY_match_flag"] == "1"), None)
        if not ga or ga["AGN"] != "F" or ga["bestCTP"] != "T" or ga["clean"] != "T":
            continue
        if any(
            float(v["zspec_compilation"]) > 0
            for matches in prev.values()
            for v in matches
        ):
            continue
        if ls and (
            float(ls["zspec_proprietary"]) > 0
            or any(ls[k] == "T" for k in ["with_Quaia", "with_GaiaQSO", "with_R90"])
        ):
            continue
        odds = -np.expm1(-np.pi * dw[i, 0] ** 2 * len(R) / area)
        score = (
            -np.log10(odds)
            + np.log10(float(s["MLFlux1"]) / 1e-14)
            + 0.4 * (float(t["phot_g_mean_mag"]) - 20)
        )
        out.append(
            dict(
                prior_color18=ls["has_Salvato18_AGN_colors"],
                prior_color22=ls["has_Salvato22_AGN_colors"],
                score=round(score, 4),
                field=j,
                **t,
                **{k: v.strip() for k, v in u.items()},
                W1_W2=round(col, 3),
                W2_W3=round(float(u["W2mag"]) - float(u["W3mag"]), 3),
                **{k: v.strip() for k, v in s.items()},
                **m,
                chi2=round(h, 5),
                p_zero=round(float(chi2.sf(h, 3)), 6),
                x_w_arcsec=round(dw[i, 0], 4),
                w_g_arcsec=round(dg[i, 0], 4),
                second_w_arcsec=round(dw[i, 1], 3),
                second_g_arcsec=round(dg[i, 1], 3),
                p_random_red=f"{odds:.7g}",
                sim_arcsec=round(sep[0], 2),
                mq_arcsec=round(sep[1], 2),
                r90_arcsec=round(sep[2], 2),
                c75_arcsec=round(sep[3], 2),
                atnf_deg=round(at, 5),
                mcgill_deg=round(mg, 5),
                nway_p_any=ga["NWAY_p_any"],
                prior_exgal=ga["exgal"],
                prior_AGN=ga["AGN"],
                LS_zphot=ls["zphot"] if ls else "",
                CatWISE=cw["CW2020_source_id"] if cw else "",
                flags="SIMBAD_snapshot_clear|MQ8_clear|R90_C75_clear|ATNF_McGill_clear|prior_counterpart|prior_AGN_colors|excluded",
            )
        )
    return stats, audit, out


from scipy.stats import chi2

u_deg = u.deg


def search():
    psr, mag = pulsars(raw("atnf"), raw("mag"))
    simbad = cKDTree(coords(read("sim"), "ra", "dec"))
    catalogs = {k: index(k) for k in ("main", "LS10", "CW2020", "GDR3")}
    stats = []
    audit = []
    out = []
    for j in range(5):
        s, a, o = field(j, simbad, psr, mag, catalogs)
        stats.append(s)
        audit += a
        out += o
    write("fields.csv", stats)
    write("screen.csv", audit)
    out.sort(key=lambda r: -r["score"])
    if not out:
        raise ValueError("No surviving candidates")
    write("comparisons.csv", out)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    search()
    from xmm import search_xmm

    search_xmm()
    from figures import draw

    draw()
