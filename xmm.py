"""Independent point-source selection in the 4XMM fields."""

import csv

import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
from scipy.stats import chi2

from run import FIELDS, astro, coords, designation, pulsars, raw, read, write


def admissible(w):
    return (
        w["ex"] == "0"
        and w["ccf"] == "0000"
        and w["qph"][:2] in ("AA", "AB")
        and float(w["W1mag"]) - float(w["W2mag"]) > 0.35
    )


def followup(p):
    for k in ["0", "1"]:
        cat = read("cat" + k)
        d, i = cKDTree(coords(cat, "RA_ICRS", "DE_ICRS")).query(p, 2)
        if d[0] > 1:
            continue
        c = cat[i[0]]
        block = raw("xxl" + k).split("IX_52_3xlsopts:")[1].split("#Table")[0]
        rows = [s for s in block.splitlines() if s.strip()]
        prior = list(csv.DictReader(rows[:1] + rows[3:], delimiter="\t"))
        assert prior and min(np.linalg.norm(coords(prior) - p, axis=1)) < 2
        reject = any(
            r["zspec"].strip() or int(r["agn1000"]) != 0 or int(r["star"]) != 0
            for r in prior
        )
        return dict(
            catwise=c["Name"].strip(),
            catwise_sep=round(d[0], 4),
            catwise_neighbor=round(d[1], 4),
            catwise_color=round(float(c["W1mproPM"]) - float(c["W2mproPM"]), 3),
            XXL=prior[0]["Xcatname"].strip(),
            xxl_prior=reject,
            catwise_blend=d[1] < 6,
        )
    raise ValueError("Missing targeted cone")


def search_xmm():
    psr, mag = pulsars(raw("atnf"), raw("mag"))
    sim = cKDTree(coords(read("sim"), "ra", "dec"))
    reports = []
    rows = []
    selected = []
    for j, (_, _, r) in enumerate(FIELDS):
        key = str(j)
        x = read(key + "xm")
        if not x:
            continue
        w, g = read(key + "w"), read(key + "g")
        X, W, G = coords(x, "RA_ICRS", "DE_ICRS"), coords(w), coords(g, "ra", "dec")
        dw, iw = cKDTree(W).query(X, 2)
        dg, ig = cKDTree(G).query(W[iw[:, 0]], 2)
        trees = [sim] + [cKDTree(coords(read(key + k))) for k in ["mq", "r90", "c75"]]
        R = W[[admissible(v) for v in w]]
        density = len(R) / (
            2 * np.pi * (1 - np.cos(np.deg2rad(r + 0.02))) * 206264.806**2
        )
        rt = cKDTree(R)
        rng = np.random.default_rng(20261218 + j)
        a = np.deg2rad([float(s["RA_ICRS"]) for s in x])
        east = np.array([-np.sin(a), np.cos(a), np.zeros_like(a)]).T
        north = np.cross(X / 206264.806, east)
        hits = np.zeros(3, int)
        for _ in range(200):
            phi = rng.uniform(0, 2 * np.pi, len(X))
            off = np.sqrt(rng.uniform(625, 3600, len(X)))
            dist = rt.query(
                X
                + east * (off * np.cos(phi))[:, None]
                + north * (off * np.sin(phi))[:, None],
                distance_upper_bound=3.01,
            )[0]
            hits += (dist[:, None] <= [0.5, 1, 3]).sum(axis=0)
        report = dict(
            field=j,
            n=len(x),
            red=len(R),
            density_arcsec2=density,
            controls=200 * len(x),
            hits05=hits[0],
            hits1=hits[1],
            hits3=hits[2],
            good=0,
            matched=0,
            stationary=0,
            clear=0,
        )
        for i, s in enumerate(x):
            if (
                s["S"] != "0"
                or float(s["ext"]) != 0
                or float(s["srcML"]) < 12
                or not s["Flux8"].strip()
                or float(s["Flux8"]) <= 0
            ):
                continue
            report["good"] += 1
            v, t = w[iw[i, 0]], g[ig[i, 0]]
            if (
                dw[i, 0] > 3
                or dw[i, 1] < 10
                or dg[i, 0] > 0.8
                or dg[i, 1] < 6
                or not admissible(v)
            ):
                continue
            report["matched"] += 1
            if (
                not t["parallax"]
                or t["duplicated_source"] != "false"
                or float(t["ruwe"]) >= 1.5
            ):
                continue
            z, h = astro(t)
            if not 0 <= h <= 7.815:
                continue
            report["stationary"] += 1
            pos = G[ig[i, 0]]
            p = SkyCoord(float(t["ra"]), float(t["dec"]), unit="deg")
            at, mg = [p.separation(c).deg.min() for c in (psr, mag)]
            sep = [tree.query(pos)[0] for tree in trees]
            flags = [
                k for k, d in zip(["SIMBAD", "Milliquas", "R90", "C75"], sep) if d <= 10
            ]
            if min(at, mg) * 3600 <= 60:
                flags.append("pulsar")
            if t["in_qso_candidates"] == "true":
                flags.append("Gaia_QSO")
            col = float(v["W1mag"]) - float(v["W2mag"])
            chance = -np.expm1(-density * np.pi * dw[i, 0] ** 2)
            score = (
                -np.log10(chance)
                + np.log10(float(s["Flux8"]) / 1e-14)
                + 0.4 * (float(t["phot_g_mean_mag"]) - 20)
            )
            extra = {}
            if not flags:
                report["clear"] += 1
                extra = followup(pos)
                if extra["catwise_blend"]:
                    flags.append("CatWISE_neighbor")
                if extra["xxl_prior"]:
                    flags.append("XXL_prior")
            rows.append(
                dict(
                    field=j,
                    xmm=s["4XMM"],
                    source_id=t["source_id"],
                    color=round(col, 3),
                    g=t["phot_g_mean_mag"],
                    flux=s["Flux8"].strip(),
                    chi2=round(h, 5),
                    sep=round(dw[i, 0], 4),
                    score=round(score, 4),
                    veto="|".join(flags) or "follow_up",
                )
            )
            if flags:
                continue
            near = cKDTree(coords(read(key + "x"), "RA_ICRS", "DE_ICRS")).query(pos)[0]
            selected.append(
                dict(
                    avon_id=designation(p.ra.deg, p.dec.deg),
                    score=round(score, 4),
                    field=j,
                    icrs_ra_j2000_stationary_deg=t["ra"],
                    icrs_dec_j2000_stationary_deg=t["dec"],
                    gaia_epoch=2016.0,
                    status="archival AGN candidate requiring spectroscopy",
                    **t,
                    **{k: a.strip() for k, a in s.items()},
                    **{k: a.strip() for k, a in v.items()},
                    W1_W2=round(col, 3),
                    color_err=round(
                        np.hypot(float(v["e_W1mag"]), float(v["e_W2mag"])), 4
                    ),
                    chi2=round(h, 6),
                    p_zero=round(chi2.sf(h, 3), 6),
                    x_w_arcsec=round(dw[i, 0], 5),
                    x_g_arcsec=round(np.linalg.norm(X[i] - pos), 5),
                    w_g_arcsec=round(dg[i, 0], 5),
                    second_w_arcsec=round(dw[i, 1], 4),
                    second_g_arcsec=round(dg[i, 1], 4),
                    p_random_red=f"{chance:.8g}",
                    sim_arcsec=round(sep[0], 3),
                    mq_arcsec=round(sep[1], 3),
                    r90_arcsec=round(sep[2], 3),
                    c75_arcsec=round(sep[3], 3),
                    atnf_deg=round(at, 5),
                    mcgill_deg=round(mg, 5),
                    erass_arcsec=round(near, 3),
                    **extra,
                    flags="SIMBAD_snapshot_clear|MQ8_clear|R90_C75_clear|ATNF_McGill_clear|XXL_prior_photometry|W3_W4_limits|needs_spectroscopy",
                )
            )
        reports.append(report)
    write("xmm_fields.csv", reports)
    write("xmm_screen.csv", rows)
    assert selected
    write("candidates.csv", sorted(selected, key=lambda v: -v["score"]))


if __name__ == "__main__":
    search_xmm()
