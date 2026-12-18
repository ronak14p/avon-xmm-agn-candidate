"""Validate the full input manifest, coordinate joins and scientific release."""

import csv
import gzip
import json
import math
import re
import subprocess
import sys
from pathlib import Path

from astropy.coordinates import SkyCoord
from scipy.stats import chi2

from run import astro, designation, pulsars, raw, read, sha


def table(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def check():
    assert __debug__
    sources = json.loads(Path("manifest.json").read_text())
    assert {m["file"] for m in sources.values()} == {
        str(p) for p in Path("data").glob("*")
    }
    for key, m in sources.items():
        assert sha(m["file"]) == m["sha256"], key
        assert m["url"].startswith("https://") and len(m["download_sha256"]) == 64
        assert b"<html" not in gzip.decompress(Path(m["file"]).read_bytes()).lower()
    if "--replay" in sys.argv:
        before = {p: sha(p) for p in Path(".").glob("*.csv")}
        subprocess.run([sys.executable, "run.py"], check=True)
        assert all(sha(p) == s for p, s in before.items())
    psr, mag = pulsars(raw("atnf"), raw("mag"))
    assert (len(psr), len(mag)) == (4503, 31)
    r = table("candidates.csv")
    assert len(r) == 1 and len(table("comparisons.csv")) == 3
    assert all(
        t["prior_color18"] == t["prior_color22"] == "T"
        for t in table("comparisons.csv")
    )
    counts = table("xmm_fields.csv")
    assert [
        sum(int(t[k]) for t in counts)
        for k in [
            "n",
            "good",
            "matched",
            "stationary",
            "clear",
            "hits05",
            "hits1",
            "hits3",
        ]
    ] == [13659, 7886, 822, 565, 2, 404, 1525, 13410]
    assert len(table("xmm_screen.csv")) == 565
    for c in r:
        a, d = map(float, [c["ra"], c["dec"]])
        assert designation(a, d) == c["avon_id"] == "AVON-Q-J233436-563336"
        assert c["icrs_ra_j2000_stationary_deg"] == c["ra"]
        assert c["icrs_dec_j2000_stationary_deg"] == c["dec"]
        g = next(t for t in read("6g") if t["source_id"] == c["source_id"])
        assert all(c[k] == v for k, v in g.items())
        p = SkyCoord(a, d, unit="deg")
        for k, j in [("RA_ICRS", "DE_ICRS"), ("RAJ2000", "DEJ2000")]:
            s = p.separation(SkyCoord(float(c[k]), float(c[j]), unit="deg")).arcsec
            assert (
                abs(s - float(c["x_g_arcsec" if k == "RA_ICRS" else "w_g_arcsec"]))
                < 1e-5
            )
        assert p.separation(psr).deg.min() > 1 and p.separation(mag).deg.min() > 17
        for k in ["sim", "6mq", "6r90", "6c75"]:
            rows = read(k)
            x, y = ("ra", "dec") if k == "sim" else ("RAJ2000", "DEJ2000")
            sky = SkyCoord(
                [float(t[x]) for t in rows], [float(t[y]) for t in rows], unit="deg"
            )
            assert p.separation(sky).arcsec.min() > 10
        z, h = astro(g)
        assert h < 7.815 and abs(chi2.sf(h, 3) - float(c["p_zero"])) < 1e-6
        assert float(c["catwise_neighbor"]) > 6 and c["xxl_prior"] == "False"
        assert c["qph"] == "ABUU" and c["S"] == "0" and c["Nd"] == "2"
        assert abs(float(c["W1mag"]) - float(c["W2mag"]) - float(c["W1_W2"])) < 1e-6
        den = float(counts[-1]["density_arcsec2"])
        assert (
            abs(
                -math.expm1(-math.pi * den * float(c["x_w_arcsec"]) ** 2)
                - float(c["p_random_red"])
            )
            < 1e-8
        )
    for p in [*Path(".").glob("*"), *Path("data").glob("*")]:
        if p.is_dir() or p.name.startswith("."):
            continue
        if p.suffix == ".pdf":
            b = subprocess.check_output(["pdftotext", p, "-"])
        elif p.suffix == ".gz":
            b = gzip.decompress(p.read_bytes())
        else:
            b = p.read_bytes()
        assert b"/" + b"home/" not in b
        if b"@" not in b:
            continue
        assert not re.search(
            rb"[a-zA-Z0-9._%+-]+@[a-zA-Z0-9.-]+\.[A-Za-z]{2,}", b
        ), p
    assert b"Ronak Patel" in subprocess.check_output(["pdftotext", "main.pdf", "-"])
    print(len(sources), "archive inputs verified. Scientific and privacy checks OK.")


if __name__ == "__main__":
    check()
