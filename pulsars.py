import csv

import astropy.units as u
from astropy.coordinates import BarycentricMeanEcliptic, SkyCoord


def pulsars(db, mag):
    eq = []
    ec = []
    for rec in db.split("@"):
        d = {p[0]: p[1] for line in rec.splitlines() if len(p := line.split()) >= 2}
        if "RAJ" in d:
            eq.append((d["RAJ"], d["DECJ"]))
        elif "ELONG" in d:
            ec.append((float(d["ELONG"]), float(d["ELAT"])))
        else:
            assert "PSRJ" not in d

    def sky(rows):
        return SkyCoord(*map(list, zip(*rows)), unit=(u.hourangle, u.deg))

    a = sky(eq)
    b = SkyCoord(*map(list, zip(*ec)), unit=u.deg, frame=BarycentricMeanEcliptic()).icrs
    m = sky([(r["RA"], r["Decl"]) for r in csv.DictReader(mag.splitlines())])
    return SkyCoord([a, b]), m
