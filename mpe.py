import csv
import io
import shutil
import tarfile
import tempfile

import numpy as np
from astropy.io import fits


def subset(path, key, names):
    cols = ["IAUNAME"]
    if key == "main":
        cols += "RADEC_ERR POS_ERR DET_LIKE_0 EXT ML_FLUX_ERR_1 FLAG_SP_SNR FLAG_SP_BPS FLAG_SP_SCL FLAG_SP_LGA FLAG_SP_GC_CONS FLAG_NO_RADEC_ERR FLAG_NO_CTS_ERR FLAG_OPT".split()
    else:
        cols += "NWAY_p_any NWAY_p_i NWAY_match_flag zspec_compilation clean bestCTP exgal".split()
        cols += dict(
            GDR3="GDR3_source_id_1 AGN Hamstar_coronal",
            CW2020="CW2020_source_id CW2020_RA_1 CW2020_DEC_1 CW2020_w1mpro CW2020_w2mpro",
            LS10="LS10_RA LS10_DEC LS10_TYPE has_Salvato18_AGN_colors has_Salvato22_AGN_colors class_gal_exgal class_jetted zspec_proprietary zphot zphot_lower1sigma zphot_upper1sigma zphot_lower3sigma zphot_upper3sigma with_Quaia with_GaiaQSO with_R90 coronal",
        )[key].split()
    with tempfile.NamedTemporaryFile(dir=".") as f, tarfile.open(path) as t:
        shutil.copyfileobj(t.extractfile(t.next()), f)
        f.flush()
        with fits.open(f.name, character_as_bytes=True, logical_as_bytes=True) as h:
            d = h[1].data

            def col(k):
                return d[k].reshape(-1)

            idx = np.flatnonzero(np.isin(col("IAUNAME"), np.array(names, dtype="S23")))
            buf = io.StringIO()
            w = csv.writer(buf)
            w.writerow(cols)
            for row in zip(*(col(k)[idx] for k in cols)):
                w.writerow(
                    [
                        v.decode().strip().strip(chr(0))
                        if isinstance(v, bytes)
                        else str(v)
                        for v in row
                    ]
                )
            return buf.getvalue().encode()
