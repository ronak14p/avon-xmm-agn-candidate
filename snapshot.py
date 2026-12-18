import numpy as np
import pyarrow.parquet as pq


def extract(path, centers):
    rows = []
    for b in pq.ParquetFile(path).iter_batches(
        columns=["ra", "dec", "main_id", "otype"]
    ):
        a, d = [b[k].to_numpy(zero_copy_only=False) for k in ["ra", "dec"]]
        mask = np.zeros(len(a), bool)
        for ra, dec, r in centers:
            mask |= (abs(a - ra) < 2 * (r + 0.15)) & (abs(d - dec) < r + 0.15)
        rows.extend(b.filter(mask).to_pylist())
    return rows
