"""Exact central Bianco--Resta marker for open square QWZ samples.

Run with Python, NumPy, SciPy and Matplotlib. The process pool is limited to
two single-threaded BLAS workers. Existing completed samples can be resumed.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import csv
import multiprocessing
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/bulk"
FIGS = ROOT / "figs/bulk"
SX = np.array([[0, 1], [1, 0]])
SY = np.array([[0, -1j], [1j, 0]])
SZ = np.diag([1, -1])
CHANNELS = {"sigma0": np.eye(2), "sigmaz": SZ, "sigmax": SX, "sigmay": SY}
STRENGTHS = (2, 3, 4, 5, 6, 8.5)


def sample_mark(task):
    size, mass, width, channel, seed = task
    sites = np.arange(size ** 2).reshape(size, size)
    x, y = np.indices(sites.shape)
    x = np.repeat(x.ravel(), 2)
    y = np.repeat(y.ravel(), 2)
    rng = np.random.default_rng(np.random.SeedSequence(
        [19037, size, round(1000*mass), round(1000*width), seed]))
    field = rng.uniform(-width / 2, width / 2, size ** 2)
    dimension = 2 * size ** 2
    h = np.zeros((dimension, dimension), dtype=complex, order="F")
    orbital = np.arange(2)
    def blocks(row, col, block):
        h[2*row[:, None, None] + orbital[None, :, None],
          2*col[:, None, None] + orbital[None, None, :]] = block
    blocks(sites.ravel(), sites.ravel(), mass*SZ + field[:, None, None]*CHANNELS[channel])
    for r, s, spin in ((sites[1:], sites[:-1], SX), (sites[:, 1:], sites[:, :-1], SY)):
        t = (SZ + 1j * spin) / 2
        blocks(r.ravel(), s.ravel(), t)
        blocks(s.ravel(), r.ravel(), t.conj().T)

    energy, vectors = eigh(h, overwrite_a=True, check_finite=False, driver="evd")
    occupied = vectors[:, :np.count_nonzero(energy < 0)]
    # Diag(PXY P) is real. Diag(PXPYP) gives the marker with +4pi Im.
    x = x - (size-1)/2
    y = y - (size-1)/2
    px = occupied.conj().T @ (x[:, None]*occupied)
    py = occupied.conj().T @ (y[:, None]*occupied)
    map_requested = size == 24 and mass == 2.2 and channel == "sigma0" and seed == 0 and width in (0, 4, 8.5)
    central = (abs(x) < size/4) & (abs(y) < size/4)
    rows = occupied if map_requested else occupied[central]
    # diag[ U X Y U^dagger ] = rows of U X dotted with conjugates of U Y.
    local = 4*np.pi*np.einsum("ij,ij->i", rows @ px, (rows @ py).conj()).imag
    if map_requested:
        marker = local.reshape(size, size, 2).sum(axis=2)
        np.savez_compressed(DATA / f"marker_map_W{width:g}.npz", marker=marker, field=field.reshape(size,size))
        if abs(marker.sum()) > 1.e-5:
            raise ArithmeticError("Whole open-sample marker trace must vanish")
        local = local[central]
    mean = local.sum() / (size//2)**2
    return [size,mass,width,channel,seed,mean,float(np.min(np.abs(energy)))]


def load_rows():
    path = DATA / "marker_samples.csv"
    if not path.exists():
        return []
    with path.open(newline="") as f:
        return [[int(r["L"]),float(r["m"]),float(r["W"]),r["channel"],int(r["seed"]),
                 float(r["mean"]),float(r["min_abs_E"])] for r in csv.DictReader(f)]


def summary(rows):
    grouped = {}
    for size,mass,width,channel,_,mean,_ in rows:
        keys = CHANNELS if width == 0 else (channel,)
        for key in keys:
            grouped.setdefault((size,mass,width,key), []).append(mean)
    temp = DATA / "marker_summary.tmp"
    with temp.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("L","m","W","channel","n","mean","sem"))
        for key, v in sorted(grouped.items()):
            se = np.std(v, ddof=1) / np.sqrt(len(v)) if len(v)>1 else (0 if key[2]==0 else np.nan)
            writer.writerow([*key,len(v),np.mean(v),se])
    temp.replace(DATA / "marker_summary.csv")


def run():
    DATA.mkdir(parents=True, exist_ok=True)
    jobs = [(24,m,0,"sigma0",0) for m in (1,2.2)]
    jobs += [(24,2.2,w,ch,k) for k in range(8) for w in STRENGTHS for ch in CHANNELS]
    jobs += [(s,2.2,4,ch,k) for k in range(4) for s in (32,40) for ch in CHANNELS]
    rows = load_rows()
    completed = {tuple(r[:5]) for r in rows}
    pending = [job for job in jobs if job not in completed]
    with (DATA / "marker_samples.csv").open("a",newline="") as f:
        writer = csv.writer(f)
        if not rows:
            writer.writerow(("L","m","W","channel","seed","mean","min_abs_E"))
        with multiprocessing.get_context("spawn").Pool(2) as workers:
            for row in workers.imap_unordered(sample_mark, pending):
                rows.append(row)
                writer.writerow(row)
                f.flush()
                if len(rows) % 12 == 0:
                    summary(rows)
                    print(f"Completed {len(rows)} / {len(jobs)}", flush=True)
    summary(rows)


if __name__ == "__main__":
    run()
