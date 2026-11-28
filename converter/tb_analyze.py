"""Analyse a Twin Builder transient (.sdb): steady-state RMS/peak currents, power balance, ZVS/ZCS indicators."""
import sys, math, glob, re
import sdb_read
def analyse(path, f=120e3, n_last=8):
    names, series, keys = sdb_read.read_sdb(path)
    q = [n.decode() for n in names if "." in n.decode() and not n.decode().startswith("StSi")]
    t = series[0]; data = {nm: s for nm, s in zip(q, series[1:])}
    T = 1 / f; t_end = t[-1]; t0 = t_end - n_last * T
    idx = [i for i, x in enumerate(t) if x >= t0]
    def seg(nm): return [data[nm][i] for i in idx], [t[i] for i in idx]
    def mean(nm):
        v, tt = seg(nm); return sum((v[i] + v[i + 1]) / 2 * (tt[i + 1] - tt[i]) for i in range(len(v) - 1)) / (tt[-1] - tt[0])
    def rms(nm):
        v, tt = seg(nm); return math.sqrt(sum((v[i] ** 2 + v[i + 1] ** 2) / 2 * (tt[i + 1] - tt[i]) for i in range(len(v) - 1)) / (tt[-1] - tt[0]))
    def peak(nm):
        v, _ = seg(nm); return max(abs(x) for x in v)
    return q, t, data, mean, rms, peak, (idx[0], len(t))
if __name__ == "__main__":
    p = sys.argv[1]
    q, t, data, mean, rms, peak, (i0, n) = analyse(p)
    print("quantities:", q); print("points:", n, " t_end: %.3g s" % t[-1])
    for nm in q: print(f"{nm:14s} mean {mean(nm):10.4g}  rms {rms(nm):10.4g}  peak {peak(nm):10.4g}")
