"""Step 1c: A prepared in |+> (chip 1 and chip 2 raw single shots). How much of D's lost contrast does an
outcome-conditioned virtual Z recover?

For each (amp, tau, arm), A's single-shot I quadrature is split into two outcomes with a two-Gaussian threshold (no |0>/|1>
reference preps exist in these runs, so the threshold is the midpoint of a 2-component Gaussian mixture fitted to the
shots at that setting). D's fringe P0(phi) is fitted per outcome (P0 = c0 + c1 cos phi + c2 sin phi, readout-corrected with
the conditional cal0/cal1 arms as in QM's analyse()). Then:
  C_uncond  - contrast of all shots (what D sees with no feedforward)
  C_k, th_k - contrast and phase given A's outcome k
  C_ffwd    - sum_k w_k C_k: the contrast D would have if a virtual Z of -th_k were applied conditioned on outcome k
              (exact for a frame rotation, which only shifts the fringe phase)
  dth       - th_0 - th_1, the branch-differential phase
Only settings where A's outcome is informative (bimodal I; on chip 2 tau >= 2 us) are meaningful; the script reports
the mixture separation so the reader can judge.
"""
import json
import sys
from pathlib import Path

import numpy as np
import xarray as xr

sys.path.insert(0, str(Path(__file__).parent))
from common import OUT  # noqa: E402

RAW = Path(__file__).resolve().parents[1] / "raw"


def fringe(p0, ph):
    X = np.stack([np.ones_like(ph), np.cos(ph), np.sin(ph)], 1)
    c, *_ = np.linalg.lstsq(X, p0, rcond=None)
    return 2 * np.hypot(c[1], c[2]), np.arctan2(c[2], c[1])  # C = 2*amplitude of P0 (P0 = (1 + C cos)/2)


def gmm_threshold(x, iters=200):
    lo, hi = np.percentile(x, [25, 75])
    mu = np.array([lo, hi]); sd = np.array([x.std() / 2] * 2); w = np.array([.5, .5])
    for _ in range(iters):
        pdf = w / sd * np.exp(-0.5 * ((x[:, None] - mu) / sd) ** 2)
        r = pdf / pdf.sum(1, keepdims=True)
        w = r.mean(0); mu = (r * x[:, None]).sum(0) / r.sum(0)
        sd = np.sqrt((r * (x[:, None] - mu) ** 2).sum(0) / r.sum(0)) + 1e-12
    order = np.argsort(mu); mu, sd, w = mu[order], sd[order], w[order]
    xs = np.linspace(mu[0], mu[1], 2001)
    f = w[0] / sd[0] * np.exp(-0.5 * ((xs - mu[0]) / sd[0]) ** 2) - w[1] / sd[1] * np.exp(-0.5 * ((xs - mu[1]) / sd[1]) ** 2)
    thr = xs[np.argmin(np.abs(f))]
    sep = abs(mu[1] - mu[0]) / np.sqrt(sd[0] * sd[1])
    return thr, sep, w


def run(chip):
    ds = xr.open_dataset(RAW / f"{chip}_plus_raw.nc")
    ph = ds.phase.values
    keys = list(zip(ds.amp.values.tolist(), ds.tau.values.tolist(), ds.arm.values.tolist()))
    ia = ds.ia_shots.values  # (shot, phase, position)
    dsh = ds.d_shots.values
    res = []
    for amp in sorted(set(k[0] for k in keys)):
        for tau in sorted(set(k[1] for k in keys)):
            pos = {k[2]: i for i, k in enumerate(keys) if k[0] == amp and k[1] == tau}
            if not pos:
                continue
            # one threshold per (amp, tau), from all arms' shots pooled (A's readout does not depend on D's arm)
            pool = np.concatenate([ia[:, :, i].ravel() for i in pos.values()])
            thr, sep, w = gmm_threshold(pool)
            sel = {i: ia[:, :, i] > thr for i in pos.values()}  # (shot, phase) True = outcome "1" (upper blob)

            def p0_of(i, mask=None):
                d = dsh[:, :, i]
                if mask is None:
                    return 1 - d.mean(0)
                n = mask.sum(0)
                return 1 - (d * mask).sum(0) / np.maximum(n, 1)

            out = dict(chip=chip, amp=amp, tau_ns=tau, mixture_separation=float(sep), weights=w.tolist())
            for arm in ("R", "E", "XY4", "CPMG8"):
                if arm not in pos:
                    continue
                i = pos[arm]
                m00 = p0_of(pos["cal0"]).mean(); m10 = p0_of(pos["cal1"]).mean()
                Cu, thu = fringe((p0_of(i) - m10) / (m00 - m10), ph)
                Ck, thk, wk = [], [], []
                for k, mask in enumerate((~sel[i], sel[i])):
                    c00 = p0_of(pos["cal0"], ~sel[pos["cal0"]] if k == 0 else sel[pos["cal0"]]).mean()
                    c10 = p0_of(pos["cal1"], ~sel[pos["cal1"]] if k == 0 else sel[pos["cal1"]]).mean()
                    C, th = fringe((p0_of(i, mask) - c10) / (c00 - c10), ph)
                    Ck.append(C); thk.append(th); wk.append(mask.mean())
                wk = np.array(wk) / sum(wk)
                out[arm] = dict(C_uncond=float(Cu), C_k=[float(c) for c in Ck], theta_k=[float(t) for t in thk],
                                w_k=wk.tolist(), C_ffwd=float(np.dot(wk, Ck)),
                                dtheta=float(np.angle(np.exp(1j * (thk[0] - thk[1])))))
            res.append(out)
    return res


if __name__ == "__main__":
    allres = {}
    for chip in ("chip1", "chip2"):
        if not (RAW / f"{chip}_plus_raw.nc").exists():
            continue
        allres[chip] = run(chip)
        for r in allres[chip]:
            print(f"{chip} a={r['amp']:.1f} tau={r['tau_ns']:5d} ns  A-blob separation {r['mixture_separation']:.1f}"
                  f"  w={np.round(r['weights'], 2)}")
            for arm in ("R", "E", "XY4", "CPMG8"):
                if arm in r:
                    v = r[arm]
                    print(f"    {arm:5s} C_uncond {v['C_uncond']:.2f}  C|0 {v['C_k'][0]:.2f}  C|1 {v['C_k'][1]:.2f}"
                          f"  feedforward {v['C_ffwd']:.2f}  dtheta {v['dtheta']:+.2f} rad")
    (OUT / "plus_postselect.json").write_text(json.dumps(allres, indent=1))
