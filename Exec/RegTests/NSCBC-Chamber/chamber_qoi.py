#!/usr/bin/env python3
"""Lesson-9 T7 quantities of interest: the two-run comparison table.

    ./chamber_qoi.py vent plenum [--sigma16 vent-sigma16] [--xvent 1.2]
                     [--xlo X] [--ymask ylo,yhi]
                     [--xvent2 X] [--xlo2 X] [--ymask2 ylo,yhi]
                     [--tpeak-min T]

The overpressure peak is the end-of-burn one: the maximum of the closed-end
trace once the chamber is half burnt, or after --tpeak-min T [s] if given.

--xvent/--xlo/--ymask define the chamber region of the first run (and of
--sigma16).  The second run uses the same region unless any of --xvent2,
--xlo2, --ymask2 is given, in which case its region is built from those alone
(unset ones take the defaults: xvent 1.2, no xlo, no ymask).  So box against
the straight-duct plenum is

    ./chamber_qoi.py runs/box runs/plenum --xvent 1.405 --xlo 0.205 \
        --ymask 0.305,0.605 --xvent2 1.2

Builds on chamber_metrics.py's per-plotfile trace (and shares its fielddump
protocol) but computes the DIFFERENCE quantities the README's Status table
needs:

  * peak-aligned overpressure difference (peaks aligned, not clocks --
    ignition transients differ between the two variants),
  * the volume balance V'_comb - V'_vent, whose zero crossing must mark the
    pressure peak (V'_comb = (1 - 1/sigma_exp) (dV_burnt/dt + Q_burnt), Q_burnt
    the burnt share of the vent flux -- exact at a pressure extremum whether
    the vent passes fresh or burnt gas -- with sigma_exp measured from the
    run's own burnt/fresh densities, not assumed),
  * the post-peak ring-down: dominant frequency and exponential decay rate
    of the closed-end trace, where the boundary's reflection coefficient is
    directly visible.

Traces are cached to <rundir>-traces.csv beside the run directory (NOT inside
it -- a live run may still be writing there), keyed on the region options;
a cache whose key or row count does not match is re-extracted, and deleting
it forces re-extraction.  Only directories matching plt<digits> exactly are
read, so plt*.old.* collision debris is ignored, and they are taken in step
order (plt100000 after plt99975, not among plt10xxx).  Needs numpy and
fielddump (Verification/NSCBCFields) on PATH or via FIELDDUMP.
"""
import hashlib
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

FIELDDUMP = os.environ.get("FIELDDUMP", "fielddump")
PAMB = 1013250.0
GAMMA_EFF = 1.4          # only used for the compressibility cross-check line


def dump(plt, var, scratch):
    out = os.path.join(scratch, "f.dat")
    subprocess.run([FIELDDUMP, plt, var, out], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(out) as fh:
        fh.readline()
        nx, ny, xlo, ylo, dx, dy, t = fh.readline().split()
        nx, ny = int(nx), int(ny)
        a = np.loadtxt(fh).reshape(ny, nx)
    return a, float(dx), float(dy), float(t), float(xlo), float(ylo)


COLS = "t,dp_closed,dp_mean,burnt_frac,Vdot_vent,sigma_exp,Qburnt_vent"


def extract(rundir, xvent, scratch, xlo_ch=None, ymask=None):
    """One row per plotfile, in time order: t, dp_closed, dp_mean,
    burnt_frac, Vdot_vent, sigma_exp, Qburnt_vent.  Cached beside (not
    inside) the run directory, keyed on the region options and on the
    plotfiles themselves (names and Header modification times), so a rerun
    into the same directory re-extracts.

    The progress variable is referenced to the fresh H2 mass fraction carried
    as a running maximum from plt00000 on, so a fully burnt chamber stays
    burnt_frac ~ 1 after the last fresh cell is gone.

    For the EB box variants pass --xlo (the chamber's back wall) and
    --ymask ylo,yhi (the chamber's interior rows): the chamber region is
    then the interior cavity rather than "everything left of the vent",
    which in the box would sweep in plenum rows and EB wall cells.
    EB-covered cells (vfrac = 0) are excluded everywhere; a plotfile without
    vfrac (no EB) has none.
    """
    cache = rundir.rstrip("/") + "-traces.csv"
    plts = sorted((p for p in os.listdir(rundir)
                   if re.fullmatch(r"plt\d+", p)
                   and os.path.isdir(os.path.join(rundir, p))),
                  key=lambda p: int(p[3:]))
    stamp = hashlib.sha1()
    for p in plts:
        hdr = os.path.join(rundir, p, "Header")
        mt = os.stat(hdr).st_mtime_ns if os.path.exists(hdr) else 0
        stamp.update(f"{p}:{mt};".encode())
    key = (f"key xvent={xvent!r} xlo={xlo_ch!r} ymask={ymask!r} cols={COLS}"
           f" plts={stamp.hexdigest()[:16]}")
    if os.path.exists(cache):
        with open(cache) as fh:
            ckey = fh.readline()[1:].strip()
        rows = np.loadtxt(cache, delimiter=",", ndmin=2)
        if ckey != key:
            print(f"# cache {cache} was built with different options or "
                  f"plotfiles ({ckey}) -- re-extracting", file=sys.stderr)
        elif rows.shape[0] == len(plts):
            return rows[np.argsort(rows[:, 0], kind="stable")]
        else:
            print(f"# cache {cache} has {rows.shape[0]} rows, run has "
                  f"{len(plts)} plotfiles -- re-extracting", file=sys.stderr)
    if not plts:
        sys.exit(f"no plt<digits> directories in {rundir}")
    rows = []
    y_fresh = 0.0
    for n, p in enumerate(plts):
        f = os.path.join(rundir, p)
        pr, dx, dy, t, xlo, ylo = dump(f, "pressure", scratch)
        rho, *_ = dump(f, "density", scratch)
        rH2, *_ = dump(f, "rho_H2", scratch)
        u, *_ = dump(f, "x_velocity", scratch)
        i0 = 0 if xlo_ch is None else int(round((xlo_ch - xlo) / dx))
        nx_ch = int(round((xvent - xlo) / dx))       # vent-plane column
        iv = min(nx_ch, pr.shape[1]) - 1
        ny = pr.shape[0]
        j0, j1 = 0, ny
        if ymask is not None:
            j0 = int(round((ymask[0] - ylo) / dy))
            j1 = int(round((ymask[1] - ylo) / dy))
        try:
            vf, *_ = dump(f, "vfrac", scratch)
            live = vf > 0.0                          # excludes covered EB cells
        except subprocess.CalledProcessError:
            live = np.ones_like(rho, dtype=bool)     # no EB: all fluid
        ch = np.zeros_like(live)
        ch[j0:j1, i0:nx_ch] = True
        ch &= live
        if not ch.any():
            sys.exit(f"{f}: the chamber region (xvent={xvent}, xlo={xlo_ch}, "
                     f"ymask={ymask}) selects no fluid cells on this "
                     f"{pr.shape[1]}x{ny} grid (dx={dx:g}, dy={dy:g}); wrong "
                     f"region for this run? (see --xvent2/--xlo2/--ymask2)")
        with np.errstate(invalid="ignore", divide="ignore"):
            y_h2 = np.where(live, rH2 / np.maximum(rho, 1e-30), 0.0)
        y_fresh = max(y_fresh, y_h2[ch].max())    # carried from plt00000
        c = np.where(ch, np.clip(1.0 - y_h2 / max(y_fresh, 1e-30), 0.0, 1.0),
                     0.0)
        burnt, fresh = ch & (c > 0.9), ch & (c < 0.1)
        sigma_exp = (rho[fresh].mean() / rho[burnt].mean()
                     if burnt.any() and fresh.any() else np.nan)
        closed = np.zeros_like(live)
        closed[j0:j1, i0:i0 + (nx_ch - i0) // 10 + 1] = True
        closed &= live
        vent = live[:, iv] if ymask is None else (live[:, iv] &
                                                  (np.arange(ny) >= j0) &
                                                  (np.arange(ny) < j1))
        rows.append([t,
                     pr[closed].mean() - PAMB,
                     pr[ch].mean() - PAMB,
                     c[ch].mean() if ch.any() else np.nan,
                     u[vent, iv].sum() * dy,
                     sigma_exp,
                     (u[vent, iv] * c[vent, iv]).sum() * dy])
        if n % 40 == 0:
            print(f"#   {rundir}: {n}/{len(plts)}", file=sys.stderr)
    rows = np.array(rows)
    rows = rows[np.argsort(rows[:, 0], kind="stable")]
    np.savetxt(cache, rows, delimiter=",", header=key + "\n" + COLS)
    return rows


BURNT_PEAK = 0.5   # end-of-burn peak: searched where burnt_frac >= this
TPEAK_MIN = None   # --tpeak-min: search from this time [s] instead


def peak(tr):
    """Time and value of the END-OF-BURN overpressure peak (parabolic
    through the plotfile samples): the maximum of dp_closed once the chamber
    is at least BURNT_PEAK burnt, or after --tpeak-min if given.  A global
    maximum would pick an early buildup hump instead (the plenum variant has
    one near 0.6 ms, above its end-of-burn peak), and the peak shift and the
    ring-down window would follow it into the burn."""
    t, dp, bf = tr[:, 0], tr[:, 1], tr[:, 3]
    if TPEAK_MIN is not None:
        win = t >= TPEAK_MIN
    else:
        win = np.nan_to_num(bf) >= BURNT_PEAK
    if not win.any():
        print(f"# peak: no sample in the search window (burnt_frac >= "
              f"{BURNT_PEAK} / --tpeak-min {TPEAK_MIN}); using the global "
              f"maximum", file=sys.stderr)
        win = np.ones_like(t, dtype=bool)
    i0 = int(np.argmax(win))           # the window is [i0, end)
    i = i0 + int(np.argmax(dp[i0:]))
    # Refine only a true interior maximum of the window: at the window's
    # first sample (a window opening on a falling edge) or at the trace's
    # last, the parabola's vertex lies outside the samples and is an
    # extrapolation, unbounded as the decline straightens.
    if (i0 < i < len(t) - 1) and (dp[i - 1] <= dp[i] >= dp[i + 1]):
        # Vertex of the parabola through the three samples, on their own
        # (possibly non-uniform) spacing: a restart with another plot_per
        # leaves the cadence uneven.
        h0, h1 = t[i] - t[i - 1], t[i + 1] - t[i]
        d0, d1 = (dp[i] - dp[i - 1]) / h0, (dp[i + 1] - dp[i]) / h1
        curv = (d1 - d0) / (h0 + h1)          # half the second derivative
        if curv < 0.0:
            slope = d0 + curv * h0            # first derivative at t[i]
            s = min(max(-slope / (2.0 * curv), -h0), h1)
            return t[i] + s, dp[i] + slope * s + curv * s * s
    return t[i], dp[i]


def vdot_balance(tr, area):
    """V'_comb - V'_vent on the trace grid, and its zero crossing nearest
    the pressure peak.

    V'_comb = (1 - 1/sigma_exp) * (area * d(burnt_frac)/dt + Q_burnt_vent):
    the burnt volume grows by sigma*mdot/rho_u but loses what the vent
    carries out burnt, so (1 - 1/sigma)(dV_b/dt + Q_b) = (sigma - 1) mdot/rho_u
    exactly wherever dp/dt = 0, whether the vent passes fresh or burnt gas
    (the bare (sigma - 1) dV_b/dt is sigma x too large while fresh charge is
    venting)."""
    t, bf, vv, se, qb = tr[:, 0], tr[:, 3], tr[:, 4], tr[:, 5], tr[:, 6]
    se = np.where(np.isfinite(se), se, np.nanmedian(se))
    vcomb = (1.0 - 1.0 / se) * (area * np.gradient(bf, t) + qb)
    bal = vcomb - vv
    tp, _ = peak(tr)
    sign = np.sign(bal)
    zc = np.nonzero(np.diff(sign) != 0)[0]
    if len(zc) == 0:
        return bal, np.nan, tp
    i = zc[np.argmin(np.abs(t[zc] - tp))]
    tz = t[i] - bal[i] * (t[i + 1] - t[i]) / (bal[i + 1] - bal[i])
    return bal, tz, tp


def ringdown(tr, t_from, min_periods=3.0):
    """Dominant frequency (FFT, parabolic peak interpolation) and decay rate
    (log-linear fit through the rectified extrema) of dp_closed after t_from.
    Returns f [Hz], lambda [1/s], n_extrema; lambda is NaN (n/a) when the
    detrended window holds fewer than min_periods periods of the mode."""
    m = tr[:, 0] >= t_from
    t, dp = tr[m, 0], tr[m, 1]
    if len(t) < 8:
        return np.nan, np.nan, 0
    # The FFT bins and the one-period boxcar assume a uniform cadence; a
    # restart with another plot_per breaks it.  Resample such a trace onto
    # its finest spacing (linear: it adds no content, but keeps every
    # sample and labels the frequencies right).
    dts = np.diff(t)
    dt = float(np.min(dts))
    if not dt > 0:
        raise SystemExit("ringdown: repeated sample times in the trace")
    if np.max(dts) > 1.01 * dt:
        print(f"# ringdown: plotfile spacing varies ({dt:.3g} to "
              f"{np.max(dts):.3g} s); resampled onto {dt:.3g} s",
              file=sys.stderr)
        tu = t[0] + dt * np.arange(int(np.floor((t[-1] - t[0]) / dt)) + 1)
        dp = np.interp(tu, t, dp)
        t = tu

    def peak_freq(s):
        sp = np.abs(np.fft.rfft(s * np.hanning(len(s))))
        fr = np.fft.rfftfreq(len(s), dt)
        i = 1 + int(np.argmax(sp[1:]))
        if i < len(sp) - 1 and sp[i - 1] <= sp[i] >= sp[i + 1]:
            a, b, c = sp[i - 1], sp[i], sp[i + 1]
            den = a - 2 * b + c
            i = i + (0.5 * (a - c) / den if den != 0.0 else 0.0)
        return float(i * fr[1])

    # first guess of the mode from the differenced trace (differencing
    # weights the spectrum by f, so a smooth burn-out trend cannot win), then
    # detrend with a centred moving mean exactly one period of that mode
    # wide: the boxcar has its null there, so the baseline keeps the trend
    # but none of the mode.  mode="valid" -- no zero padding at the ends --
    # and t, dp trimmed by w//2 on each side to stay aligned with it.
    f0 = peak_freq(np.diff(dp))
    w = max(5, int(round(1.0 / (f0 * dt))) | 1) if f0 > 0 else len(t)
    h = w // 2
    if len(t) - 2 * h < 8:
        return f0, np.nan, 0
    base = np.convolve(dp, np.ones(w) / w, mode="valid")
    t, s = t[h:len(t) - h], dp[h:len(dp) - h] - base
    f = peak_freq(s)
    if not f > 0 or (t[-1] - t[0]) * f < min_periods:
        return f0, np.nan, 0           # too few periods: f is a rough guess
    # extrema of |s|: local maxima of the rectified signal
    ex = [(t[j], abs(s[j])) for j in range(1, len(s) - 1)
          if abs(s[j]) >= abs(s[j - 1]) and abs(s[j]) >= abs(s[j + 1])
          and abs(s[j]) > 0]
    if len(ex) < 3:
        return f, np.nan, len(ex)
    t_ex, a_ex = np.array(ex).T
    lam = -np.polyfit(t_ex, np.log(a_ex), 1)[0]
    return f, float(lam), len(ex)


def main():
    argv = sys.argv[1:]

    def opt(name, conv):
        if name not in argv:
            return None
        i = argv.index(name)
        v = conv(argv[i + 1])
        del argv[i:i + 2]
        return v

    def pair(v):
        return tuple(float(x) for x in v.split(","))

    xvent, xlo_ch, ymask = opt("--xvent", float), opt("--xlo", float), \
        opt("--ymask", pair)
    xvent2, xlo2, ymask2 = opt("--xvent2", float), opt("--xlo2", float), \
        opt("--ymask2", pair)
    s16dir = opt("--sigma16", str)
    global TPEAK_MIN
    TPEAK_MIN = opt("--tpeak-min", float)
    reg1 = (1.2 if xvent is None else xvent, xlo_ch, ymask)
    if xvent2 is None and xlo2 is None and ymask2 is None:
        reg2 = reg1
    else:
        reg2 = (1.2 if xvent2 is None else xvent2, xlo2, ymask2)
    vent_dir, plenum_dir = argv[0], argv[1]

    def area(reg):
        """chamber cross-section per unit depth [cm^2]"""
        xv, xl, ym = reg
        return (xv - (0.0 if xl is None else xl)) * (
            0.3 if ym is None else ym[1] - ym[0])

    with tempfile.TemporaryDirectory() as scratch:
        tv = extract(vent_dir, reg1[0], scratch, *reg1[1:])
        tp_ = extract(plenum_dir, reg2[0], scratch, *reg2[1:])
        ts = (extract(s16dir, reg1[0], scratch, *reg1[1:])
              if s16dir else None)

    rows = {}
    for name, tr, reg in [("vent", tv, reg1), ("plenum", tp_, reg2)] + (
            [("vent-sigma16", ts, reg1)] if ts is not None else []):
        t_pk, dp_pk = peak(tr)
        _, t_zc, _ = vdot_balance(tr, area(reg))
        f, lam, nex = ringdown(tr, t_pk + 5e-4)
        rows[name] = (t_pk, dp_pk, t_zc, f, lam, nex)

    print("\nPer-variant:")
    print(f"{'variant':>14} {'t_peak [ms]':>12} {'dp_peak':>9} "
          f"{'t(Vdot=0) [ms]':>15} {'f_ring [kHz]':>13} "
          f"{'lambda [1/s]':>13} {'n_ext':>6}")
    for k, (t_pk, dp_pk, t_zc, f, lam, nex) in rows.items():
        lam_s = f"{lam:13.1f}" if np.isfinite(lam) else f"{'n/a':>13}"
        print(f"{k:>14} {1e3*t_pk:12.4f} {dp_pk:9.1f} {1e3*t_zc:15.4f} "
              f"{1e-3*f:13.3f} {lam_s} {nex:6d}")

    # peak-aligned difference, vent - plenum, on the vent trace's grid
    t_pv, _ = peak(tv)
    t_pp, _ = peak(tp_)
    shift = t_pv - t_pp
    tt = tv[:, 0]
    dpl = np.interp(tt - shift, tp_[:, 0], tp_[:, 1],
                    left=np.nan, right=np.nan)
    d = tv[:, 1] - dpl
    ok = np.isfinite(d)
    pre = ok & (tt < t_pv)
    post = ok & (tt >= t_pv)
    print("\nPeak-aligned difference (vent - plenum), closed-end trace:")
    print(f"  peak shift        : {1e3*shift:+.4f} ms "
          f"(vent {1e3*t_pv:.4f}, plenum {1e3*t_pp:.4f})")
    if pre.any():
        print(f"  buildup  max|d|   : {np.abs(d[pre]).max():9.1f} dyn/cm^2")
    if post.any():
        print(f"  ringdown max|d|   : {np.abs(d[post]).max():9.1f} dyn/cm^2")
        print(f"  ringdown rms d    : {np.sqrt(np.mean(d[post]**2)):9.1f}"
              " dyn/cm^2")

    print("\nREADME table (markdown):")
    print("| variant | t_peak [ms] | dp_peak [dyn/cm^2] | t(Vdot=0) [ms] |"
          " f_ring [kHz] | decay [1/s] |")
    print("|---|---|---|---|---|---|")
    for k, (t_pk, dp_pk, t_zc, f, lam, _) in rows.items():
        lam_s = f"{lam:.0f}" if np.isfinite(lam) else "n/a"
        print(f"| {k} | {1e3*t_pk:.3f} | {dp_pk:.0f} | {1e3*t_zc:.3f} |"
              f" {1e-3*f:.2f} | {lam_s} |")


if __name__ == "__main__":
    main()
