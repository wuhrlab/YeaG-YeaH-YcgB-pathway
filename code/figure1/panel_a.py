"""Panel A of Figure 1: the workflow pictures and the growth curve of the three cultures.

Workflow: three crops of one strip image (assets/figure1/workflow_strip.png, a BioRender drawing) with their labels.

Growth curve: every OD600 reading between 3 h and 24 h of each of the three cultures (thin grey lines with small
markers), their mean (black line), the sampling times of the proteomics samples (grey vertical lines and black
dots on the mean) and the dashed onset line. The readings of the experiment (sample 0 to 36 = 0 h to 51 h, OD600 of
cultures 1 to 3) are written out below (READINGS).

report() prints the numbers on the growth of the cultures (spread between cultures, plateau, doubling time,
time of growth arrest).

Usage: imported by plot_figure1.py. Run on its own, the module prints the numbers only.
"""
import numpy as np, matplotlib.image as mpimg

# ------------------------------------------------------------------ workflow pictures
CROPS = {"flask":     dict(l=0.00000, r=0.77891, t=0.23240, b=0.35069),
         "digestion": dict(l=0.52083, r=0.24411, t=0.23239, b=0.35070),
         "ms":        dict(l=0.79505, r=0.00523, t=0.30693, b=0.43245)}
STEPS = [("flask",     "3 biological replicates\ngrown in N-limited medium,\n18 time points each"),
         ("digestion", "Digestion and\nTMTpro labeling,\none 18-plex per replicate"),
         ("ms",        "LC-MS")]

def crop(img, c):
    h, w = img.shape[:2]
    return img[int(c["t"]*h):int((1-c["b"])*h), int(c["l"]*w):int((1-c["r"])*w)]

def draw_workflow(ax, strip_path, ink="#0b0b0b", muted="#52514e"):
    strip = mpimg.imread(strip_path)
    ax.set_xlim(0, 3); ax.set_ylim(0, 1); ax.axis("off")
    for i, (key, label) in enumerate(STEPS):
        sub = crop(strip, CROPS[key])
        ax.imshow(sub, extent=[i + .06, i + .82, .30, .98], aspect="auto",
                  interpolation="bilinear", zorder=2)
        ax.text(i + .44, .24, label, ha="center", va="top", fontsize=6.8, color=ink,
                linespacing=1.35)
        if i < len(STEPS) - 1:
            ax.annotate("", xy=(i + 1.02, .64), xytext=(i + .86, .64),
                        arrowprops=dict(arrowstyle="-|>", color=muted, lw=1.2,
                                        shrinkA=0, shrinkB=0))


# ---------------------------------------------------------------------------------------------------
# THE ONE LIST of proteomics sampling times (h). Change it here and nowhere else.
SAMPLING_T = [3.0, 4.0, 5.0, 5.25, 5.5, 5.75, 6.0, 6.25, 6.5, 6.75, 7.0, 7.5, 8.25, 9.5, 11.0, 15.0,
              18.0, 24.0]
# ---------------------------------------------------------------------------------------------------
ONSET = 6.25                    # onset of nitrogen starvation (growth arrest), h
T_MIN, T_MAX = 3.0, 24.0        # readings shown; before 3 h they are below the blank, after 24 h not shown
PLATEAU = (6.25, 24.0)          # window for the plateau OD, h (inclusive)
FIT_WINDOW = (4.0, 5.75)        # window for the exponential fit, h (inclusive)
ARREST_FRACTION = 0.10          # growth counts as stopped below this fraction of the exponential rate
CULTURE_COLOURS = ["#c9c8c3", "#9b9a95", "#6f6e69"]     # three greys, cultures 1, 2, 3

# sample number, time (h), OD600 of culture 1, 2, 3  -- all 37 readings of the experiment
READINGS = [
    ( 0,  0.00,  0.5298,  0.5100,  0.5105),
    ( 1,  1.00, -0.0042, -0.0043, -0.0053),
    ( 2,  2.00, -0.0281, -0.0269, -0.0286),
    ( 3,  3.00,  0.0163,  0.0160,  0.0138),
    ( 4,  4.00,  0.0763,  0.0761,  0.0693),
    ( 5,  4.50,  0.1198,  0.1198,  0.1097),
    ( 6,  5.00,  0.2247,  0.2259,  0.1816),
    ( 7,  5.25,  0.2846,  0.2878,  0.2637),
    ( 8,  5.50,  0.3491,  0.3571,  0.3270),
    ( 9,  5.75,  0.4279,  0.4273,  0.4171),
    (10,  6.00,  0.4966,  0.4954,  0.4691),
    (11,  6.25,  0.5435,  0.5475,  0.5336),
    (12,  6.50,  0.5408,  0.5470,  0.5334),
    (13,  6.75,  0.5386,  0.5475,  0.5329),
    (14,  7.00,  0.5145,  0.5480,  0.5313),
    (15,  7.25,  0.5144,  0.5475,  0.5327),
    (16,  7.50,  0.5378,  0.5523,  0.5350),
    (17,  7.75,  0.5388,  0.5316,  0.5373),
    (18,  8.00,  0.5419,  0.5560,  0.5400),
    (19,  8.25,  0.5060,  0.5436,  0.4987),
    (20,  8.50,  0.5210,  0.5369,  0.5219),
    (21,  8.75,  0.5488,  0.5424,  0.5502),
    (22,  9.00,  0.5261,  0.5421,  0.5524),
    (23,  9.25,  0.5257,  0.5451,  0.5273),
    (24,  9.50,  0.5268,  0.5455,  0.5299),
    (25,  9.75,  0.5274,  0.5471,  0.5316),
    (26, 10.00,  0.5272,  0.5483,  0.5342),
    (27, 10.50,  0.5303,  0.5501,  0.5366),
    (28, 11.00,  0.5503,  0.5702,  0.5358),
    (29, 11.50,  0.5505,  0.5726,  0.5590),
    (30, 12.00,  0.5325,  0.5542,  0.5415),
    (31, 15.00,  0.5373,  0.5549,  0.5465),
    (32, 18.00,  0.5417,  0.5497,  0.5421),
    (33, 21.00,  0.5556,  0.5594,  0.5479),
    (34, 24.00,  0.5327,  0.5212,  0.5080),
    (35, 44.25,  0.4132,  0.4122,  0.3877),
    (36, 51.00,  0.4172,  0.4177,  0.3944),
]


def readings(t_min=T_MIN, t_max=T_MAX):
    """Time (n,) and OD600 (n, 3) of the three cultures for t_min <= t <= t_max."""
    a = np.array(READINGS, float)
    k = (a[:, 1] >= t_min) & (a[:, 1] <= t_max)
    return a[k, 1], a[k, 2:5]


def _at(times):
    """Rows of readings() at the given times; every time must have a reading."""
    T, OD = readings()
    idx = []
    for t in times:
        hit = np.where(np.isclose(T, t))[0]
        assert len(hit) == 1, f"no reading (or more than one) at {t} h between {T_MIN} and {T_MAX} h"
        idx.append(int(hit[0]))
    return np.array(idx)


def _fmt(ts):
    return "none" if len(ts) == 0 else ", ".join(f"{t:g}" for t in sorted(ts))


# ------------------------------------------------------------------ numbers for the text
def sampling_stats(times=None):
    """Readings, mean, SD (n - 1) and CV (%) of the three cultures at the sampling times."""
    times = list(SAMPLING_T if times is None else times)
    od = readings()[1][_at(times)]
    mean, sd = od.mean(1), od.std(1, ddof=1)
    return dict(t=np.array(times), od=od, mean=mean, sd=sd, cv=100 * sd / mean)


def plateau_stats(window=PLATEAU):
    """Per culture: mean, SD, minimum, maximum of the readings in the plateau window."""
    T, OD = readings()
    k = (T >= window[0]) & (T <= window[1])
    return dict(n=int(k.sum()), mean=OD[k].mean(0), sd=OD[k].std(0, ddof=1), lo=OD[k].min(0),
                hi=OD[k].max(0), between_sd=OD[k].std(1, ddof=1))


def doubling(window=FIT_WINDOW):
    """Per culture: least-squares slope of ln(OD) against time in the window, doubling time (min), r2."""
    T, OD = readings()
    k = (T >= window[0]) & (T <= window[1])
    mu, td, r2 = [], [], []
    for c in range(OD.shape[1]):
        y = np.log(OD[k, c])
        slope, icpt = np.polyfit(T[k], y, 1)
        res = y - (slope * T[k] + icpt)
        mu.append(slope); td.append(np.log(2) / slope * 60)
        r2.append(1 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum())
    return dict(n=int(k.sum()), t=T[k], mu=np.array(mu), td=np.array(td), r2=np.array(r2),
                od_lo=OD[k].min(), od_hi=OD[k].max())


def interval_rates():
    """Growth rate between consecutive readings, ln(OD_next / OD) / dt per h; (t_from, t_to, rates)."""
    T, OD = readings()
    return T[:-1], T[1:], np.log(OD[1:] / OD[:-1]) / (T[1:] - T[:-1])[:, None]


def arrest(fraction=ARREST_FRACTION):
    """Per culture: first time point after which the rate to the next reading is below fraction * mu."""
    t0, t1, r = interval_rates()
    mu = doubling()["mu"]
    T, OD = readings()
    res = []
    for c in range(3):
        i = int(np.where(r[:, c] < fraction * mu[c])[0][0])
        rise = bool((np.diff(OD[: i + 1, c]) > 0).all())       # OD rose at every reading up to there
        res.append(dict(t=float(t0[i]), before=float(r[i - 1, c]), after=float(r[i, c]),
                        thresh=float(fraction * mu[c]), monotonic=rise, od=float(OD[i, c])))
    return res


def report():
    """Print the numbers on the growth of the three cultures. Returns a dict of the headline values."""
    S = sampling_stats()
    print("\nBETWEEN-CULTURE SPREAD AT THE 18 SAMPLING TIMES (SD with n - 1; CV = SD / mean)")
    print("| Time (h) | Culture 1 | Culture 2 | Culture 3 | Mean | SD | CV (%) |")
    print("|---|---|---|---|---|---|---|")
    for t, o, m, s, c in zip(S["t"], S["od"], S["mean"], S["sd"], S["cv"]):
        print(f"| {t:g} | {o[0]:.4f} | {o[1]:.4f} | {o[2]:.4f} | {m:.4f} | {s:.4f} | {c:.1f} |")
    i = int(S["cv"].argmax()); j = int(S["cv"].argmin())
    print(f"CV: minimum {S['cv'].min():.1f} % (at {S['t'][j]:g} h), median {np.median(S['cv']):.1f} %, "
          f"maximum {S['cv'].max():.1f} % (at {S['t'][i]:g} h); "
          f"{int((S['cv'] < 5).sum())} of {len(S['cv'])} below 5 %; "
          f"at or after {ONSET:g} h: {S['cv'][S['t'] >= ONSET].min():.1f} to {S['cv'][S['t'] >= ONSET].max():.1f} %, "
          f"median {np.median(S['cv'][S['t'] >= ONSET]):.1f} %; "
          f"before {ONSET:g} h: {S['cv'][S['t'] < ONSET].min():.1f} to {S['cv'][S['t'] < ONSET].max():.1f} %, "
          f"median {np.median(S['cv'][S['t'] < ONSET]):.1f} %")
    k = int(np.where(np.isclose(S["t"], S["t"][i]))[0][0])
    print(f"   at the maximum ({S['t'][i]:g} h) culture 3 reads {S['od'][k, 2]:.4f} against "
          f"{S['od'][k, 0]:.4f} and {S['od'][k, 1]:.4f}")
    T, OD = readings()
    allcv = 100 * OD.std(1, ddof=1) / OD.mean(1)
    print(f"All {len(T)} reading times from {T_MIN:g} to {T_MAX:g} h: CV minimum {allcv.min():.1f} %, "
          f"median {np.median(allcv):.1f} %, maximum {allcv.max():.1f} % (at {T[int(allcv.argmax())]:g} h)")

    P = plateau_stats()
    print(f"\nPLATEAU ({PLATEAU[0]:g} to {PLATEAU[1]:g} h, the {P['n']} readings of each culture, unweighted)")
    print("| | Culture 1 | Culture 2 | Culture 3 |")
    print("|---|---|---|---|")
    print("| Mean OD600 | " + " | ".join(f"{v:.4f}" for v in P["mean"]) + " |")
    print("| SD over the readings | " + " | ".join(f"{v:.4f}" for v in P["sd"]) + " |")
    print("| CV over the readings (%) | " + " | ".join(f"{100 * s / m:.1f}" for s, m in zip(P["sd"], P["mean"])) + " |")
    print("| Lowest to highest reading | " + " | ".join(f"{a:.4f} to {b:.4f}" for a, b in zip(P["lo"], P["hi"])) + " |")
    pm = P["mean"]
    print(f"Mean of the three plateau values {pm.mean():.4f}, SD {pm.std(ddof=1):.4f}, "
          f"CV {100 * pm.std(ddof=1) / pm.mean():.1f} %; highest over lowest {pm.max() / pm.min():.3f}")
    print(f"Between-culture SD at single plateau time points: median {np.median(P['between_sd']):.4f} "
          f"({P['between_sd'].min():.4f} to {P['between_sd'].max():.4f})")

    D = doubling()
    print(f"\nEXPONENTIAL GROWTH (least-squares line through ln OD600 of the {D['n']} readings from "
          f"{FIT_WINDOW[0]:g} to {FIT_WINDOW[1]:g} h: {_fmt(D['t'])} h; OD600 {D['od_lo']:.3f} to {D['od_hi']:.3f})")
    print("| | Culture 1 | Culture 2 | Culture 3 |")
    print("|---|---|---|---|")
    print("| Growth rate (per h) | " + " | ".join(f"{v:.3f}" for v in D["mu"]) + " |")
    print("| Doubling time (min) | " + " | ".join(f"{v:.1f}" for v in D["td"]) + " |")
    print("| r2 of the fit | " + " | ".join(f"{v:.4f}" for v in D["r2"]) + " |")
    for w in ((4.0, 5.5), (4.0, 6.0), (3.0, 5.75)):
        d = doubling(w)
        print(f"   other window {w[0]:g} to {w[1]:g} h ({d['n']} readings): doubling time "
              + " / ".join(f"{v:.1f}" for v in d["td"]) + " min")
    t0, t1, r = interval_rates()
    print("   rate between consecutive readings (per h), cultures 1 / 2 / 3:")
    for a, b, x in zip(t0, t1, r):
        if a < 6.75:
            print(f"      {a:g} to {b:g} h: " + " / ".join(f"{v:.3f}" for v in x))
    a = np.array(READINGS, float)
    pre = a[(a[:, 1] > 0) & (a[:, 1] < T_MIN)]
    print("   readings before 3 h (not shown): "
          + "; ".join(f"{r_[1]:g} h {r_[2]:.4f} / {r_[3]:.4f} / {r_[4]:.4f}" for r_ in pre))

    A = arrest()
    print(f"\nGROWTH ARREST (first time point after which the rate to the next reading is below "
          f"{100 * ARREST_FRACTION:g} % of the culture's exponential rate)")
    print("| | Culture 1 | Culture 2 | Culture 3 |")
    print("|---|---|---|---|")
    print("| Time point of arrest (h) | " + " | ".join(f"{x['t']:g}" for x in A) + " |")
    print("| Threshold (per h) | " + " | ".join(f"{x['thresh']:.3f}" for x in A) + " |")
    print("| Rate in the interval before (per h) | " + " | ".join(f"{x['before']:.3f}" for x in A) + " |")
    print("| Rate in the interval after (per h) | " + " | ".join(f"{x['after']:.3f}" for x in A) + " |")
    print("| OD600 at that time point | " + " | ".join(f"{x['od']:.4f}" for x in A) + " |")
    print("| OD600 rose at every reading up to it | " + " | ".join("yes" if x["monotonic"] else "no" for x in A) + " |")
    return dict(S=S, P=P, D=D, A=A)


# ------------------------------------------------------------------ drawing
def draw_growth(ax, onset=ONSET, ink="#0b0b0b"):
    """Growth curve: the three cultures, their mean, the sampling times and the onset line."""
    T, OD = readings()
    mean = OD.mean(1)
    si = _at(SAMPLING_T)
    for t in SAMPLING_T:
        ax.axvline(t, color="#ececea", lw=.7, zorder=1)
    for c in range(OD.shape[1]):
        ax.plot(T, OD[:, c], "-o", color=CULTURE_COLOURS[c], lw=.8, ms=1.9, zorder=2,
                solid_capstyle="round")
    ax.plot(T, mean, color=ink, lw=1.5, zorder=3, solid_capstyle="round")
    ax.plot(T[si], mean[si], "o", color=ink, ms=2.4, zorder=4)
    ax.axvline(onset, color=ink, lw=1.1, ls="--", zorder=5)
    ax.set_xlim(3, 24); ax.set_ylim(0, .62)
    ax.set_xticks([3, onset, 11, 18, 24]); ax.set_xticklabels(["3", "6.25", "11", "18", "24"])
    ax.set_xlabel("Time (h)"); ax.set_ylabel("OD$_{600}$")
    ax.text(onset + .4, .045, "onset of\nN starvation", fontsize=6.4, color=ink, va="bottom",
            linespacing=1.3)
    return dict(n_times=len(T), n_readings=int(OD.size), t=T, od=OD, mean=mean)


if __name__ == "__main__":
    report()
