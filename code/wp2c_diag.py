# =============================================================================
# WP2c DIAGNOSTIC -- BRIEF FROZEN RUNS AND RAIL EXCURSIONS                  (Colab cell)
# Addition to amendment A5 (decided after WP2c's results had been seen; reported as such).
# For the Release 3 children with partly frozen scalp channels:
#   1. samples at the frozen value(s) outside the >=1 s census episodes (runs shorter than 1 s);
#   2. reference with EVERY frozen-value sample repaired (rep_all), by the same spherical-spline
#      interpolation and level shift as WP2c, against WP2c's >=1 s repair (rep_ge1);
#   3. RMS of the repaired channel outside all frozen-value samples (+/-2 s), eyes-closed segments,
#      correct reference, relative to the median valid-scalp RMS;
#   4. stored values beyond +/-100,000 uV that are not at the frozen value (rail excursions), and
#      samples more than 1,000 uV from the channel's own median, against valid scalp channels.
# Readings fixed before the run (partly frozen group, 1-110 Hz inflation):
#   rep_all median below 1.1-fold (frozen_only above 2-fold) -> harm from the frozen values,
#     including brief runs the census misses;
#   rep_all keeps at least half of frozen_only's inflation on the log scale -> channels harmful
#     beyond their frozen values;  otherwise -> mixed.
# Gates (failure stops the run): G-H1 correct exponent = saved v3.1 (1e-6);
#   G-H5 frozen_only and rep_ge1 inflation, and correct exponent, = WP2c (1e-6).
# Before running:  !pip install -q fooof==1.1.1 mne     then  drive.mount('/content/drive')
# pilot_v31.py and wp1_census.py must be in CODE_DIR.
# =============================================================================
import os, sys, json, time, shutil, tempfile, gc, glob, warnings
import numpy as np, pandas as pd, requests
from scipy.signal import welch, butter
from scipy.stats import binom

DRIVE      = "/content/drive/MyDrive/hbn"
CODE_DIR   = DRIVE
R3_DIR     = f"{DRIVE}/R3_v31"
WP2C_RUN   = f"{DRIVE}/revision_B/harm/harm_v2c"
RUN        = f"{DRIVE}/revision_B/harm/harm_v2c_diag"
S3_R3      = "https://fcp-indi.s3.amazonaws.com/data/Projects/HBN/BIDS_EEG/cmi_bids_R3"
MAX_NEW    = None
RMIN, TOL, MARGIN_S, RAIL_UV, DEV_UV = 0.85, 1e-6, 2.0, 100000.0, 1000.0
PARTLY     = ">=1 episodic frozen scalp channel"


class GateFailure(RuntimeError):
    pass


def _bool(s):
    return s if s.dtype == bool else s.astype(str).str.strip().str.lower().isin(("true", "1"))


def fetch(url, dest, retries=3):
    last = None
    for k in range(1, retries + 1):
        try:
            with requests.get(url, stream=True, timeout=120) as r:
                r.raise_for_status()
                with open(dest + ".part", "wb") as f:
                    for b in r.iter_content(1 << 20): f.write(b)
            os.replace(dest + ".part", dest); return
        except Exception as e:
            last = e; time.sleep(2 * k)
    raise IOError(f"failed after {retries} attempts: {last}")


def atomic_json(obj, path):
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, default=float)
    os.replace(path + ".tmp", path)


def latest(pattern, must_contain):
    c = sorted(d for d in glob.glob(pattern) if os.path.exists(os.path.join(d, must_contain)))
    if not c:
        raise FileNotFoundError(f"no folder matching {pattern} contains {must_contain}")
    return os.path.join(c[-1], must_contain)


def _integ(f, P, lo, hi, v):
    m = v._mask(f, lo, hi)
    tz = getattr(np, "trapezoid", None) or np.trapz
    return float(tz(P[m], f[m]))


def interpolate(Y, names, bad, sf):
    """Spherical-spline interpolation of rows `bad` (indices), MNE, GSN-HydroCel-129 positions."""
    import mne
    info = mne.create_info(list(names), sf, "eeg")
    raw = mne.io.RawArray(Y * 1e-6, info, verbose=False)
    raw.set_montage("GSN-HydroCel-129", verbose=False)
    raw.info["bads"] = [names[i] for i in bad]
    raw.interpolate_bads(reset_bads=True, mode="accurate", verbose=False)
    return raw.get_data() * 1e6


def exact_ci(x):
    x = np.sort(np.asarray(x, float)); x = x[np.isfinite(x)]; n = len(x)
    if n == 0: return np.nan, np.nan, np.nan
    ks = [j for j in range(1, n + 1) if binom.cdf(j - 1, n, .5) <= .025]
    if not ks: return float(np.median(x)), np.nan, np.nan
    j = max(ks); return float(np.median(x)), float(x[j - 1]), float(x[n - j])


def process_child(v, c, pid, F, saved_S, wp2c_row, folder):
    X, sf, names, evp = v.load_set(folder, pid)
    n = X.shape[1]
    blocks = v.ec_blocks(evp, sf, n)
    sos_hp = butter(4, 1.0, btype="highpass", fs=sf, output="sos")
    F = F.set_index("channel").loc[names]
    loc = F.location.values; inval = F.is_invalid.values; inref = F.in_reference.values
    frozen = (loc == "scalp") & F.invalid_reasons.fillna("").str.contains("stuck").values
    longest = F.longest_identical_run_s.values
    whole = frozen & (longest >= n / sf - 1.0 / sf)
    partly = frozen & ~whole
    correct = np.where(inref)[0]
    frozen_only = np.array(sorted(set(correct) | set(np.where(frozen)[0])))
    summ = np.where((loc == "scalp") & ~inval & inref)[0]
    valid_scalp = np.where((loc == "scalp") & ~inval)[0]
    need = np.array(sorted(set(summ) | set(valid_scalp)))
    pos_s = np.searchsorted(need, summ); pos_v = np.searchsorted(need, valid_scalp)
    Y = np.zeros((len(names), n))
    for i in range(len(names)):
        if np.isfinite(X[i]).all():
            Y[i] = v.preprocess_channel(X[i].astype(np.float64), sf, sos_hp)

    ge1, allv, info = {}, {}, {}
    for i in np.where(partly)[0]:
        _, eps = c.runs_ge_1s(X[i], sf)
        m1 = np.zeros(n, bool)
        for ep in eps:
            st = int(round(ep["start_s"] * sf)); m1[st:st + int(ep["n_samples"])] = True
        vals = sorted({float(ep["value"]) for ep in eps})
        ma = np.isin(X[i], np.asarray(vals, dtype=X.dtype))
        ge1[i], allv[i] = m1, ma
        xi = X[i].astype(np.float64); nf = ~ma
        med = float(np.median(xi[nf])) if nf.any() else np.nan
        info[i] = dict(channel=names[i], values=";".join(repr(v_) for v_ in vals),
                       frozen_samples_ge1=int(m1.sum()), frozen_samples_all=int(ma.sum()),
                       subsecond_samples=int((ma & ~m1).sum()),
                       rail_samples=int((nf & (np.abs(xi) >= RAIL_UV)).sum()),
                       far_from_median_frac=float(np.mean(np.abs(xi[nf] - med) > DEV_UV)) if nf.any() else np.nan,
                       max_abs_dev_from_median_uV=float(np.max(np.abs(xi[nf] - med))) if nf.any() else np.nan,
                       nonfrozen_samples=int(nf.sum()))
    vs_far = []
    for i in valid_scalp:
        xi = X[i].astype(np.float64); med = np.median(xi)
        vs_far.append(np.mean(np.abs(xi - med) > DEV_UV))
    valid_far = float(np.median(vs_far)); valid_rail = int(sum((np.abs(X[i].astype(np.float64)) >= RAIL_UV).sum() for i in valid_scalp))

    bad = [i for i in range(len(names)) if i not in set(correct)]
    Z = interpolate(X.astype(np.float64), names, bad, sf)
    def repaired(masks):
        Yr = Y.copy(); Xr = X.astype(np.float64)
        for i, m in masks.items():
            xi = Xr[i].copy()
            off = np.median(xi[~m]) - np.median(Z[i][~m]) if (~m).any() else 0.0
            xi[m] = Z[i, m] + off
            Yr[i] = v.preprocess_channel(xi, sf, sos_hp)
        return Yr
    Y1, Ya = repaired(ge1), repaired(allv)
    refs = {"correct": Y[correct].mean(axis=0), "frozen_only": Y[frozen_only].mean(axis=0),
            "rep_ge1": Y1[frozen_only].mean(axis=0), "rep_all": Ya[frozen_only].mean(axis=0)}
    out = {}
    for cond, r in refs.items():
        Yc = Y[need] - r[None, :]
        Pb = []
        for s, e in blocks:
            f, P = welch(Yc[:, s:e], fs=sf, nperseg=int(2 * sf), noverlap=int(sf), window="hann", axis=-1)
            Pb.append(P)
        Pm = np.mean(Pb, axis=0)
        fits = [v.fit_aperiodic(f, Pm[j], 2) for j in pos_s]
        ex = np.array([d["exponent"] for d in fits], float); r2 = np.array([d["r2"] for d in fits], float)
        ok = r2 >= RMIN
        out[cond] = dict(exponent=float(np.median(ex[ok])) if ok.any() else np.nan,
                         rms=float(np.median([v.spectral_features(f, Pm[j])["rms_1_110_uV"] for j in pos_v])))
        del Yc, Pb; gc.collect()
    if not abs(out["correct"]["exponent"] - saved_S) <= TOL:
        raise GateFailure(f"G-H1: {pid} correct exponent {out['correct']['exponent']!r} differs from saved {saved_S!r}")
    res = dict(participant_id=pid, n_partly=int(partly.sum()), n_whole=int(whole.sum()),
               valid_scalp_far_from_median_frac=valid_far, valid_scalp_rail_samples=valid_rail)
    for cond in refs:
        res[f"{cond}__exponent"] = out[cond]["exponent"]
        if cond != "correct":
            res[f"{cond}__inflation_1_110"] = out[cond]["rms"] / out["correct"]["rms"]
            res[f"{cond}__exponent_error"] = out[cond]["exponent"] - out["correct"]["exponent"]
    for nm, a, b in (("correct__exponent", res["correct__exponent"], wp2c_row["correct__exponent"]),
                     ("frozen_only inflation", res["frozen_only__inflation_1_110"], wp2c_row["frozen_only_vs_correct__inflation_1_110"]),
                     ("rep_ge1 inflation", res["rep_ge1__inflation_1_110"], wp2c_row["repaired_vs_correct__inflation_1_110"])):
        if not ((np.isnan(a) and np.isnan(b)) or abs(a - b) <= TOL):
            raise GateFailure(f"G-H5: {pid} {nm} = {a!r}, WP2c has {b!r}")
    in_ec = np.zeros(n, bool)
    for s, e in blocks: in_ec[s:e] = True
    Yc = Y - refs["correct"][None, :]
    rms = lambda x: float(np.sqrt(np.mean(x ** 2))) if x.size else np.nan
    base = float(np.median([rms(Yc[i][in_ec]) for i in valid_scalp]))
    pad = int(MARGIN_S * sf); chans = []
    for i, ma in allv.items():
        grow = np.convolve(ma.astype(int), np.ones(2 * pad + 1, int), mode="same") > 0
        sel = in_ec & ~grow
        d = dict(info[i]); d.update(participant_id=pid, clean_ec_s=float(sel.sum() / sf),
                                    rms_ratio_outside_all_frozen=rms((Ya[i] - refs["correct"])[sel]) / base)
        chans.append(d)
    res["channels"] = chans
    return res


def summarise():
    d = os.path.join(RUN, "per_child")
    def _read(f):
        with open(os.path.join(d, f)) as fh: return json.load(fh)
    J = [_read(f) for f in sorted(os.listdir(d)) if f.endswith(".json") and not f.endswith(".failed.json")]
    fails = [_read(f) for f in sorted(os.listdir(d)) if f.endswith(".failed.json")]
    S = os.path.join(RUN, f"summary_{time.strftime('%Y%m%d_%H%M%S')}"); os.makedirs(S, exist_ok=False)
    C = pd.DataFrame([ch for j in J for ch in j["channels"]])
    H = pd.DataFrame([{k: val for k, val in j.items() if k != "channels"} for j in J])
    H.to_csv(os.path.join(S, "diag_per_child.csv"), index=False); C.to_csv(os.path.join(S, "diag_per_channel.csv"), index=False)
    pd.DataFrame(fails).to_csv(os.path.join(S, "diag_failures.csv"), index=False)
    def mci(x):
        m, lo, hi = exact_ci(x); return dict(median=m, ci_low=lo, ci_high=hi, n=int(pd.Series(x).notna().sum()))
    fo, r1, ra = (float(H[f"{k}__inflation_1_110"].median()) for k in ("frozen_only", "rep_ge1", "rep_all"))
    if ra < 1.1 and fo > 2:
        verdict = "harm from the frozen values, including brief runs the census misses"
    elif fo > 1 and ra > 1 and np.log(ra) / np.log(fo) >= 0.5:
        verdict = "channels harmful beyond their frozen values"
    else:
        verdict = "mixed"
    e = H["rep_all__exponent_error"]
    reading = dict(
        children=len(H), channels=len(C), failures=len(fails),
        inflation=dict(frozen_only=mci(H.frozen_only__inflation_1_110), rep_ge1=mci(H.rep_ge1__inflation_1_110),
                       rep_all=mci(H.rep_all__inflation_1_110)),
        rep_all_exponent_error=dict(**mci(e), n_gt_0_05=int((e.abs() > 0.05).sum())),
        verdict=verdict,
        subsecond=dict(channels_with_any=int((C.subsecond_samples > 0).sum()), total_samples=int(C.subsecond_samples.sum()),
                       median_per_channel=float(C.subsecond_samples.median())),
        rail=dict(channels_with_any=int((C.rail_samples > 0).sum()), total_samples=int(C.rail_samples.sum()),
                  valid_scalp_rail_samples_total=int(H.valid_scalp_rail_samples.sum())),
        far_from_median=dict(partly_frozen_median_frac=float(C.far_from_median_frac.median()),
                             valid_scalp_median_frac=float(H.valid_scalp_far_from_median_frac.median()),
                             partly_frozen_median_max_dev_uV=float(C.max_abs_dev_from_median_uV.median())),
        outside_all_frozen_rms_ratio=dict(median=float(C.rms_ratio_outside_all_frozen.median()),
                                          min=float(C.rms_ratio_outside_all_frozen.min()),
                                          max=float(C.rms_ratio_outside_all_frozen.max()),
                                          pct_above_2=float(100 * (C.rms_ratio_outside_all_frozen > 2).mean())))
    atomic_json(reading, os.path.join(S, "diag_readings.json"))
    return S, reading


def main():
    if RUN.startswith("/content/drive") and not os.path.ismount("/content/drive"):
        raise RuntimeError("Mount Google Drive first: drive.mount('/content/drive')")
    try:
        import fooof, mne  # noqa: F401
    except ImportError:
        raise RuntimeError("Install first:  !pip install -q fooof==1.1.1 mne")
    sys.path.insert(0, CODE_DIR)
    for mod in ("pilot_v31.py", "wp1_census.py"):
        if not os.path.exists(os.path.join(CODE_DIR, mod)):
            raise FileNotFoundError(f"put {mod} in {CODE_DIR}")
    import pilot_v31 as v
    import wp1_census as c
    d = os.path.join(RUN, "per_child"); os.makedirs(d, exist_ok=True)
    A = pd.read_csv(f"{R3_DIR}/analysis/analysis_sample.csv", usecols=["participant_id", "scalp__ap2_exponent"])
    CH = pd.read_csv(f"{R3_DIR}/R3_v31_channels.csv",
                     usecols=["participant_id", "channel", "location", "is_invalid", "in_reference",
                              "invalid_reasons", "longest_identical_run_s"])
    CH["is_invalid"], CH["in_reference"] = _bool(CH.is_invalid), _bool(CH.in_reference)
    wp2c_path = latest(f"{WP2C_RUN}/summary_*", "harm2c_per_child.csv")
    W = pd.read_csv(wp2c_path).set_index("participant_id")
    kids = [p for p in W.index if W.loc[p, "group"] == PARTLY]
    print(f"WP2c results: {wp2c_path}\n{len(kids)} children with partly frozen scalp channels")
    todo = [p for p in kids if not os.path.exists(os.path.join(d, f"{p}.json"))
            and not os.path.exists(os.path.join(d, f"{p}.failed.json"))]
    print(f"{len(kids) - len(todo)} done; {len(todo)} to process")
    if MAX_NEW is not None: todo = todo[:MAX_NEW]
    t_all = time.time()
    for k, pid in enumerate(todo, 1):
        t0 = time.time(); tmp = tempfile.mkdtemp(prefix=f"{pid}_", dir="/content" if os.path.isdir("/content") else None)
        try:
            base = f"sub-{pid}_task-RestingState"
            for sfx in ("_eeg.set", "_events.tsv", "_channels.tsv"):
                fetch(f"{S3_R3}/sub-{pid}/eeg/{base}{sfx}", os.path.join(tmp, base + sfx))
            saved = float(A.loc[A.participant_id == pid, "scalp__ap2_exponent"].iloc[0])
            res = process_child(v, c, pid, CH[CH.participant_id == pid], saved, W.loc[pid], tmp)
            atomic_json(res, os.path.join(d, f"{pid}.json"))
            sub = sum(ch["subsecond_samples"] for ch in res["channels"]); rail = sum(ch["rail_samples"] for ch in res["channels"])
            msg = (f"OK frozen {res['frozen_only__inflation_1_110']:.2f} rep>=1s {res['rep_ge1__inflation_1_110']:.2f} "
                   f"rep_all {res['rep_all__inflation_1_110']:.2f} | brief-run samples {sub}, rail samples {rail}")
        except GateFailure:
            raise
        except Exception as e:
            atomic_json(dict(participant_id=pid, reason=f"{type(e).__name__}: {e}"), os.path.join(d, f"{pid}.failed.json"))
            msg = f"FAIL {type(e).__name__}: {e}"
        finally:
            shutil.rmtree(tmp, ignore_errors=True); gc.collect()
        eta = (time.time() - t_all) / k * (len(todo) - k) / 60
        print(f"[{k}/{len(todo)}] {pid} {msg} ({time.time() - t0:.0f} s, ETA {eta:.0f} min)")
    S, reading = summarise()
    print(f"\nSUMMARY FOLDER: {S}")
    print("GATES: G-H1 and G-H5 passed for every child processed")
    print("\nREADINGS (diag_readings.json):"); print(json.dumps(reading, indent=1, default=float))


if __name__ == "__main__":
    main()
