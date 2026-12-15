# =============================================================================
# WP2c -- HARM CONTROLS, RELEASE 3                                        (Colab cell)
# Implements revision_B_A5_spec.md, Part 2 (amendment A5; post hoc follow-up to the third review).
# Pipeline v3.1 imported unchanged from pilot_v31.py; frozen episodes from wp1_census.runs_ge_1s().
# Conditions (only the reference varies; WP2b's frozen_only and median recomputed for gate G-H4):
#   correct         valid, non-high-variance scalp + Cz (v3.1; gate G-H1)
#   frozen_only     correct + frozen scalp channels (WP2b; gate G-H4)
#   median          channel-wise median of all scalp + Cz (WP2b; gate G-H4)
#   median_valid    channel-wise median of the correct set                         (A5 a)
#   repaired_added  correct + frozen scalp channels, with the frozen samples of partly frozen
#                   channels replaced in the raw data by spherical-spline interpolation from the
#                   correct set, shifted to the channel's own median level      (A5 b)
# Also per partly frozen scalp channel: RMS outside its frozen samples (+/-2 s), eyes-closed
# segments, correct reference, relative to the median valid-scalp RMS (A5 c), measured on the
# repaired channel so that filter tails of the freeze steps are not counted (clarification made
# during synthetic testing, before any real data were run); and per child the
# RMS of the correct reference signal relative to the median valid-scalp RMS, with the dilution
# prediction sqrt(1 + (k/(N+k))^2 * ratio^2) (A5 d).
# Gates (failure stops the run): G-H1 correct exponent = saved v3.1 (1e-6); G-H3 frozen-scalp
# episode counts = census; G-H4 frozen_only exponent and 1-110 Hz inflation, and median exponent,
# = WP2b (1e-6).
# Before running:  !pip install -q fooof==1.1.1 mne     then  drive.mount('/content/drive')
# pilot_v31.py and wp1_census.py must be in CODE_DIR.
# =============================================================================
import os, sys, json, time, shutil, tempfile, gc, glob, warnings
import numpy as np, pandas as pd, requests
from scipy.signal import welch, butter
from scipy.stats import binom, spearmanr

DRIVE      = "/content/drive/MyDrive/hbn"
CODE_DIR   = DRIVE
R3_DIR     = f"{DRIVE}/R3_v31"
WP2B_RUN   = f"{DRIVE}/revision_B/harm/harm_v2b"
CENSUS_RUN = f"{DRIVE}/revision_B/census/census_v1"
RUN        = f"{DRIVE}/revision_B/harm/harm_v2c"
S3_R3      = "https://fcp-indi.s3.amazonaws.com/data/Projects/HBN/BIDS_EEG/cmi_bids_R3"
MAX_NEW    = None
RMIN, TOL, ERR_THRESHOLD, MARGIN_S = 0.85, 1e-6, 0.05, 2.0
CONDS      = ("correct", "frozen_only", "median", "median_valid", "repaired_added")
GROUPS     = ("no frozen scalp channel", "whole-recording frozen scalp channels only", ">=1 episodic frozen scalp channel")
PARTLY     = GROUPS[2]
CASE_PID   = "NDARJP444DZM"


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


def freeze_timing(c, X, names, frozen_idx, blocks, sf):
    """Episodes, transitions (onsets + offsets inside the recording) and frozen seconds of each
    frozen scalp channel, over the full recording and inside the eyes-closed segments."""
    n = X.shape[1]; rows = []
    in_ec = np.zeros(n, bool)
    for s, e in blocks: in_ec[s:e] = True
    for i in frozen_idx:
        _, eps = c.runs_ge_1s(X[i], sf)
        tr_full = tr_ec = ep_ec = 0; fz_full = fz_ec = 0
        for ep in eps:
            st = int(round(ep["start_s"] * sf)); L = int(ep["n_samples"]); en = st + L
            fz_full += L; fz_ec += int(in_ec[st:en].sum()); ep_ec += int(in_ec[st:en].any())
            for t in ((st,) if st > 0 else ()) + ((en,) if en < n else ()):
                tr_full += 1; tr_ec += int(in_ec[min(t, n - 1)])
        rows.append(dict(channel=names[i], n_episodes_full=len(eps), transitions_full=tr_full,
                         frozen_s_full=fz_full / sf, n_episodes_ec=ep_ec, transitions_ec=tr_ec,
                         frozen_s_ec=fz_ec / sf, ec_s=float(in_ec.sum() / sf)))
    return rows


def exact_ci(x):
    x = np.sort(np.asarray(x, float)); x = x[np.isfinite(x)]; n = len(x)
    if n == 0: return np.nan, np.nan, np.nan
    ks = [j for j in range(1, n + 1) if binom.cdf(j - 1, n, .5) <= .025]
    if not ks: return float(np.median(x)), np.nan, np.nan
    j = max(ks); return float(np.median(x)), float(x[j - 1]), float(x[n - j])


def process_child(v, c, pid, F, saved_S, wp2b_row, census_eps, folder):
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
    cz = names.index(v.REF_NAME)
    scalp_cz = np.array(sorted(set(np.where(loc == "scalp")[0]) | {cz}))
    correct = np.where(inref)[0]
    frozen_only = np.array(sorted(set(correct) | set(np.where(frozen)[0])))
    k = len(frozen_only) - len(correct)
    summ = np.where((loc == "scalp") & ~inval & inref)[0]
    valid_scalp = np.where((loc == "scalp") & ~inval)[0]
    need = np.array(sorted(set(summ) | set(valid_scalp)))
    pos_s = np.searchsorted(need, summ); pos_v = np.searchsorted(need, valid_scalp)

    def prep(M):
        Y = np.zeros((len(names), n))
        for i in range(len(names)):
            if np.isfinite(M[i]).all():
                Y[i] = v.preprocess_channel(M[i].astype(np.float64), sf, sos_hp)
        return Y
    Y = prep(X)

    # frozen samples of partly frozen scalp channels, found with the census rule
    fmask = {}
    for i in np.where(partly)[0]:
        _, eps = c.runs_ge_1s(X[i], sf)
        m = np.zeros(n, bool)
        for ep in eps:
            st = int(round(ep["start_s"] * sf)); m[st:st + int(ep["n_samples"])] = True
        fmask[i] = m
    # (b) repair those samples in the raw data, interpolating from the correct set only
    Yrep = Y
    if fmask:
        bad = [i for i in range(len(names)) if i not in set(correct)]
        Z = interpolate(X.astype(np.float64), names, bad, sf)
        Xr = X.astype(np.float64).copy()
        for i, m in fmask.items():
            off = np.median(Xr[i][~m]) - np.median(Z[i][~m]) if (~m).any() else 0.0
            Xr[i, m] = Z[i, m] + off
        Yrep = Y.copy()
        for i in fmask:
            Yrep[i] = v.preprocess_channel(Xr[i], sf, sos_hp)

    refs = {"correct": Y[correct].mean(axis=0),
            "frozen_only": Y[frozen_only].mean(axis=0),
            "median": np.median(Y[scalp_cz], axis=0),
            "median_valid": np.median(Y[correct], axis=0),
            "repaired_added": Yrep[frozen_only].mean(axis=0)}
    out = {}
    for cond in CONDS:
        Yc = Y[need] - refs[cond][None, :]
        Pb = []
        for s, e in blocks:
            f, P = welch(Yc[:, s:e], fs=sf, nperseg=int(2 * sf), noverlap=int(sf), window="hann", axis=-1)
            Pb.append(P)
        Pm = np.mean(Pb, axis=0)
        fits = [v.fit_aperiodic(f, Pm[j], 2) for j in pos_s]
        ex = np.array([d["exponent"] for d in fits], float); r2 = np.array([d["r2"] for d in fits], float)
        ok = r2 >= RMIN
        out[cond] = dict(exponent=float(np.median(ex[ok])) if ok.any() else np.nan,
                         n_fit_fail=int((~ok).sum()),
                         median_rms_1_110_uV=float(np.median([v.spectral_features(f, Pm[j])["rms_1_110_uV"] for j in pos_v])),
                         median_rms_2_40_uV=float(np.median([np.sqrt(_integ(f, Pm[j], 2, 40, v)) for j in pos_v])))
        del Yc, Pb; gc.collect()

    if not abs(out["correct"]["exponent"] - saved_S) <= TOL:
        raise GateFailure(f"G-H1: {pid} correct exponent {out['correct']['exponent']!r} differs from saved {saved_S!r}")
    n_epi = int(partly.sum())
    group = GROUPS[0] if frozen.sum() == 0 else (GROUPS[2] if n_epi else GROUPS[1])
    res = dict(participant_id=pid, group=group, k_added=int(k), n_correct_reference=int(len(correct)),
               n_frozen_scalp_episodic=n_epi, n_frozen_scalp_whole=int(whole.sum()))
    for cond in CONDS:
        for key, val in out[cond].items():
            res[f"{cond}__{key}"] = val
    def rel(a, b):
        o, z = out[a], out[b]
        return dict(inflation_1_110=o["median_rms_1_110_uV"] / z["median_rms_1_110_uV"],
                    inflation_2_40=o["median_rms_2_40_uV"] / z["median_rms_2_40_uV"],
                    exponent_error=o["exponent"] - z["exponent"])
    for name, a, b in (("frozen_only_vs_correct", "frozen_only", "correct"),
                       ("repaired_vs_correct", "repaired_added", "correct"),
                       ("median_vs_correct", "median", "correct"),
                       ("median_valid_vs_correct", "median_valid", "correct"),
                       ("median_vs_median_valid", "median", "median_valid")):
        for key, val in rel(a, b).items():
            res[f"{name}__{key}"] = val

    # gate G-H4: WP2b's frozen_only and median results reproduced
    checks = [("group", res["group"], wp2b_row["group"]),
              ("frozen_only__exponent", res["frozen_only__exponent"], wp2b_row["frozen_only__exponent"]),
              ("frozen_only inflation", res["frozen_only_vs_correct__inflation_1_110"], wp2b_row["frozen_only__inflation_1_110"]),
              ("median__exponent", res["median__exponent"], wp2b_row["median__exponent"])]
    for nm, a, b in checks:
        same = (a == b) if isinstance(a, str) else ((np.isnan(a) and np.isnan(b)) or abs(a - b) <= TOL)
        if not same:
            raise GateFailure(f"G-H4: {pid} {nm} = {a!r}, WP2b has {b!r}")
    # gate G-H3: census episode counts
    mine = {}
    for i in np.where(frozen)[0]:
        mine[names[i]] = len(c.runs_ge_1s(X[i], sf)[1])
    if mine != census_eps:
        raise GateFailure(f"G-H3: {pid} frozen-scalp episode counts {mine} differ from census {census_eps}")

    # (c) partly frozen channels outside their freezes; (d) common signal
    in_ec = np.zeros(n, bool)
    for s, e in blocks: in_ec[s:e] = True
    Yc = Y - refs["correct"][None, :]
    rms = lambda x: float(np.sqrt(np.mean(x ** 2))) if x.size else np.nan
    base_rms = float(np.median([rms(Yc[i][in_ec]) for i in valid_scalp]))
    chans = []
    pad = int(MARGIN_S * sf)
    for i, m in fmask.items():
        # measured on the repaired channel: the unrepaired channel's freeze steps leave filter tails
        # longer than the margin, which would be counted as the channel's own activity
        grow = np.convolve(m.astype(int), np.ones(2 * pad + 1, int), mode="same") > 0
        sel = in_ec & ~grow
        yi = Yrep[i] - refs["correct"]
        chans.append(dict(participant_id=pid, channel=names[i], frozen_s=float(m.sum() / sf),
                          clean_ec_s=float(sel.sum() / sf), rms_ratio_outside_freezes=rms(yi[sel]) / base_rms))
    ratio = rms(refs["correct"][in_ec]) / base_rms
    res.update(common_signal_ratio=ratio, valid_scalp_rms_uV=base_rms,
               dilution_predicted_inflation=float(np.sqrt(1 + (k / (len(correct) + k)) ** 2 * ratio ** 2)),
               partial_channels=chans)
    return res


def summarise():
    d = os.path.join(RUN, "per_child")
    def _read(f):
        with open(os.path.join(d, f)) as fh: return json.load(fh)
    J = [_read(f) for f in sorted(os.listdir(d)) if f.endswith(".json") and not f.endswith(".failed.json")]
    fails = [_read(f) for f in sorted(os.listdir(d)) if f.endswith(".failed.json")]
    S = os.path.join(RUN, f"summary_{time.strftime('%Y%m%d_%H%M%S')}"); os.makedirs(S, exist_ok=False)
    C = pd.DataFrame([ch for j in J for ch in j.get("partial_channels", [])])
    H = pd.DataFrame([{k: val for k, val in j.items() if k != "partial_channels"} for j in J])
    H.to_csv(os.path.join(S, "harm2c_per_child.csv"), index=False)
    C.to_csv(os.path.join(S, "harm2c_partial_channels.csv"), index=False)
    pd.DataFrame(fails).to_csv(os.path.join(S, "harm2c_failures.csv"), index=False)
    rows = []
    for grp in ("ALL",) + GROUPS:
        g = H if grp == "ALL" else H[H.group == grp]
        for comp in ("frozen_only_vs_correct", "repaired_vs_correct", "median_vs_correct",
                     "median_valid_vs_correct", "median_vs_median_valid"):
            for metric in ("inflation_1_110", "inflation_2_40", "exponent_error"):
                col = g[f"{comp}__{metric}"]; m, lo, hi = exact_ci(col)
                r = dict(group=grp, comparison=comp, metric=metric, n=int(col.notna().sum()), median=m, ci_low=lo, ci_high=hi)
                if metric == "exponent_error":
                    r["n_gt_0_05"] = int((col.abs() > ERR_THRESHOLD).sum())
                    r["pct_gt_0_05_of_estimable"] = float(100 * (col.abs() > ERR_THRESHOLD).sum() / max(col.notna().sum(), 1))
                    r["n_no_estimate"] = int(col.isna().sum())
                rows.append(r)
    T = pd.DataFrame(rows); T.to_csv(os.path.join(S, "harm2c_summary.csv"), index=False)
    def med(grp, comp, metric):
        return float(T[(T.group == grp) & (T.comparison == comp) & (T.metric == metric)]["median"].iloc[0])
    reading = {}
    p = H[H.group == PARTLY]
    e = p["median_vs_median_valid__exponent_error"]
    pct = float(100 * (e.abs() > ERR_THRESHOLD).sum() / max(e.notna().sum(), 1))
    mi = med(PARTLY, "median_vs_median_valid", "inflation_1_110")
    reading["a_median_protection"] = dict(partly_inflation_median=mi, partly_pct_gt_0_05=pct, n=int(e.notna().sum()),
        verdict="protects" if (mi < 1.1 and pct < 10) else "does not protect by the pre-stated rule")
    fo, rp = med(PARTLY, "frozen_only_vs_correct", "inflation_1_110"), med(PARTLY, "repaired_vs_correct", "inflation_1_110")
    if rp < 1.1 and fo > 2:
        vb = "harm attributed to the frozen segments and their boundaries"
    elif fo > 1 and rp > 1 and np.log(rp) / np.log(fo) >= 0.5:
        vb = "channels harmful beyond their freezes"
    else:
        vb = "mixed"
    reading["b_repair"] = dict(frozen_only_median=fo, repaired_median=rp,
                               repaired_median_2_40=med(PARTLY, "repaired_vs_correct", "inflation_2_40"),
                               repaired_exponent_error_median=med(PARTLY, "repaired_vs_correct", "exponent_error"), verdict=vb)
    if len(C):
        reading["c_outside_freezes"] = dict(channels=int(len(C)), children=int(C.participant_id.nunique()),
            median_ratio=float(C.rms_ratio_outside_freezes.median()), min=float(C.rms_ratio_outside_freezes.min()),
            max=float(C.rms_ratio_outside_freezes.max()), pct_above_2=float(100 * (C.rms_ratio_outside_freezes > 2).mean()))
    cr = H[H.participant_id == CASE_PID]
    reading["d_common_signal"] = dict(
        cohort_ratio_median=float(H.common_signal_ratio.median()),
        cohort_ratio_p95=float(H.common_signal_ratio.quantile(.95)),
        case=(dict(participant_id=CASE_PID, ratio=float(cr.common_signal_ratio.iloc[0]),
                   k=int(cr.k_added.iloc[0]), N=int(cr.n_correct_reference.iloc[0]),
                   predicted_inflation=float(cr.dilution_predicted_inflation.iloc[0])) if len(cr) else None))
    atomic_json(reading, os.path.join(S, "harm2c_readings.json"))
    import scipy, fooof, mne
    prov = dict(children=len(H), failures=len(fails), gates="G-H1, G-H3, G-H4 passed for every child",
                versions=dict(numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__,
                              fooof=fooof.__version__, mne=mne.__version__),
                rmin=RMIN, tolerance=TOL, error_threshold=ERR_THRESHOLD, margin_s=MARGIN_S)
    atomic_json(prov, os.path.join(S, "gates_provenance.json"))
    return S, T, reading, prov


def main():
    if RUN.startswith("/content/drive") and not os.path.ismount("/content/drive"):
        raise RuntimeError("Mount Google Drive first: drive.mount('/content/drive')")
    try:
        import fooof, mne  # noqa: F401
    except ImportError:
        raise RuntimeError("Install first:  !pip install -q fooof==1.1.1 mne")
    if fooof.__version__ != "1.1.1":
        raise RuntimeError(f"fooof {fooof.__version__} found; pipeline v3.1 used 1.1.1")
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
    wp2b_path = latest(f"{WP2B_RUN}/summary_*", "harm2b_per_child.csv")
    W = pd.read_csv(wp2b_path).set_index("participant_id")
    cen_path = latest(f"{CENSUS_RUN}/summary_*", "census_channels.csv")
    CEN = pd.read_csv(cen_path); CEN = CEN[(CEN.release == "R3") & (CEN.location == "scalp")]
    print(f"WP2b results: {wp2b_path}\ncensus channels: {cen_path}")
    todo = [p for p in A.participant_id if not os.path.exists(os.path.join(d, f"{p}.json"))
            and not os.path.exists(os.path.join(d, f"{p}.failed.json"))]
    print(f"{len(A)} children; {len(A) - len(todo)} done; {len(todo)} to process")
    if MAX_NEW is not None: todo = todo[:MAX_NEW]
    t_all = time.time()
    for k, pid in enumerate(todo, 1):
        t0 = time.time(); tmp = tempfile.mkdtemp(prefix=f"{pid}_", dir="/content" if os.path.isdir("/content") else None)
        try:
            base = f"sub-{pid}_task-RestingState"
            for sfx in ("_eeg.set", "_events.tsv", "_channels.tsv"):
                fetch(f"{S3_R3}/sub-{pid}/eeg/{base}{sfx}", os.path.join(tmp, base + sfx))
            saved = float(A.loc[A.participant_id == pid, "scalp__ap2_exponent"].iloc[0])
            ceps = {r.channel: int(r.n_episodes) for r in CEN[CEN.participant_id == pid].itertuples()}
            res = process_child(v, c, pid, CH[CH.participant_id == pid], saved, W.loc[pid], ceps, tmp)
            atomic_json(res, os.path.join(d, f"{pid}.json"))
            msg = (f"OK {res['group'][:22]:<22} frozen {res['frozen_only_vs_correct__inflation_1_110']:.2f} "
                   f"repaired {res['repaired_vs_correct__inflation_1_110']:.2f} "
                   f"median/median_valid {res['median_vs_median_valid__inflation_1_110']:.2f}")
        except GateFailure:
            raise
        except Exception as e:
            atomic_json(dict(participant_id=pid, reason=f"{type(e).__name__}: {e}"), os.path.join(d, f"{pid}.failed.json"))
            msg = f"FAIL {type(e).__name__}: {e}"
        finally:
            shutil.rmtree(tmp, ignore_errors=True); gc.collect()
        eta = (time.time() - t_all) / k * (len(todo) - k) / 60
        print(f"[{k}/{len(todo)}] {pid} {msg} ({time.time() - t0:.0f} s, ETA {eta:.0f} min)")
    S, T, reading, prov = summarise()
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(f"\nSUMMARY FOLDER: {S}")
    print(f"GATES (gates_provenance.json): children {prov['children']}, failures {prov['failures']}; G-H1, G-H3, G-H4 passed")
    print("\nREADINGS (harm2c_readings.json):"); print(json.dumps(reading, indent=1, default=float))
    print("\nPARTLY FROZEN GROUP (harm2c_summary.csv):")
    print(T[T.group == PARTLY].round(4).to_string(index=False))
    print("\nNO FROZEN SCALP CHANNEL (harm2c_summary.csv):")
    print(T[T.group == GROUPS[0]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
