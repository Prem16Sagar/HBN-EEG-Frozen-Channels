# =============================================================================
# WP2b -- CONTROLS AND REALISTIC REFERENCES FOR THE HARM ANALYSIS, RELEASE 3   (Colab cell)
# Implements revision_B_WP2b_spec.md (amendment A4; post hoc follow-up to the second review).
#
# Processing is pipeline v3.1's own code, imported unchanged from pilot_v31.py, exactly as WP2;
# frozen episodes are found with the census's own runs_ge_1s(), imported from wp1_census.py.
# Reference conditions (only the reference varies):
#   correct      valid, non-high-variance scalp + Cz                     (v3.1; gate G-H1)
#   wrong        all scalp + Cz, before detection                        (WP2; gate G-H2)
#   frozen_only  correct + frozen scalp channels                         (WP2; gate G-H2)
#   zero_k       correct + k constant-zero channels (k = frozen added)   (dilution control)
#   median       channel-wise median of all scalp + Cz, no detection     (robust reference)
#   interp_avg   channels excluded from `correct` interpolated (spherical spline, MNE,
#                GSN-HydroCel-129), then the average of all scalp + Cz   (interpolate-then-average)
# Gates (failure stops the run): G-H1 correct exponent = saved v3.1 exponent (1e-6);
# G-H2 wrong/frozen_only exponent and 1-110 Hz inflation and group = WP2 (1e-6);
# G-H3 full-recording episode count of every frozen scalp channel = census.
# Resumable: per-child JSON written once to RUN/per_child/; summaries to new folders.
# Before running:  !pip install -q fooof==1.1.1 mne      then  drive.mount('/content/drive')
# pilot_v31.py and wp1_census.py must be in CODE_DIR.
# =============================================================================
import os, sys, json, time, shutil, tempfile, gc, glob, warnings
import numpy as np, pandas as pd, requests
from scipy.signal import welch, butter
from scipy.stats import binom, spearmanr

DRIVE      = "/content/drive/MyDrive/hbn"
CODE_DIR   = DRIVE                                     # folder holding pilot_v31.py and wp1_census.py
R3_DIR     = f"{DRIVE}/R3_v31"
WP2_RUN    = f"{DRIVE}/revision_B/harm/harm_v1"
CENSUS_RUN = f"{DRIVE}/revision_B/census/census_v1"
RUN        = f"{DRIVE}/revision_B/harm/harm_v2b"
S3_R3      = "https://fcp-indi.s3.amazonaws.com/data/Projects/HBN/BIDS_EEG/cmi_bids_R3"
MAX_NEW    = None
RMIN, TOL, ERR_THRESHOLD = 0.85, 1e-6, 0.05
CONDS      = ("correct", "wrong", "frozen_only", "zero_k", "median", "interp_avg")
CONTRASTS  = CONDS[1:]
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


def process_child(v, c, pid, F, saved_S, wp2_row, census_eps, folder):
    """F: this child's rows of R3_v31_channels.csv (flags used unchanged); wp2_row: this child's
    WP2 result; census_eps: {channel: n_episodes} from the census for this child."""
    X, sf, names, evp = v.load_set(folder, pid)
    n = X.shape[1]
    blocks = v.ec_blocks(evp, sf, n)
    sos_hp = butter(4, 1.0, btype="highpass", fs=sf, output="sos")
    F = F.set_index("channel").loc[names]
    Y = np.zeros((len(names), n))
    for i in range(len(names)):                                    # exactly as v3.1 and WP2
        x = X[i]
        if np.isfinite(x).all():
            Y[i] = v.preprocess_channel(x.astype(np.float64), sf, sos_hp)
    loc = F.location.values; inval = F.is_invalid.values; inref = F.in_reference.values
    frozen = (loc == "scalp") & F.invalid_reasons.fillna("").str.contains("stuck").values
    cz = names.index(v.REF_NAME)
    scalp_cz = np.array(sorted(set(np.where(loc == "scalp")[0]) | {cz}))
    correct = np.where(inref)[0]
    frozen_only = np.array(sorted(set(correct) | set(np.where(frozen)[0])))
    k = len(frozen_only) - len(correct)
    summ = np.where((loc == "scalp") & ~inval & inref)[0]          # v3.1 summary set
    valid_scalp = np.where((loc == "scalp") & ~inval)[0]           # amplitude set (as WP2)
    need = np.array(sorted(set(summ) | set(valid_scalp)))
    pos_s = np.searchsorted(need, summ); pos_v = np.searchsorted(need, valid_scalp)

    def ref_of(cond):
        if cond == "correct":     return Y[correct].mean(axis=0)
        if cond == "wrong":       return Y[scalp_cz].mean(axis=0)
        if cond == "frozen_only": return Y[frozen_only].mean(axis=0)
        if cond == "zero_k":      return Y[correct].sum(axis=0) / (len(correct) + k)
        if cond == "median":      return np.median(Y[scalp_cz], axis=0)
        bad = sorted(set(np.where(inval)[0]) | set(np.where((loc == "scalp") & ~inref)[0]))
        Z = interpolate(Y, names, bad, sf) if bad else Y
        return Z[scalp_cz].mean(axis=0)

    out = {}
    for cond in CONDS:
        Yc = Y[need] - ref_of(cond)[None, :]
        Pb = []
        for s, e in blocks:
            f, P = welch(Yc[:, s:e], fs=sf, nperseg=int(2 * sf), noverlap=int(sf), window="hann", axis=-1)
            Pb.append(P)
        Pm = np.mean(Pb, axis=0)
        fits = [v.fit_aperiodic(f, Pm[j], 2) for j in pos_s]
        ex = np.array([d["exponent"] for d in fits], float); r2 = np.array([d["r2"] for d in fits], float)
        ok = r2 >= RMIN
        out[cond] = dict(
            exponent=float(np.median(ex[ok])) if ok.any() else np.nan,
            n_fit_fail=int((~ok).sum()), n_fit_error=int(np.isnan(r2).sum()),
            n_fit_low_r2=int(((r2 < RMIN) & ~np.isnan(r2)).sum()),
            median_rms_1_110_uV=float(np.median([v.spectral_features(f, Pm[j])["rms_1_110_uV"] for j in pos_v])),
            median_rms_2_40_uV=float(np.median([np.sqrt(_integ(f, Pm[j], 2, 40, v)) for j in pos_v])),
            median_alpha_8_13=float(np.median([_integ(f, Pm[j], 8, 13, v) for j in pos_v])),
            _ex=ex, _ok=ok)
        del Yc, Pb; gc.collect()

    # gate G-H1 (as WP2)
    if not abs(out["correct"]["exponent"] - saved_S) <= TOL:
        raise GateFailure(f"G-H1: {pid} correct exponent {out['correct']['exponent']!r} differs from saved {saved_S!r}")

    longest = F.longest_identical_run_s.values
    whole = frozen & (longest >= n / sf - 1.0 / sf)
    n_whole, n_epi = int(whole.sum()), int((frozen & ~whole).sum())
    group = GROUPS[0] if frozen.sum() == 0 else (GROUPS[2] if n_epi else GROUPS[1])
    res = dict(participant_id=pid, group=group, n_frozen_scalp_whole=n_whole, n_frozen_scalp_episodic=n_epi,
               k_added=int(k), n_correct_reference=int(len(correct)))
    base = out["correct"]
    for cond in CONDS:
        o = out[cond]
        for key in ("exponent", "n_fit_fail", "n_fit_error", "n_fit_low_r2", "median_rms_1_110_uV",
                    "median_rms_2_40_uV", "median_alpha_8_13"):
            res[f"{cond}__{key}"] = o[key]
        if cond == "correct":
            continue
        res[f"{cond}__inflation_1_110"] = o["median_rms_1_110_uV"] / base["median_rms_1_110_uV"]
        res[f"{cond}__inflation_2_40"] = o["median_rms_2_40_uV"] / base["median_rms_2_40_uV"]
        res[f"{cond}__alpha_ratio"] = o["median_alpha_8_13"] / base["median_alpha_8_13"]
        res[f"{cond}__exponent_error"] = o["exponent"] - base["exponent"]
        both = base["_ok"] & o["_ok"]
        res[f"{cond}__fixed_set_error"] = (float(np.median(o["_ex"][both]) - np.median(base["_ex"][both]))
                                           if both.any() else np.nan)
        res[f"{cond}__fixed_set_n"] = int(both.sum())

    # gate G-H2: WP2's three conditions and grouping reproduced
    checks = [("group", res["group"], wp2_row["group"])]
    for cond in ("correct", "wrong", "frozen_only"):
        checks.append((f"{cond}__exponent", res[f"{cond}__exponent"], wp2_row[f"{cond}__exponent"]))
    for cond in ("wrong", "frozen_only"):
        checks.append((f"{cond}__inflation", res[f"{cond}__inflation_1_110"], wp2_row[f"{cond}__inflation_ratio"]))
    for name, a, b in checks:
        same = (a == b) if isinstance(a, str) else ((np.isnan(a) and np.isnan(b)) or abs(a - b) <= TOL)
        if not same:
            raise GateFailure(f"G-H2: {pid} {name} = {a!r}, WP2 has {b!r}")

    # freeze timing and gate G-H3 against the census
    timing = freeze_timing(c, X, names, np.where(frozen)[0], blocks, sf)
    mine = {r["channel"]: r["n_episodes_full"] for r in timing}
    if mine != census_eps:
        raise GateFailure(f"G-H3: {pid} frozen-scalp episode counts {mine} differ from census {census_eps}")
    whole_names = {names[i] for i in np.where(whole)[0]}
    for r in timing:
        r["participant_id"] = pid; r["whole_recording"] = r["channel"] in whole_names
    part = [r for r in timing if not r["whole_recording"]]
    res.update(partial_transitions_full=sum(r["transitions_full"] for r in part),
               partial_transitions_ec=sum(r["transitions_ec"] for r in part),
               partial_episodes_ec=sum(r["n_episodes_ec"] for r in part),
               partial_frozen_s_ec=float(sum(r["frozen_s_ec"] for r in part)),
               ec_s=float(timing[0]["ec_s"]) if timing else float(sum(e - s for s, e in blocks) / sf),
               timing=timing)
    return res


def exact_ci(x):
    x = np.sort(np.asarray(x, float)); x = x[np.isfinite(x)]; n = len(x)
    if n == 0: return np.nan, np.nan, np.nan
    ks = [j for j in range(1, n + 1) if binom.cdf(j - 1, n, .5) <= .025]
    if not ks: return float(np.median(x)), np.nan, np.nan
    j = max(ks); return float(np.median(x)), float(x[j - 1]), float(x[n - j])


def summarise():
    d = os.path.join(RUN, "per_child")
    def _read(f):
        with open(os.path.join(d, f)) as fh: return json.load(fh)
    J = [_read(f) for f in sorted(os.listdir(d)) if f.endswith(".json") and not f.endswith(".failed.json")]
    fails = [_read(f) for f in sorted(os.listdir(d)) if f.endswith(".failed.json")]
    S = os.path.join(RUN, f"summary_{time.strftime('%Y%m%d_%H%M%S')}"); os.makedirs(S, exist_ok=False)
    timing = pd.DataFrame([t for j in J for t in j.get("timing", [])])
    H = pd.DataFrame([{k: val for k, val in j.items() if k != "timing"} for j in J])
    H.to_csv(os.path.join(S, "harm2b_per_child.csv"), index=False)
    timing.to_csv(os.path.join(S, "harm2b_timing_per_channel.csv"), index=False)
    pd.DataFrame(fails).to_csv(os.path.join(S, "harm2b_failures.csv"), index=False)

    rows = []
    for grp in ("ALL",) + GROUPS:
        g = H if grp == "ALL" else H[H.group == grp]
        for cond in CONTRASTS:
            for metric in ("inflation_1_110", "inflation_2_40", "exponent_error", "fixed_set_error", "alpha_ratio"):
                m, lo, hi = exact_ci(g[f"{cond}__{metric}"])
                r = dict(group=grp, reference=cond, metric=metric, n=int(g[f"{cond}__{metric}"].notna().sum()),
                         median=m, ci_low=lo, ci_high=hi, max=float(g[f"{cond}__{metric}"].max()) if len(g) else np.nan)
                if metric in ("exponent_error", "fixed_set_error"):
                    e = g[f"{cond}__{metric}"]
                    r["n_gt_0_05"] = int((e.abs() > ERR_THRESHOLD).sum())
                    r["pct_gt_0_05_of_estimable"] = float(100 * (e.abs() > ERR_THRESHOLD).sum() / max(e.notna().sum(), 1))
                    r["n_no_estimate"] = int(e.isna().sum())
                rows.append(r)
    T = pd.DataFrame(rows); T.to_csv(os.path.join(S, "harm2b_summary.csv"), index=False)

    def med(grp, cond, metric):
        return float(T[(T.group == grp) & (T.reference == cond) & (T.metric == metric)]["median"].iloc[0])
    reading = {}
    # 1. content (transients) versus dilution, partly frozen group, 1-110 Hz and 2-40 Hz
    for band in ("inflation_1_110", "inflation_2_40"):
        z, fo = med(PARTLY, "zero_k", band), med(PARTLY, "frozen_only", band)
        if z < 1.1 and fo > 2:
            verdict = "content (transients), not dilution"
        elif fo > 1 and np.log(z) / np.log(fo) >= 0.5:
            verdict = "dilution a substantial contributor"
        else:
            verdict = "mixed"
        reading[f"1_content_vs_dilution_{band}"] = dict(zero_k_median=z, frozen_only_median=fo, verdict=verdict)
    # 2. the 28-channel child
    cr = H[H.participant_id == CASE_PID]
    if len(cr):
        r = cr.iloc[0]
        reading["2_case_" + CASE_PID] = {f"{cnd}__{m}": float(r[f"{cnd}__{m}"]) for cnd in ("frozen_only", "zero_k")
                                         for m in ("inflation_1_110", "inflation_2_40", "exponent_error")}
    # 3. median reference protective?
    e = H[H.group == PARTLY]["median__exponent_error"]
    pct = float(100 * (e.abs() > ERR_THRESHOLD).sum() / max(e.notna().sum(), 1))
    mi = med(PARTLY, "median", "inflation_1_110")
    reading["3_median_reference"] = dict(
        partly_inflation_median=mi, partly_pct_gt_0_05=pct, partly_n_no_estimate=int(e.isna().sum()),
        verdict="protective" if (mi < 1.1 and pct < 10) else "not protective by the pre-stated rule",
        cost_no_frozen_pct_gt_0_05=float(T[(T.group == GROUPS[0]) & (T.reference == "median") &
                                           (T.metric == "exponent_error")]["pct_gt_0_05_of_estimable"].iloc[0]))
    # 6. fixed-set versus WP2 error
    reading["6_fixed_set_vs_wp2_partly"] = {cnd: dict(wp2=med(PARTLY, cnd, "exponent_error"),
                                                       fixed_set=med(PARTLY, cnd, "fixed_set_error"))
                                            for cnd in ("frozen_only", "wrong")}
    # 8. within-segment dose-response, partly frozen group
    p = H[H.group == PARTLY].copy()
    p["log_infl"] = np.log(p["frozen_only__inflation_1_110"]); p["abs_err"] = p["frozen_only__exponent_error"].abs()
    dr = {}
    for x in ("partial_transitions_ec", "partial_frozen_s_ec", "n_frozen_scalp_episodic", "partial_transitions_full"):
        a = spearmanr(p[x], p["log_infl"], nan_policy="omit"); b = spearmanr(p[x], p["abs_err"], nan_policy="omit")
        dr[x] = dict(rho_log_inflation=float(a.statistic), p_inflation=float(a.pvalue),
                     rho_abs_error=float(b.statistic), p_error=float(b.pvalue))
    reading["8_dose_response_partly"] = dr
    # 9. low-inflation children
    low = p[p["frozen_only__inflation_1_110"] < 1.1]
    reading["9_low_inflation"] = dict(n=int(len(low)), n_no_transition_in_ec=int((low.partial_transitions_ec == 0).sum()))
    atomic_json(reading, os.path.join(S, "harm2b_readings.json"))

    import scipy, fooof, mne
    prov = dict(children=len(H), failures=len(fails),
                gate_G_H1="passed for every child (checked per child; a failure stops the run)",
                gate_G_H2="passed for every child", gate_G_H3="passed for every child",
                versions=dict(numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__,
                              fooof=fooof.__version__, mne=mne.__version__),
                rmin=RMIN, tolerance=TOL, error_threshold=ERR_THRESHOLD)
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
    wp2_path = latest(f"{WP2_RUN}/summary_*", "harm_per_child.csv")
    W = pd.read_csv(wp2_path).set_index("participant_id")
    cen_path = latest(f"{CENSUS_RUN}/summary_*", "census_channels.csv")
    CEN = pd.read_csv(cen_path)
    CEN = CEN[(CEN.release == "R3") & (CEN.location == "scalp")]
    print(f"WP2 results: {wp2_path}\ncensus channels: {cen_path}")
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
            msg = (f"OK {res['group'][:22]:<22} infl frozen {res['frozen_only__inflation_1_110']:.2f} "
                   f"zero_k {res['zero_k__inflation_1_110']:.2f} median {res['median__inflation_1_110']:.2f}")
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
    print(f"GATES (gates_provenance.json): children {prov['children']}, failures {prov['failures']}; G-H1, G-H2, G-H3 passed")
    print("\nREADINGS (harm2b_readings.json):"); print(json.dumps(reading, indent=1, default=float))
    print("\nPARTLY FROZEN GROUP (harm2b_summary.csv):")
    print(T[T.group == PARTLY].round(4).to_string(index=False))
    print("\nNO FROZEN SCALP CHANNEL (harm2b_summary.csv):")
    print(T[(T.group == GROUPS[0]) & T.metric.isin(["inflation_1_110", "exponent_error"])].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
