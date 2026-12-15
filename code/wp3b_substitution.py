# =============================================================================
# WP3b -- PREP DETECTION WITH AN ORDINARY FROZEN VALUE                   (Colab cell)
# Implements revision_B_A5_spec.md, Part 1 (amendment A5; post hoc follow-up to the third review).
#
# Recordings: the cross-release detector sample recordings that contain at least one partially
# frozen channel (from WP3's detector_xrel_per_channel.csv). For each partially frozen channel,
# every sample equal to the channel's frozen value(s) is replaced by the channel's last other
# sample before that run (the first one after it if the run starts the recording): a hold-last-
# value freeze at the channel's own level. Runs shorter than 1 s of the same value are included
# (clarification made before any real data were run: they are the same artefact and would
# otherwise keep extreme values in the data). Channels frozen for the whole recording are untouched.
# Detection: WP3's own code, imported unchanged from wp3_detector_xrel.py (pyprep 0.9.0
# NoisyChannels, default criteria, detrending, same seed), without RANSAC.
# Gate G-P2: the original data of the first G_P2_N recordings are re-run; flags and criteria of
# every frozen channel must equal WP3's (RANSAC criterion excluded), or the run stops.
# Resumable: per-recording JSON written once; summaries to new folders.
# Run after: drive.mount('/content/drive'); wp3_detector_xrel.py must be in CODE_DIR.
# =============================================================================
import os, sys, json, time, glob, shutil, tempfile, gc, warnings
import numpy as np, pandas as pd

DRIVE    = "/content/drive/MyDrive/hbn"
CODE_DIR = DRIVE
WP3_RUN  = f"{DRIVE}/revision_B/detector_xrel/xrel_v1"
RUN      = f"{DRIVE}/revision_B/detector_xrel/wp3b_v1"
G_P2_N, MAX_NEW = 10, None
SHORT = ("[1, 5) s", "[5, 30) s")
LONG  = ("[30 s, whole)",)


class GateFailure(RuntimeError):
    pass


def latest(pattern, must_contain):
    c = sorted(d for d in glob.glob(pattern) if os.path.exists(os.path.join(d, must_contain)))
    if not c:
        raise FileNotFoundError(f"no folder matching {pattern} contains {must_contain}")
    return os.path.join(c[-1], must_contain)


def atomic_json(obj, path):
    with open(path + ".tmp", "w") as fh:
        json.dump(obj, fh, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    os.replace(path + ".tmp", path)


def substitute(x, values):
    """Replace every sample equal to one of `values` by the last other sample before its run
    (first other sample after it if the run starts the recording). Returns (new x, n replaced)."""
    x = x.copy(); n = len(x)
    m = np.isin(x, np.asarray(values, dtype=x.dtype))
    if not m.any():
        return x, 0
    edges = np.flatnonzero(np.diff(np.r_[0, m.astype(np.int8), 0]))
    for st, en in zip(edges[::2], edges[1::2]):                 # run covers samples [st, en)
        if st > 0:
            x[st:en] = x[st - 1]                                  # x[st-1] is not a frozen value
        elif en < n:
            x[st:en] = x[en]
    return x, int(m.sum())


def strip_ransac(crit):
    return ";".join(k for k in str(crit if isinstance(crit, str) else "").split(";") if k and k != "bad_by_ransac")


def run_recording(w, rel, pid, rows, do_substitute):
    import mne
    base = f"{w.S3_ROOT}/cmi_bids_{rel}/sub-{pid}/eeg/sub-{pid}_task-RestingState"
    tmp = tempfile.mkdtemp(prefix=f"{pid}_", dir="/content" if os.path.isdir("/content") else None)
    try:
        sp, cp = os.path.join(tmp, "eeg.set"), os.path.join(tmp, "channels.tsv")
        w.fetch(base + "_eeg.set", sp); w.fetch(base + "_channels.tsv", cp)
        X, sf = w.load_any_set(sp, base + "_eeg.set")
        names = pd.read_csv(cp, sep="\t")["name"].tolist()
        replaced = {}
        if do_substitute:
            for r in rows.itertuples():
                if str(r.band).startswith("whole"):
                    continue
                vals = [float(v) for v in str(r.values).split(";") if v]
                i = names.index(r.channel)
                X[i], k = substitute(X[i], vals)
                if k == 0:
                    raise RuntimeError(f"{pid} {r.channel}: frozen value {vals} not found in the data")
                replaced[r.channel] = k
        raw = mne.io.RawArray(X * 1e-6, mne.create_info(names, sf, "eeg"))
        raw.set_montage(mne.channels.make_standard_montage("GSN-HydroCel-129"), on_missing="ignore")
        bads = w.detect(raw, ransac=False)
        out = [dict(channel=r.channel, band=r.band, caught=r.channel in bads["bad_all"],
                    criteria=";".join(k for k, v in bads.items() if k != "bad_all" and r.channel in v),
                    samples_replaced=replaced.get(r.channel, 0)) for r in rows.itertuples()]
        return dict(release=rel, participant_id=pid, substituted=do_substitute, n_samples=int(X.shape[1]),
                    sfreq=float(sf), rows=out)
    finally:
        shutil.rmtree(tmp, ignore_errors=True); gc.collect()


def summarise(D):
    S = os.path.join(RUN, f"summary_{time.strftime('%Y%m%d_%H%M%S')}"); os.makedirs(S, exist_ok=False)
    rows = []
    d = os.path.join(RUN, "per_recording")
    for f in sorted(os.listdir(d)):
        if f.endswith(".json") and not f.endswith(".failed.json"):
            with open(os.path.join(d, f)) as fh: j = json.load(fh)
            for r in j["rows"]:
                rows.append(dict(release=j["release"], participant_id=j["participant_id"], **r))
    fails = [f for f in os.listdir(d) if f.endswith(".failed.json")]
    Sub = pd.DataFrame(rows).rename(columns={"caught": "caught_sub", "criteria": "criteria_sub"})
    M = Sub.merge(D[["release", "participant_id", "channel", "caught_without_ransac", "criteria", "values"]],
                  on=["release", "participant_id", "channel"], how="left")
    M["caught_orig"] = M["caught_without_ransac"].astype(str).str.lower().isin(("true", "1"))
    M["criteria_orig"] = M["criteria"].map(strip_ransac)
    M = M.drop(columns=["caught_without_ransac", "criteria"])
    M.to_csv(os.path.join(S, "wp3b_per_channel.csv"), index=False)
    out = []
    for name, bands in (("under 30 s", SHORT), ("30 s or more, partial", LONG)) + tuple((b, (b,)) for b in SHORT + LONG):
        g = M[M.band.isin(bands)]
        if not len(g): continue
        o, s = 100 * g.caught_orig.mean(), 100 * g.caught_sub.mean(); drop = o - s
        out.append(dict(group=name, channels=len(g), recordings=g.participant_id.nunique(),
                        flagged_original=int(g.caught_orig.sum()), flagged_substituted=int(g.caught_sub.sum()),
                        pct_original=o, pct_substituted=s, drop_points=drop,
                        reading=("depended on the extreme value" if drop >= 20 else
                                 "did not depend on the extreme value" if drop <= 5 else "partly dependent")))
    T = pd.DataFrame(out); T.to_csv(os.path.join(S, "wp3b_summary.csv"), index=False)
    crit = {}
    for b, bands in (("under 30 s", SHORT), ("30 s or more, partial", LONG)):
        g = M[M.band.isin(bands) & M.caught_sub]
        crit[b] = g.criteria_sub.str.split(";").explode().value_counts().to_dict()
    short_recs = M[M.band.isin(SHORT)].participant_id.unique()
    R = M[M.participant_id.isin(short_recs) & ~M.band.astype(str).str.startswith("whole")].groupby("participant_id")
    rec = dict(recordings_with_short_freezes=int(len(short_recs)),
               all_partial_flagged_original=int(R.caught_orig.all().sum()),
               all_partial_flagged_substituted=int(R.caught_sub.all().sum()))
    reading = dict(by_band=out, criteria_substituted=crit, per_recording=rec,
                   samples_replaced_total=int(M.samples_replaced.sum()), failures=len(fails))
    atomic_json(reading, os.path.join(S, "wp3b_readings.json"))
    return S, T, reading


def main():
    if RUN.startswith("/content/drive") and not os.path.ismount("/content/drive"):
        raise RuntimeError("Mount Google Drive first: drive.mount('/content/drive')")
    sys.path.insert(0, CODE_DIR)
    if not os.path.exists(os.path.join(CODE_DIR, "wp3_detector_xrel.py")):
        raise FileNotFoundError(f"put wp3_detector_xrel.py in {CODE_DIR}")
    import wp3_detector_xrel as w
    import pyprep, mne
    src = latest(f"{WP3_RUN}/summary_*", "detector_xrel_per_channel.csv")
    D = pd.read_csv(src)
    print(f"pyprep {pyprep.__version__}, mne {mne.__version__} | WP3 results: {src}")
    recs = (D[~D.band.astype(str).str.startswith("whole")][["release", "participant_id"]]
            .drop_duplicates().sort_values(["release", "participant_id"]).itertuples(index=False))
    recs = [tuple(r) for r in recs]
    print(f"{len(recs)} recordings with at least one partially frozen channel")
    d = os.path.join(RUN, "per_recording"); os.makedirs(d, exist_ok=True)

    # ---- gate G-P2: original data reproduce WP3 for the first G_P2_N recordings
    gpath = os.path.join(RUN, "gate_G_P2.json")
    if not os.path.exists(gpath):
        detail = []
        for rel, pid in recs[:G_P2_N]:
            rows = D[(D.release == rel) & (D.participant_id == pid)]
            res = run_recording(w, rel, pid, rows, do_substitute=False)
            new = {r["channel"]: (r["caught"], r["criteria"]) for r in res["rows"]}
            old = {r.channel: (str(r.caught_without_ransac).lower() in ("true", "1"), strip_ransac(r.criteria))
                   for r in rows.itertuples()}
            detail.append(dict(release=rel, participant_id=pid, identical=new == old, old=old, new=new))
            print(f"  G-P2 {rel} {pid}: {'identical' if new == old else 'DIFFERENT'}")
        gate = dict(recordings=len(detail), all_identical=all(x["identical"] for x in detail), detail=detail)
        if not gate["all_identical"]:
            atomic_json(gate, gpath + ".FAILED")
            raise GateFailure(f"G-P2: original data do not reproduce WP3; see {gpath}.FAILED")
        atomic_json(gate, gpath)
    print("GATE G-P2: passed")

    todo = [(rel, pid) for rel, pid in recs if not os.path.exists(os.path.join(d, f"{rel}_{pid}.json"))
            and not os.path.exists(os.path.join(d, f"{rel}_{pid}.failed.json"))]
    print(f"{len(recs) - len(todo)} done; {len(todo)} to process")
    if MAX_NEW is not None: todo = todo[:MAX_NEW]
    t_all = time.time()
    for k, (rel, pid) in enumerate(todo, 1):
        t0 = time.time()
        try:
            rows = D[(D.release == rel) & (D.participant_id == pid)]
            res = run_recording(w, rel, pid, rows, do_substitute=True)
            atomic_json(res, os.path.join(d, f"{rel}_{pid}.json"))
            part = [r for r in res["rows"] if not str(r["band"]).startswith("whole")]
            msg = f"OK partial {len(part)}, flagged after substitution {sum(r['caught'] for r in part)}"
        except Exception as e:
            atomic_json(dict(release=rel, participant_id=pid, reason=f"{type(e).__name__}: {e}"),
                        os.path.join(d, f"{rel}_{pid}.failed.json"))
            msg = f"FAIL {type(e).__name__}: {e}"
        eta = (time.time() - t_all) / k * (len(todo) - k) / 60
        print(f"[{k}/{len(todo)}] {rel} {pid} {msg} ({time.time() - t0:.0f} s, ETA {eta:.0f} min)")
    S, T, reading = summarise(D)
    pd.set_option("display.width", 220)
    print(f"\nSUMMARY FOLDER: {S}")
    print("BY BAND (wp3b_summary.csv):"); print(T.round(1).to_string(index=False))
    print("\nREADINGS (wp3b_readings.json):"); print(json.dumps(reading, indent=1, default=str))


if __name__ == "__main__":
    main()
