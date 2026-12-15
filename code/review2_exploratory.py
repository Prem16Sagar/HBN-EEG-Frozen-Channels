# Exploratory analyses added after the second external review (NOT pre-specified).
# Recomputes, from the files in results/, every post-review number in the paper:
# exact median CIs, frozen-only age-slope contrast, worst-case values for the two children
# without an exponent, dose-response correlations, duration bands, per-criterion detection,
# brief-freeze clustering, threshold sensitivity (Table S6), Cramer's V, episode summaries.
# Usage: python review2_exploratory.py [--harm path/to/harm_per_child_with_age_sex.csv]
#        [--r10json path/to/census_v1_r10r11/per_child]
# The age-slope part needs age and sex, which were removed from results/harm/harm_per_child.csv;
# merge them from the HBN-EEG Release 3 participants.tsv or pass the original harm file.
import argparse, glob, json, os, numpy as np, pandas as pd
from scipy.stats import binom, spearmanr, chi2_contingency
ap = argparse.ArgumentParser(); ap.add_argument("--harm"); ap.add_argument("--r10json"); a = ap.parse_args()
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
H = pd.read_csv(a.harm or f"{RES}/harm/harm_per_child.csv")
CH = pd.concat([pd.read_csv(f"{RES}/census/census_channels_R1-R9.csv"), pd.read_csv(f"{RES}/census/census_channels_R10.csv")])
EP = pd.concat([pd.read_csv(f"{RES}/census/census_episodes_R1-R9.csv"), pd.read_csv(f"{RES}/census/census_episodes_R10.csv")])
REC = pd.concat([pd.read_csv(f"{RES}/census/census_recordings_R1-R9.csv"), pd.read_csv(f"{RES}/census/census_recordings_R10.csv")])
D = pd.read_csv(f"{RES}/detection/detector_xrel_per_channel.csv"); CS = pd.read_csv(f"{RES}/census/combined_summary.csv").set_index("release")
CH["wr"] = CH.whole_recording.astype(str).str.lower().eq("true"); EPI = ">=1 episodic frozen scalp channel"

def med_ci(v):                                     # exact order-statistic CI for a median
    v = np.sort(np.asarray(v)); n = len(v); j = max(k for k in range(1, n + 1) if binom.cdf(k - 1, n, .5) <= .025)
    return np.median(v), v[j - 1], v[n - j]
print("== exact median CIs")
for g in H.group.unique():
    for c in ("frozen_only__inflation_ratio", "frozen_only__exponent_error", "wrong__inflation_ratio", "wrong__exponent_error"):
        v = H.loc[H.group == g, c].dropna(); m, lo, hi = med_ci(v); print(f"  {g[:30]:30s} {c:30s} n={len(v):3d} {m:.4g} [{lo:.4g}, {hi:.4g}]")
e = H[H.group == EPI]
print("  partly frozen, |error|>0.05:", int((e.frozen_only__exponent_error.abs() > .05).sum()), "of", int(e.frozen_only__exponent_error.notna().sum()))

if {"age", "sex"} <= set(H.columns):
    import statsmodels.api as sm, statsmodels.formula.api as smf, warnings; warnings.filterwarnings("ignore")
    sl = lambda df, c: smf.rlm(f"{c} ~ age + C(sex)", data=df, M=sm.robust.norms.HuberT()).fit().params["age"]
    d = H.dropna(subset=["correct__exponent", "wrong__exponent", "frozen_only__exponent"]).reset_index(drop=True)
    print("== age slopes (n=%d): correct %.4f  wrong %.4f  frozen_only %.4f" % (len(d), sl(d, "correct__exponent"), sl(d, "wrong__exponent"), sl(d, "frozen_only__exponent")))
    rng = np.random.default_rng(20261101)
    for ref in ("frozen_only", "wrong"):
        bs = []
        for _ in range(2000):
            s = d.iloc[rng.integers(0, len(d), len(d))]; bs.append(sl(s, f"{ref}__exponent") - sl(s, "correct__exponent"))
        print(f"  {ref} diff {sl(d, f'{ref}__exponent') - sl(d, 'correct__exponent'):+.4f} CI {np.round(np.percentile(bs, [2.5, 97.5]), 4)}")
        err = e[f"{ref}__exponent_error"].dropna()
        for delta in (err.max(), err.min(), err.quantile(.9)):
            x = H.copy(); m = x[f"{ref}__exponent"].isna(); x.loc[m, f"{ref}__exponent"] = x.loc[m, "correct__exponent"] + delta
            x = x.dropna(subset=["correct__exponent", f"{ref}__exponent"])
            print(f"    impute {delta:+.3f}: diff {sl(x, f'{ref}__exponent') - sl(x, 'correct__exponent'):+.4f}")
else:
    print("== age slopes skipped: no age/sex columns (see usage)")

print("== dose-response (partly frozen group, census counts over the full recording)")
p = CH[(CH.release == "R3") & (CH.location == "scalp") & (~CH.wr)].groupby("participant_id").agg(
    n_partial=("channel", "size"), episodes=("n_episodes", "sum"), frozen_s=("total_frozen_s", "sum"), longest=("longest_s", "max"))
e2 = e.merge(p, left_on="participant_id", right_index=True)
for x in ("n_partial", "episodes", "frozen_s", "longest"):
    r1 = spearmanr(e2[x], np.log(e2.frozen_only__inflation_ratio)); r2 = spearmanr(e2[x], e2.frozen_only__exponent_error.abs(), nan_policy="omit")
    print(f"  {x:10s} rho_infl {r1.statistic:+.2f}  rho_abs_err {r2.statistic:+.2f}")
e2["band"] = pd.cut(e2.longest, [1, 5, 30, 1e9], right=False, labels=["1-5 s", "5-30 s", ">=30 s"])
print(e2.groupby("band", observed=True).frozen_only__inflation_ratio.agg(["size", "median"]))
lo = e2.frozen_only__inflation_ratio < 1.1
print("  inflation<1.1:", int(lo.sum()), " median longest", e2[lo].longest.median(), "vs", e2[~lo].longest.median())

print("== detection criteria by band")
D["crit"] = D.criteria.fillna("MISSED"); D["flat"] = D.crit.str.contains("bad_by_flat")
print(D.groupby("band").agg(n=("channel", "size"), flat=("flat", "sum"), missed=("crit", lambda s: (s == "MISSED").sum())))
print("  changed by RANSAC:", int(((D.caught == True) & (D.caught_without_ransac == False)).sum()))
b = D[D.band.str.startswith("[1, 5)")].groupby("participant_id").caught.agg(["sum", "size"])
print("  brief-freeze recordings", len(b), " all caught in", int((b["sum"] == b["size"]).sum()), " largest", b.sort_values("size").iloc[-1].to_dict())

print("== threshold sensitivity (Table S6)"); N = len(REC)
for T in (1, 2, 5, 10, 30):
    s = CH[CH.longest_s >= T]; ps = s[(s.location == "scalp") & (~s.wr)]
    na = s[["release", "participant_id"]].drop_duplicates().shape[0]; nps = ps[["release", "participant_id"]].drop_duplicates().shape[0]
    print(f"  {T:>3} s: any {na} ({100 * na / N:.1f}%)  partly scalp {nps} ({100 * nps / N:.1f}%)")
sp = CH[(CH.location == "scalp") & (~CH.wr)].groupby(["release", "participant_id"]).longest_s.max()
print("  5 s rule misses", int((CH.longest_s < 5).sum()), "of", len(CH), "channels; all partial scalp freezes in", int((sp < 5).sum()), "of", len(sp), "recordings")
if a.r10json:
    J = [json.load(open(f)) for f in glob.glob(f"{a.r10json}/R10_*.json") if not f.endswith((".nofile.json", ".failed.json"))]
    mx = np.array([max(v for k, v in j["longest_run_s_all"].items() if k != "Cz" and v is not None) for j in J])
    for T in (0.01, 0.05, 0.1, 0.25, 0.5, 1.0): print(f"  R10 run >= {T} s: {(mx >= T).sum()} ({100 * (mx >= T).mean():.1f}%)")

print("== Cramer's V (Releases 1-10)")
T = CS.loc[[f"R{i}" for i in range(1, 10)] + ["R10 (census rule)"]]
for c in ("code", "any_frozen", "scalp_episodic"):
    k = T[f"n_{c}"].values; n = T.scanned.values; chi2 = chi2_contingency(np.vstack([k, n - k]).T, correction=False)[0]
    print(f"  {c:15s} chi2 {chi2:.1f}  V {np.sqrt(chi2 / n.sum()):.2f}  range {100 * (k / n).min():.1f}-{100 * (k / n).max():.1f}%")

print("== episodes (Releases 1-10)")
per = EP.groupby(["release", "participant_id"]).duration_s.size()
print(f"  {len(EP)} episodes, median {EP.duration_s.median():.1f} s, IQR {EP.duration_s.quantile(.25):.1f}-{EP.duration_s.quantile(.75):.1f}; "
      f"per recording median {per.median():.0f}; top 1% of recordings hold {per.sort_values().iloc[-int(len(per) * .01):].sum() / len(EP):.3f}")
print("  channel bands:", CH.band.value_counts().to_dict())
