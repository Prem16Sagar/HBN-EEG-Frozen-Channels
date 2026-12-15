# Per-release selection counts and frozen-channel prevalence by curator status (Supplementary Table S8).
# Inputs: the public participants.tsv of each release, saved as participants_R1.tsv ... participants_R10.tsv
# in the working folder (Releases 1-9 from FCP-INDI cmi_bids_R*/participants.tsv; Release 10 from
# OpenNeuro ds005515/participants.tsv), and the census tables in ../results/census/.
# Writes selection_by_release.csv and frozen_by_status.csv (counts only; no participant data).
import os, pandas as pd
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "census")
rec = pd.concat([pd.read_csv(f"{RES}/census_recordings_R1-R9.csv"), pd.read_csv(f"{RES}/census_recordings_R10.csv")])
ch = pd.concat([pd.read_csv(f"{RES}/census_channels_R1-R9.csv"), pd.read_csv(f"{RES}/census_channels_R10.csv")])
ch["wr"] = ch.whole_recording.astype(str).str.lower().eq("true")
P = []
for i in range(1, 11):
    d = pd.read_csv(f"participants_R{i}.tsv", sep="\t", dtype=str)
    d["participant_id"] = d.participant_id.str.replace("^sub-", "", regex=True); d["release"] = f"R{i}"
    P.append(d[["release", "participant_id", "RestingState"]])
P = pd.concat(P); rows = []
for r, g in P.groupby("release", sort=False):
    sel = set(g[g.RestingState.isin(["available", "caution"])].participant_id); sc = set(rec[rec.release == r].participant_id)
    rows.append(dict(release=r, listed=len(g), available=int((g.RestingState == "available").sum()),
                     caution=int((g.RestingState == "caution").sum()), unavailable=int((g.RestingState == "unavailable").sum()),
                     selected=len(sel), scanned=len(sc), selected_not_scanned=len(sel - sc), scanned_not_selected=len(sc - sel)))
S = pd.DataFrame(rows); S.loc[len(S)] = ["Total"] + S.iloc[:, 1:].sum().tolist(); S.to_csv("selection_by_release.csv", index=False); print(S.to_string(index=False))
m = rec.merge(P, on=["release", "participant_id"], how="left")
sp = ch[(ch.location == "scalp") & (~ch.wr)][["release", "participant_id"]].drop_duplicates().assign(scalp_partial=True)
m = m.merge(sp, on=["release", "participant_id"], how="left"); m["scalp_partial"] = m.scalp_partial.fillna(False).astype(bool)
for c in ("any_frozen", "any_known_code"): m[c] = m[c].astype(str).str.lower().eq("true")
out = []
for r in ("R2", "R3", "R6", "R10"):
    for st in ("caution", "available"):
        x = m[(m.release == r) & (m.RestingState == st)]
        out.append(dict(release=r, status=st, n=len(x), any_frozen=int(x.any_frozen.sum()),
                        value_193893_78125=int(x.any_known_code.sum()), partly_frozen_scalp=int(x.scalp_partial.sum())))
F = pd.DataFrame(out); F.to_csv("frozen_by_status.csv", index=False); print(F.to_string(index=False))
