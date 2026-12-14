"""
build_analysis_files.py
=======================
Builds the two analysis files that the R scripts read, from the NEW FOOOF
results (extract_aperiodic_EEG.py) plus the child-level variables (age,
behaviour, questionnaires) taken from the previous APERIODIC_ALL_DATA_ROI.csv.

Input
    <FOOOF_DIR>\\ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv   new FOOOF, one row per channel
    <COVARIATES>   previous APERIODIC_ALL_DATA_ROI.csv (only its child-level
                   columns are used: Age_years, behaviour, SSQ, SIFTER)

Output (in FOOOF_DIR)
    APERIODIC_ALL_DATA_ROI.csv      one row per child x condition x ROI
    APERIODIC_ALL_DATA_CHANNEL.csv  one row per child x condition x channel

Only channels with QC_ok = True are used (fit QC, within-recording exponent
outliers and excluded recordings are already set in QC_ok). Both_conditions
is True when the child has a usable recording in both conditions.

Run:
    python build_analysis_files.py
"""

import argparse
import os

import numpy as np
import pandas as pd

BASE_DIR = r"C:\Users\A\Dropbox\OlaEEG\eeganalysis"
FOOOF_DIR = os.path.join(BASE_DIR, "FOOOF_ADJeye_ICL")
COVARIATES = os.path.join(BASE_DIR, "APERIODIC_ALL_DATA_ROI.csv")

# Recordings dropped here (in addition to the exclusions already set in QC_ok)
DROP = {
    ("CI", "open", 16): "EO file identical to EC file (duplicate); EC kept",
}

ROI_ORDER = ["Frontal", "FrontoCentral", "Temporal", "CentroParietal", "Occipital"]
PEAKS = [f"{b}_{p}" for b in ("Theta", "Alpha", "Beta") for p in ("CF", "PW", "BW")]
CHILD_COLS = ["Age_years", "SpeechInNoise_MELE", "DigitSpan", "DigitForward",
              "DigitBackward", "Vocabulary", "BlockDesign", "EstimatedIQ",
              "SSQ_total", "SSQ_n_items", "SIFTER_Academics", "SIFTER_Attention",
              "SIFTER_Communication", "SIFTER_Participation", "SIFTER_Behaviour",
              "SIFTER_total"]


def main(fooof_dir, covariates):
    ch = pd.read_csv(os.path.join(fooof_dir, "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv"))
    ch["QC_ok"] = ch["QC_ok"].astype(str).str.upper() == "TRUE"
    ch["Subject_ID"] = ch["Group"] + "_" + ch["Subject"].astype(str)
    ch["ROI"] = ch["ROI"].fillna("")
    for (grp, cond, sid), why in DROP.items():
        m = (ch["Group"] == grp) & (ch["Condition"] == cond) & (ch["Subject"] == sid)
        ch.loc[m, "QC_ok"] = False
        print(f"[DROP] {grp} {cond} {sid}: {why} ({int(m.sum())} rows)")

    cov = pd.read_csv(covariates)
    cov = cov[["Subject_ID"] + [c for c in CHILD_COLS if c in cov.columns]] \
        .drop_duplicates("Subject_ID")

    good = ch[ch["QC_ok"]].copy()

    # children with a usable recording in both conditions
    n_cond = good.groupby("Subject_ID")["Condition"].nunique()
    both = set(n_cond[n_cond == 2].index)

    # ---- channel file ----------------------------------------------------
    out_ch = good[["Group", "Condition", "Subject_ID", "Channel", "ROI", "Offset",
                   "Exponent", "R_squared", "Fit_error"] + PEAKS + ["Sensitivity"]].copy()
    out_ch["ROI"] = out_ch["ROI"].replace("", np.nan)
    out_ch = out_ch.merge(cov, on="Subject_ID", how="left")
    out_ch["Both_conditions"] = out_ch["Subject_ID"].isin(both)

    # ---- ROI file: mean of the per-channel parameters over QC-passed channels
    keys = ["Group", "Subject_ID", "Condition", "ROI"]
    g = good[good["ROI"] != ""].groupby(keys)
    roi = g[["Exponent", "Offset"] + PEAKS].mean()
    roi["n_channels"] = g.size()
    for b in ("Theta", "Alpha", "Beta"):
        roi[f"{b}_peak_pct"] = 100 * g[f"{b}_CF"].apply(lambda x: x.notna().mean())
    roi["Sensitivity"] = g["Sensitivity"].first()
    roi = roi.reset_index()
    roi["ROI"] = pd.Categorical(roi["ROI"], ROI_ORDER, ordered=True)
    roi = roi.merge(cov, on="Subject_ID", how="left")
    roi["Both_conditions"] = roi["Subject_ID"].isin(both)
    # numeric order (CI_1, CI_2, ... CI_10), not text order (CI_1, CI_10, CI_11, ...)
    roi["_n"] = roi["Subject_ID"].str.split("_").str[1].astype(int)
    roi = roi.sort_values(["Group", "_n", "Condition", "ROI"]).drop(columns="_n")
    out_ch["_n"] = out_ch["Subject_ID"].str.split("_").str[1].astype(int)
    out_ch = out_ch.sort_values(["Group", "_n", "Condition"], kind="stable").drop(columns="_n")

    for df, name in ((roi, "APERIODIC_ALL_DATA_ROI.csv"),
                     (out_ch, "APERIODIC_ALL_DATA_CHANNEL.csv")):
        path = os.path.join(fooof_dir, name)
        df.to_csv(path, index=False)
        print(f"[DONE] {path}  ({len(df)} rows)")

    # ---- checks ----------------------------------------------------------
    kids = roi.drop_duplicates("Subject_ID")
    print("\nChildren per group:", kids.groupby("Group").size().to_dict())
    print("Children with both conditions:",
          kids[kids["Both_conditions"]].groupby("Group").size().to_dict())
    no_age = kids[kids["Age_years"].isna()]["Subject_ID"].tolist()
    print("Children without age:", no_age if no_age else "none")
    print("\nRecordings per group x condition:")
    print(roi.drop_duplicates(["Subject_ID", "Condition"])
             .groupby(["Group", "Condition"]).size().to_string())
    print("\nROIs with fewer than 2 good channels:")
    few = roi[roi["n_channels"] < 2][["Subject_ID", "Condition", "ROI", "n_channels"]]
    print(few.to_string(index=False) if len(few) else "none")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fooof-dir", default=FOOOF_DIR)
    ap.add_argument("--covariates", default=COVARIATES,
                    help="previous APERIODIC_ALL_DATA_ROI.csv with age and behaviour")
    a = ap.parse_args()
    main(a.fooof_dir, a.covariates)
