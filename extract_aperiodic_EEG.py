"""
extract_aperiodic_EEG.py
========================
Aperiodic (1/f) + periodic (peak) parameterization of resting-state EEG
with FOOOF, for CI and NH children, eyes CLOSED and eyes OPEN.

For every subject x condition x channel it writes one row with:
    offset, exponent, R², fit error, number of peaks,
    strongest theta / alpha / beta peak (centre frequency, power, bandwidth)
    and a QC flag.

Output (in SAVE_DIR):
    ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv   one row per channel (long format)
    ALL_PATIENTS_APERIODIC_SUBJECT_MEAN.csv         one row per subject x condition
                                                    (mean over good channels)
    FOOOF_QC/<group>_<cond>_<id>.png                FOOOF group report per subject

Requirements (once, in a terminal):
    pip install mne fooof pandas matplotlib

Run:
    python extract_aperiodic_EEG.py
"""

import argparse
import glob
import os
import re
import sys
import warnings
from datetime import datetime

import numpy as np
import pandas as pd
import mne
from fooof import FOOOFGroup

warnings.filterwarnings("ignore", category=DeprecationWarning)
mne.set_log_level("ERROR")

# =============================================================================
# 1. PATHS
# =============================================================================
BASE_DIR = r"C:\Users\olaba\Dropbox\OlaEEG\eeganalysis"

FOLDERS = {
    # (group, condition): folder
    ("CI", "closed"): "eeg_close_CI",
    ("NH", "closed"): "eeg_close_eye",
    ("CI", "open"):   "eeg_open_CI",
    ("NH", "open"):   "eeg_open_eye",
}

# Subjects
SUBJECT_IDS = {
    "NH": range(2, 33),   # NH 2..32
    "CI": range(1, 26),   # CI 1..25
}

# Exact file to read in each subject folder: the LAST processing step
# (filtered 0.1-30 Hz + ICA-corrected). {id} is replaced by the subject number.
#   <folder>\<id>\<id>_eeg_close_CI_ucbip_hlpfilt0130_ICA_Corr.set
FILE_NAMES = {
    ("CI", "closed"): "{id}_eeg_close_CI_ucbip_hlpfilt0130_ICA_Corr.set",
    ("NH", "closed"): "{id}_eeg_close_ucbip_hlpfilt0130_ICA_Corr.set",
    ("CI", "open"):   "{id}_eeg_open_CI_ucbip_hlpfilt0130_ICA_Corr.set",
    ("NH", "open"):   "{id}_eeg_open_ucbip_hlpfilt0130_ICA_Corr.set",
}
# If the exact name is not found (e.g. eyes-open files are named a bit
# differently), fall back to any "<id>_*_ICA_Corr.set" in that subject folder.
FALLBACK_PATTERN = "{id}_*_ICA_Corr.set"

# ---- NEW PIPELINE (Dec 2026): 0.1-45 Hz filter, MADE, automatic ADJUST (eye) +
# ICLabel removal in BOTH groups, then manual removal of CI-artifact components
# in CI children only ("_MAN"). Run with:  python extract_aperiodic_EEG.py --pipeline v2
FILE_NAMES_V2 = {
    ("CI", "closed"): "{id}_eeg_close_CI_ucbip_hlpfilt0145_ADJeye_ICL_MAN.set",
    ("NH", "closed"): "{id}_eeg_close_ucbip_hlpfilt0145_ADJeye_ICL.set",
    ("CI", "open"):   "{id}_eeg_open_CI_ucbip_hlpfilt0145_ADJeye_ICL_MAN.set",
    ("NH", "open"):   "{id}_eeg_open_ucbip_hlpfilt0145_ADJeye_ICL.set",
}
FALLBACK_PATTERN_V2 = {"CI": "{id}_*hlpfilt0145_ADJeye_ICL_MAN.set",
                       "NH": "{id}_*hlpfilt0145_ADJeye_ICL.set"}

# ---- v3: files made by preprocess_v3.m (same pipeline for CI and NH;
# pass-band up to 45 Hz) -> FOOOF 1-40 Hz.  python extract_aperiodic_EEG.py --pipeline v3
FILE_NAMES_V3 = {
    ("CI", "closed"): "{id}_eeg_close_CI_v3_clean.set",
    ("NH", "closed"): "{id}_eeg_close_v3_clean.set",
    ("CI", "open"):   "{id}_eeg_open_CI_v3_clean.set",
    ("NH", "open"):   "{id}_eeg_open_v3_clean.set",
}
FALLBACK_PATTERN_V3 = {"CI": "{id}_*_v3_clean.set", "NH": "{id}_*_v3_clean.set"}
FREQ_RANGE_V3 = [1, 40]

OUTPUT_FILE = "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv"
SUBJECT_MEAN_FILE = "ALL_PATIENTS_APERIODIC_SUBJECT_MEAN.csv"
SAVE_QC_PLOTS = True
FALLBACK_PATTERN_GROUP = None   # set by --pipeline v2
PSD_SUFFIX = ""                 # "_v2" for --pipeline v2

# =============================================================================
# 2. CHANNELS
# =============================================================================
VALID_CHANNELS = ['Fp1', 'Fp2', 'F7', 'F3', 'Fz', 'F4', 'F8', 'FT7',
                  'FC3', 'FCz', 'FC4', 'FT8', 'T7', 'C3', 'Cz', 'C4',
                  'T8', 'CP3', 'CPz', 'CP4', 'P3', 'Pz', 'P4', 'O1', 'Oz', 'O2']

# =============================================================================
# 3. SPECTRAL + FOOOF SETTINGS
# =============================================================================
# Your files are filtered 0.1-30 Hz ("hlpfilt0130"). The fit range must stay
# BELOW the low-pass roll-off, otherwise the filter slope is mistaken for a
# steep 1/f exponent. 1-25 Hz is a safe range for 0.1-30 Hz data.
FREQ_RANGE = [1, 25]

WELCH_WIN_SEC = 4        # 4 s windows -> 0.25 Hz resolution
WELCH_OVERLAP = 0.5      # 50 % overlap

FOOOF_SETTINGS = dict(
    peak_width_limits=[1, 8],   # typical for children's resting EEG
    max_n_peaks=6,
    min_peak_height=0.1,
    peak_threshold=2.0,
    aperiodic_mode="fixed",     # no knee needed in a 1-25 Hz range
    verbose=False,
)

BANDS = {"Theta": (4, 8), "Alpha": (8, 13), "Beta": (13, 20)}   # low beta, as in recent paediatric FOOOF studies

# Settings for the 0.1-45 Hz data (--pipeline v2). The fit stays below the
# 45 Hz low-pass roll-off; check the filter's passband edge in EEG.history
# before widening it to 1-40 Hz.
FREQ_RANGE_V2 = [1, 35]
BANDS_V2 = {"Theta": (4, 8), "Alpha": (8, 13), "Beta": (13, 20),   # low beta
            "BetaFull": (13, 30)}

# QC thresholds (rows failing these get QC_ok = False)
MIN_R2 = 0.80
MAX_ERROR = 0.15


# =============================================================================
# HELPERS
# =============================================================================
def subject_id_from_path(path):
    """Subject id = name of the sub-folder (e.g. ...\\eeg_close_CI\\7\\7_eeg...set -> '7')."""
    sub = os.path.basename(os.path.dirname(path))
    if sub.isdigit():
        return sub
    m = re.match(r"(\d+)", os.path.basename(path))
    return m.group(1) if m else os.path.splitext(os.path.basename(path))[0]


def find_files(folder, ids, name_template, fallback=None):
    r"""One file per subject: <folder>\<id>\<exact name>.
    Only the subject folder itself is searched (not 'graph' etc.)."""
    files = []
    for sid in ids:
        sub_dir = os.path.join(folder, str(sid))
        exact = os.path.join(sub_dir, name_template.format(id=sid))
        if os.path.isfile(exact):
            files.append(exact)
            continue
        hits = sorted(glob.glob(os.path.join(sub_dir, (fallback or FALLBACK_PATTERN).format(id=sid))),
                      key=os.path.getmtime)
        if hits:
            print(f"  [NOTE] subject {sid}: exact name not found, using "
                  f"{os.path.basename(hits[-1])}")
            files.append(hits[-1])
        else:
            print(f"  [SKIP] subject {sid}: not found {exact}")
    return files


def load_eeg(path):
    """Load an EEGLAB .set as continuous Raw; fall back to Epochs if it is epoched."""
    try:
        return mne.io.read_raw_eeglab(path, preload=True)
    except Exception:
        return mne.read_epochs_eeglab(path)


def compute_psd(inst, picks):
    """Welch PSD in µV²/Hz (linear, NOT dB - FOOOF does the log10 itself)."""
    sf = inst.info["sfreq"]
    n_per_seg = int(round(WELCH_WIN_SEC * sf))
    if isinstance(inst, mne.BaseEpochs):
        n_per_seg = min(n_per_seg, len(inst.times))
    else:
        n_per_seg = min(n_per_seg, inst.n_times)
    kw = dict(method="welch", picks=picks,
              fmin=max(FREQ_RANGE[0] - 1, 0), fmax=FREQ_RANGE[1] + 2,
              n_fft=n_per_seg, n_per_seg=n_per_seg,
              n_overlap=int(n_per_seg * WELCH_OVERLAP), window="hann")
    if isinstance(inst, mne.BaseEpochs):
        spec = inst.compute_psd(**kw)
        psds, freqs = spec.get_data(return_freqs=True)
        psds = psds.mean(axis=0)                 # average over epochs
    else:
        # reject_by_annotation skips 'bad' / boundary segments
        spec = inst.compute_psd(reject_by_annotation=True, **kw)
        psds, freqs = spec.get_data(return_freqs=True)
    return psds * 1e12, freqs                     # V²/Hz -> µV²/Hz


def strongest_peak(peaks, lo, hi):
    """Return (CF, PW, BW) of the strongest peak with CF in [lo, hi), else NaNs."""
    if peaks is None or len(peaks) == 0:
        return np.nan, np.nan, np.nan
    peaks = np.atleast_2d(peaks)
    in_band = (peaks[:, 0] >= lo) & (peaks[:, 0] < hi)
    if not in_band.any():
        return np.nan, np.nan, np.nan
    sub = peaks[in_band]
    cf, pw, bw = sub[np.argmax(sub[:, 1])]
    return cf, pw, bw


def empty_row(group, cond, sid, fname, ch, note):
    row = dict(Group=group, Condition=cond, Subject=sid, Filename=fname,
               Channel=ch, Offset=np.nan, Exponent=np.nan, R_squared=np.nan,
               Fit_error=np.nan, N_peaks=np.nan)
    for b in BANDS:
        row.update({f"{b}_CF": np.nan, f"{b}_PW": np.nan, f"{b}_BW": np.nan})
    row.update(QC_ok=False, Note=note)
    return row


def process_file(path, group, cond, qc_dir):
    sid = subject_id_from_path(path)
    fname = os.path.basename(path)
    inst = load_eeg(path)

    # case-insensitive channel matching
    lookup = {ch.upper(): ch for ch in inst.ch_names}
    present = [lookup[c.upper()] for c in VALID_CHANNELS if c.upper() in lookup]
    missing = [c for c in VALID_CHANNELS if c.upper() not in lookup]

    rows = [empty_row(group, cond, sid, fname, c, "channel missing") for c in missing]
    if not present:
        return rows, len(present), missing

    psds, freqs = compute_psd(inst, present)

    fg = FOOOFGroup(**FOOOF_SETTINGS)
    good_spec = np.all(np.isfinite(psds), axis=1) & np.all(psds > 0, axis=1)
    fg.fit(freqs, psds[good_spec] if good_spec.any() else psds[:0], FREQ_RANGE)

    k = 0
    for i, ch in enumerate(present):
        if not good_spec[i]:
            rows.append(empty_row(group, cond, sid, fname, ch,
                                  "flat / non-finite spectrum"))
            continue
        fm = fg.get_fooof(k)
        k += 1
        if not fm.has_model:
            rows.append(empty_row(group, cond, sid, fname, ch, "fit failed"))
            continue
        row = dict(Group=group, Condition=cond, Subject=sid, Filename=fname,
                   Channel=ch,
                   Offset=fm.aperiodic_params_[0],
                   Exponent=fm.aperiodic_params_[-1],
                   R_squared=fm.r_squared_,
                   Fit_error=fm.error_,
                   N_peaks=len(fm.peak_params_))
        for b, (lo, hi) in BANDS.items():
            cf, pw, bw = strongest_peak(fm.peak_params_, lo, hi)
            row.update({f"{b}_CF": cf, f"{b}_PW": pw, f"{b}_BW": bw})
        ok = (fm.r_squared_ >= MIN_R2) and (fm.error_ <= MAX_ERROR) \
            and (fm.aperiodic_params_[-1] > 0)
        row.update(QC_ok=bool(ok), Note="" if ok else "low fit quality")
        rows.append(row)

    if SAVE_QC_PLOTS and len(fg.group_results) > 0:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        try:
            fg.plot()
            plt.gcf().suptitle(f"{group} {cond} subject {sid}")
            plt.savefig(os.path.join(qc_dir, f"{group}_{cond}_{sid}.png"), dpi=100)
        finally:
            plt.close("all")

    return rows, len(present), missing


PSD_FILE = "ALL_PATIENTS_PSD.csv"


def psd_rows(path, group, cond):
    """Power spectra (µV²/Hz, linear) of the valid channels of one recording."""
    sid = subject_id_from_path(path)
    inst = load_eeg(path)
    lookup = {ch.upper(): ch for ch in inst.ch_names}
    present = [lookup[c.upper()] for c in VALID_CHANNELS if c.upper() in lookup]
    if not present:
        return []
    psds, freqs = compute_psd(inst, present)
    rows = []
    for ch, p in zip(present, psds):
        r = dict(Group=group, Condition=cond, Subject=sid, Channel=ch)
        r.update({f"{f:.2f}": v for f, v in zip(freqs, p)})
        rows.append(r)
    return rows


def main_psd(base_dir):
    """Save only the power spectra (for the classic spectrum figure); no FOOOF."""
    rows = []
    for (group, cond), sub in FOLDERS.items():
        folder = os.path.join(base_dir, sub)
        files = find_files(folder, list(SUBJECT_IDS[group]), FILE_NAMES[(group, cond)])
        print(f"===== {group} / eyes {cond}: {len(files)} files =====")
        for n, path in enumerate(files, 1):
            print(f"  [{n}/{len(files)}] {os.path.basename(path)}")
            try:
                rows.extend(psd_rows(path, group, cond))
            except Exception as e:
                print(f"  [ERROR] {e}")
    out = safe_to_csv(pd.DataFrame(rows), os.path.join(base_dir, PSD_FILE.replace(".csv", PSD_SUFFIX + ".csv")))
    print(f"\n[DONE] power spectra saved: {out}  ({len(rows)} channel spectra)")


def safe_to_csv(df, path):
    """Write CSV; if the file is locked (open in Excel / Dropbox sync) use a new name."""
    try:
        df.to_csv(path, index=False)
        return path
    except PermissionError:
        alt = path.replace(".csv", datetime.now().strftime("_%Y%m%d_%H%M%S.csv"))
        df.to_csv(alt, index=False)
        print(f"[WARN] {path} is open/locked -> saved as {alt}")
        return alt


# =============================================================================
# MAIN
# =============================================================================
def main(base_dir):
    save_dir = base_dir
    qc_dir = os.path.join(save_dir, "FOOOF_QC" + PSD_SUFFIX)
    os.makedirs(qc_dir, exist_ok=True)

    all_rows = []
    for (group, cond), sub in FOLDERS.items():
        folder = os.path.join(base_dir, sub)
        print(f"\n===== {group} / eyes {cond}: {folder} =====")
        ids = list(SUBJECT_IDS[group])
        files = find_files(folder, ids, FILE_NAMES[(group, cond)],
                           FALLBACK_PATTERN_GROUP.get(group) if FALLBACK_PATTERN_GROUP else None)
        print(f"  {len(files)} / {len(ids)} subject files found")
        if not files:
            print("  [WARN] no files found - check the folder name / FILE_NAMES")
        for n, path in enumerate(files, 1):
            print(f"  [{n}/{len(files)}] {os.path.basename(path)}", end=" ... ")
            try:
                rows, n_ch, missing = process_file(path, group, cond, qc_dir)
                all_rows.extend(rows)
                fitted = [r for r in rows if not np.isnan(r["Exponent"])]
                mean_r2 = np.mean([r["R_squared"] for r in fitted]) if fitted else np.nan
                msg = f"{len(fitted)}/{len(VALID_CHANNELS)} ch fitted, mean R²={mean_r2:.3f}"
                if missing:
                    msg += f"  (missing: {', '.join(missing)})"
                print(msg)
            except Exception as e:
                print(f"[ERROR] {e}")

    if not all_rows:
        print("\nNothing was processed.")
        return

    df = pd.DataFrame(all_rows)
    out = safe_to_csv(df, os.path.join(save_dir, OUTPUT_FILE))
    print(f"\n[DONE] channel-level results : {out}  ({len(df)} rows)")

    # Subject-level summary: mean over channels that passed QC
    num_cols = ["Offset", "Exponent", "R_squared", "Fit_error", "N_peaks"] + \
               [f"{b}_{p}" for b in BANDS for p in ("CF", "PW", "BW")]
    good = df[df["QC_ok"]]
    subj = good.groupby(["Group", "Condition", "Subject"])[num_cols].mean()
    subj["N_good_channels"] = good.groupby(["Group", "Condition", "Subject"]).size()
    subj = subj.reset_index()
    out2 = safe_to_csv(subj, os.path.join(save_dir, SUBJECT_MEAN_FILE))
    print(f"[DONE] subject-level means   : {out2}")

    n_bad = (~df["QC_ok"]).sum()
    print(f"[QC] {n_bad} of {len(df)} channel fits flagged (see 'Note' column)")
    print("\nMean exponent per group/condition (good channels):")
    print(good.groupby(["Group", "Condition"])["Exponent"]
              .agg(["mean", "std", "count"]).round(3).to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dir", default=BASE_DIR,
                    help="folder that contains eeg_close_CI, eeg_close_eye, ...")
    ap.add_argument("--pipeline", choices=["v1", "v2", "v3"], default="v1",
                    help="v1 = old 0.1-30 Hz ICA_Corr files; v2 = 0.1-45 Hz "
                         "ADJeye_ICL (NH) / ADJeye_ICL_MAN (CI) files; "
                         "v3 = *_v3_clean.set from preprocess_v3.m (fit 1-40 Hz)")
    ap.add_argument("--psd-only", action="store_true",
                    help="only save the power spectra (ALL_PATIENTS_PSD.csv), no FOOOF")
    args = ap.parse_args()
    if args.pipeline == "v2":
        FILE_NAMES = FILE_NAMES_V2
        FALLBACK_PATTERN_GROUP = FALLBACK_PATTERN_V2
        FREQ_RANGE = FREQ_RANGE_V2
        BANDS = BANDS_V2
        OUTPUT_FILE = OUTPUT_FILE.replace(".csv", "_v2.csv")
        SUBJECT_MEAN_FILE = SUBJECT_MEAN_FILE.replace(".csv", "_v2.csv")
        PSD_SUFFIX = "_v2"
        print(f"[v2] fit {FREQ_RANGE} Hz, bands {BANDS}")
    elif args.pipeline == "v3":
        FILE_NAMES = FILE_NAMES_V3
        FALLBACK_PATTERN_GROUP = FALLBACK_PATTERN_V3
        FREQ_RANGE = FREQ_RANGE_V3
        BANDS = BANDS_V2
        OUTPUT_FILE = OUTPUT_FILE.replace(".csv", "_v3.csv")
        SUBJECT_MEAN_FILE = SUBJECT_MEAN_FILE.replace(".csv", "_v3.csv")
        PSD_SUFFIX = "_v3"
        print(f"[v3] fit {FREQ_RANGE} Hz, bands {BANDS}")
    if args.psd_only:
        main_psd(args.base_dir)
    else:
        main(args.base_dir)
