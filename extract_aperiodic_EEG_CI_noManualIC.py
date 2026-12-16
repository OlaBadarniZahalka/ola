"""
extract_aperiodic_EEG_CI_noManualIC.py
  CHECK COPY: CI files WITHOUT the manual implant-IC removal (_ADJeye_ICL),
  NH files as in the main run. Output -> FOOOF_CI_noManualIC
========================
Aperiodic (1/f) + periodic (peak) parameterization of resting-state EEG with
FOOOF, for CI and NH children, eyes CLOSED and eyes OPEN.

Input: the FINAL cleaned files of the new pipeline (0.1-45 Hz, MADE + ADJUST
eye ICs + ICLabel, 2-s epochs). For CI the files with the manual implant-IC
review applied:
    NH : <folder>\\<id>\\<id>_eeg_<open|close>_ucbip_hlpfilt0145_ADJeye_ICL.set
    CI : <folder>\\<id>\\<id>_eeg_<open|close>_CI_ucbip_hlpfilt0145_ADJeye_ICL_MAN.set

Method
    * Each CHANNEL gets its own FOOOF fit (no averaging of spectra across
      channels: a sum of power laws with different slopes is not a power law
      and would bias the exponent). ROI values are means of the per-channel
      PARAMETERS over channels that passed QC.
    * Power spectrum: Welch (Hann) on every 2-s epoch (0.5 Hz resolution),
      averaged over epochs. Linear power in uV^2/Hz - FOOOF takes the log10.
    * Fit range 1-40 Hz (the 45 Hz low-pass has a 0.1 Hz transition band,
      so the spectrum up to 40 Hz is untouched), aperiodic mode 'fixed'.

Output (in <BASE_DIR>\\FOOOF_ADJeye_ICL):
    ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv  one row per channel (for the LMM)
    ALL_PATIENTS_APERIODIC_ROI_MEAN.csv            one row per subject x condition x ROI
    FOOOF_recording_QC.csv                         one row per recording
    FOOOF_settings.txt                             settings, for the methods section
    FOOOF_QC\\<group>_<cond>_<id>.png              FOOOF report per recording
    ALL_PATIENTS_PSD.csv                           spectra (only with --psd-only)

Rows of excluded recordings are kept but get QC_ok = False, so the R scripts
drop them automatically. The R scripts read this folder when it is given as
their first argument, e.g.
    Rscript aperiodic_LMM.R "C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL"

Requirements (once, in a terminal):
    pip install numpy scipy pandas matplotlib fooof

Run:
    python extract_aperiodic_EEG.py
    python extract_aperiodic_EEG.py --aperiodic-mode knee     (sensitivity analysis)
    python extract_aperiodic_EEG.py --psd-only                (spectra only, no FOOOF)
    python extract_aperiodic_EEG.py --ci-auto                 (sensitivity: CI without manual IC review)
"""

import argparse
import os
import warnings
from datetime import datetime

import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.ndimage import median_filter
from scipy.signal import welch

warnings.filterwarnings("ignore", category=DeprecationWarning)
_show, warnings.showwarning = warnings.showwarning, lambda *a, **k: None
from fooof import FOOOFGroup  # noqa: E402  (fooof 1.1 prints a deprecation notice on import)
warnings.showwarning = _show

# =============================================================================
# 1. PATHS AND SUBJECTS
# =============================================================================
BASE_DIR = r"C:\Users\A\Dropbox\OlaEEG\eeganalysis"
OUT_SUBDIR = "FOOOF_CI_noManualIC"   # check copy (main run: FOOOF_ADJeye_ICL)

# (group, condition): (folder, file name; {id} = subject number)
DATASETS = {
    ("NH", "closed"): ("eeg_close_eye", "{id}_eeg_close_ucbip_hlpfilt0145_ADJeye_ICL.set"),
    ("NH", "open"):   ("eeg_open_eye",  "{id}_eeg_open_ucbip_hlpfilt0145_ADJeye_ICL.set"),
    ("CI", "closed"): ("eeg_close_CI",  "{id}_eeg_close_CI_ucbip_hlpfilt0145_ADJeye_ICL_MAN.set"),
    ("CI", "open"):   ("eeg_open_CI",   "{id}_eeg_open_CI_ucbip_hlpfilt0145_ADJeye_ICL_MAN.set"),
}

SUBJECT_IDS = {
    "NH": [2, 3, 4, 6, 7, 9, 10, 11, 12, 13, 15, 16, 17, 18, 19, 20, 21, 22,
           23, 24, 25, 26, 28, 29, 30, 31, 32],
    "CI": list(range(1, 26)),
}
# Recordings that do not exist (not reported as missing)
NO_RECORDING = {("CI", "open", 1), ("CI", "open", 10)}

# Recordings excluded from the analysis (kept in the output with QC_ok = False)
EXCLUDE = {
    ("CI", "closed", 6):  "low-pass at ~30 Hz in the recording (spectrum cliff)",
    ("CI", "closed", 22): "only 60 s of clean data",
    ("CI", "open", 16):   "EO file identical to EC file (duplicate recording); EC kept",
}
MIN_SECONDS = 60          # recordings with less clean data are excluded too

# Recordings kept, but marked for sensitivity analyses
SENSITIVITY = {
    ("CI", "open", 5):    "only 80 s of clean data",
    ("CI", "closed", 16): "EO file was identical to this EC file; EO dropped",
}

OUTPUT_FILE = "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv"
ROI_FILE = "ALL_PATIENTS_APERIODIC_ROI_MEAN.csv"
RECORDING_FILE = "FOOOF_recording_QC.csv"
PSD_FILE = "ALL_PATIENTS_PSD.csv"
SAVE_QC_PLOTS = True

# =============================================================================
# 2. CHANNELS AND ROIs  (ROIs identical to aperiodic_LMM.R)
# =============================================================================
VALID_CHANNELS = ['Fp1', 'Fp2', 'F7', 'F3', 'Fz', 'F4', 'F8', 'FT7',
                  'FC3', 'FCz', 'FC4', 'FT8', 'T7', 'C3', 'Cz', 'C4',
                  'T8', 'CP3', 'CPz', 'CP4', 'P3', 'Pz', 'P4', 'O1', 'Oz', 'O2']

ROIS = {
    "Frontal":        ["F3", "Fz", "F4"],
    "FrontoCentral":  ["FC3", "FCz", "FC4", "Cz"],
    "Temporal":       ["FT7", "T7", "FT8", "T8"],     # near the implants in CI
    "CentroParietal": ["CP3", "CPz", "CP4", "Pz"],
    "Occipital":      ["O1", "Oz", "O2"],
}

# =============================================================================
# 3. SPECTRAL + FOOOF SETTINGS
# =============================================================================
FREQ_RANGE = [1, 40]

FOOOF_SETTINGS = dict(
    peak_width_limits=[1, 8],   # >= 2 x the 0.5 Hz frequency resolution
    max_n_peaks=6,
    min_peak_height=0.1,
    peak_threshold=2.0,
    aperiodic_mode="fixed",
    verbose=False,
)

BANDS = {"Theta": (4, 8), "Alpha": (8, 13), "Beta": (13, 30)}

# QC per channel fit (fits failing these get QC_ok = False)
MIN_R2 = 0.80
MAX_ERROR = 0.15

# Narrow spectral lines (e.g. from the CI sound processor): a run of bins at or
# above NARROW_FMIN that sits > NARROW_THRESH log10 units (x2 power) above the
# local median spectrum and is at most NARROW_MAX_WIDTH Hz wide.
NARROW_FMIN = 15
NARROW_THRESH = 0.3
NARROW_MAX_WIDTH = 1.5
# FOOOF peaks within this distance (Hz) of a narrow line in the same channel are
# not used as theta/alpha/beta peaks (they are equipment lines, not rhythms).
LINE_GUARD_HZ = 1.0

# Channel outliers within a recording (typically EMG, which flattens the
# spectrum): exponent more than OUTLIER_MAD robust SDs from the median exponent
# of the other channels of the same recording. Applied identically in NH and CI.
OUTLIER_MAD = 3.0


# =============================================================================
# READING EEGLAB FILES  (no MNE needed)
# =============================================================================
def _field(s, name, default=None):
    return getattr(s, name, default) if not isinstance(s, dict) else s.get(name, default)


def load_set(path):
    """Read an EEGLAB .set (+ .fdt). Returns data (trials, channels, samples)
    in uV, channel labels and sampling rate."""
    m = loadmat(path, squeeze_me=True, struct_as_record=False)
    eeg = m["EEG"] if "EEG" in m else m          # old format: struct 'EEG'; new: flat fields
    nbchan = int(_field(eeg, "nbchan"))
    pnts = int(_field(eeg, "pnts"))
    trials = int(_field(eeg, "trials"))
    srate = float(_field(eeg, "srate"))
    data = _field(eeg, "data")
    if isinstance(data, str):                    # data in a separate .fdt file
        fdt = os.path.join(os.path.dirname(path), data)
        if not os.path.isfile(fdt):
            fdt = os.path.splitext(path)[0] + ".fdt"
        raw = np.fromfile(fdt, dtype="<f4")
        if raw.size != nbchan * pnts * trials:
            raise ValueError(f".fdt has {raw.size} values, expected {nbchan * pnts * trials}")
        data = raw.reshape((nbchan, pnts * trials), order="F")
    data = np.asarray(data, dtype=np.float64).reshape((nbchan, pnts, trials), order="F")
    data = np.transpose(data, (2, 0, 1))         # -> trials x channels x samples
    locs = np.atleast_1d(_field(eeg, "chanlocs"))
    labels = [str(_field(c, "labels")).strip() for c in locs]
    return data, labels, srate


def compute_psd(data, srate):
    """Welch PSD (Hann, one window per epoch) averaged over epochs, uV^2/Hz."""
    n = data.shape[-1]
    freqs, p = welch(data, fs=srate, window="hann", nperseg=n, noverlap=0,
                     detrend="constant", axis=-1)
    return freqs, p.mean(axis=0)                 # channels x freqs


def narrow_peaks(freqs, psd):
    """Centre frequencies (Hz) of narrow spectral lines in one spectrum."""
    df = freqs[1] - freqs[0]
    keep = (freqs >= FREQ_RANGE[0]) & (freqs <= FREQ_RANGE[1])
    f, logp = freqs[keep], np.log10(psd[keep])
    base = median_filter(logp, size=int(round(4 / df)) + 1, mode="nearest")
    hit = ((logp - base) > NARROW_THRESH) & (f >= NARROW_FMIN)
    found, i = [], 0
    while i < len(hit):
        if hit[i]:
            j = i
            while j + 1 < len(hit) and hit[j + 1]:
                j += 1
            if (j - i + 1) * df <= NARROW_MAX_WIDTH:
                found.append(f[i + np.argmax(logp[i:j + 1] - base[i:j + 1])])
            i = j + 1
        else:
            i += 1
    return found


# =============================================================================
# HELPERS
# =============================================================================
def strongest_peak(peaks, lo, hi, lines=()):
    """(CF, PW, BW) of the strongest peak with CF in [lo, hi), else NaNs.
    Peaks within LINE_GUARD_HZ of a narrow line are ignored."""
    if peaks is None or len(peaks) == 0:
        return np.nan, np.nan, np.nan
    peaks = np.atleast_2d(peaks)
    in_band = (peaks[:, 0] >= lo) & (peaks[:, 0] < hi)
    for f in lines:
        in_band &= np.abs(peaks[:, 0] - f) > LINE_GUARD_HZ
    if not in_band.any():
        return np.nan, np.nan, np.nan
    sub = peaks[in_band]
    cf, pw, bw = sub[np.argmax(sub[:, 1])]
    return cf, pw, bw


def base_row(group, cond, sid, fname, ch):
    row = dict(Group=group, Condition=cond, Subject=sid, Filename=fname,
               Channel=ch, ROI=next((r for r, chs in ROIS.items()
                                     if ch.upper() in [c.upper() for c in chs]), ""),
               Offset=np.nan, Exponent=np.nan, Knee=np.nan, R_squared=np.nan,
               Fit_error=np.nan, N_peaks=np.nan)
    for b in BANDS:
        row.update({f"{b}_CF": np.nan, f"{b}_PW": np.nan, f"{b}_BW": np.nan})
    row.update(Narrow_peaks_Hz="", Exponent_robust_z=np.nan,
               QC_fit_ok=False, QC_ok=False, Note="")
    return row


def find_file(base_dir, group, cond, sid):
    folder, template = DATASETS[(group, cond)]
    return os.path.join(base_dir, folder, str(sid), template.format(id=sid))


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
# ONE RECORDING
# =============================================================================
def process_file(path, group, cond, sid, qc_dir, settings):
    fname = os.path.basename(path)
    data, labels, srate = load_set(path)
    n_ep, seconds = data.shape[0], data.shape[0] * data.shape[2] / srate

    lookup = {lab.upper(): i for i, lab in enumerate(labels)}
    present = [c for c in VALID_CHANNELS if c.upper() in lookup]
    missing = [c for c in VALID_CHANNELS if c.upper() not in lookup]

    freqs, psd_all = compute_psd(data, srate)
    psds = psd_all[[lookup[c.upper()] for c in present]] if present else psd_all[:0]

    key = (group, cond, sid)
    exclude = EXCLUDE.get(key, "")
    if not exclude and seconds < MIN_SECONDS:
        exclude = f"only {seconds:.0f} s of clean data"
    sens = SENSITIVITY.get(key, "")

    rows = []
    for c in missing:
        r = base_row(group, cond, sid, fname, c)
        r["Note"] = "channel missing"
        rows.append(r)

    good_spec = np.all(np.isfinite(psds), axis=1) & np.all(psds > 0, axis=1)
    fg = FOOOFGroup(**settings)
    if good_spec.any():
        fg.fit(freqs, psds[good_spec], FREQ_RANGE)

    k = 0
    for i, ch in enumerate(present):
        r = base_row(group, cond, sid, fname, ch)
        rows.append(r)
        if not good_spec[i]:
            r["Note"] = "flat / non-finite spectrum"
            continue
        fm = fg.get_fooof(k)
        k += 1
        lines = narrow_peaks(freqs, psds[i])
        r["Narrow_peaks_Hz"] = " ".join(f"{f:g}" for f in lines)
        if not fm.has_model:
            r["Note"] = "fit failed"
            continue
        ap = fm.aperiodic_params_
        r.update(Offset=ap[0], Exponent=ap[-1],
                 Knee=ap[1] if len(ap) == 3 else np.nan,
                 R_squared=fm.r_squared_, Fit_error=fm.error_,
                 N_peaks=len(fm.peak_params_))
        for b, (lo, hi) in BANDS.items():
            cf, pw, bw = strongest_peak(fm.peak_params_, lo, hi, lines)
            r.update({f"{b}_CF": cf, f"{b}_PW": pw, f"{b}_BW": bw})
        ok = (fm.r_squared_ >= MIN_R2) and (fm.error_ <= MAX_ERROR) and (ap[-1] > 0)
        r["QC_fit_ok"] = r["QC_ok"] = bool(ok)
        r["Note"] = "" if ok else "low fit quality"

    # channel outliers within the recording (robust z of the exponent)
    fitted = [r for r in rows if r["QC_fit_ok"]]
    if len(fitted) >= 5:
        e = np.array([r["Exponent"] for r in fitted])
        med = np.median(e)
        mad = 1.4826 * np.median(np.abs(e - med))
        if mad > 0:
            for r in fitted:
                z = (r["Exponent"] - med) / mad
                r["Exponent_robust_z"] = round(float(z), 2)
                if abs(z) > OUTLIER_MAD:
                    r["QC_ok"] = False
                    r["Note"] = "exponent outlier within recording (likely EMG)"

    for r in rows:
        r.update(Epochs=n_ep, Seconds=round(seconds, 1),
                 Excluded=bool(exclude), Exclusion_reason=exclude, Sensitivity=sens)
        if exclude:
            r["QC_ok"] = False
            r["Note"] = "; ".join(x for x in (r["Note"], "excluded: " + exclude) if x)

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

    return rows


# =============================================================================
# SUMMARIES
# =============================================================================
NUM_COLS = ["Offset", "Exponent", "Knee", "R_squared", "Fit_error", "N_peaks"] + \
           [f"{b}_{p}" for b in BANDS for p in ("CF", "PW", "BW")]


def roi_means(df):
    """Mean of the per-channel parameters over QC-passed channels, per ROI and
    over all channels ('All'). Peak columns: mean over channels with a peak."""
    good = df[df["QC_ok"]]
    keys = ["Group", "Condition", "Subject"]
    parts = []
    for roi, chs in list(ROIS.items()) + [("All", VALID_CHANNELS)]:
        sub = good[good["Channel"].str.upper().isin([c.upper() for c in chs])]
        if sub.empty:
            continue
        m = sub.groupby(keys)[NUM_COLS].mean()
        m["N_good_channels"] = sub.groupby(keys).size()
        m["N_channels_ROI"] = len(chs)
        for b in BANDS:
            m[f"{b}_peak_pct"] = 100 * sub.groupby(keys)[f"{b}_CF"].apply(lambda x: x.notna().mean())
        m.insert(0, "ROI", roi)
        parts.append(m.reset_index())
    out = pd.concat(parts, ignore_index=True)
    flags = df.groupby(keys)[["Sensitivity"]].first().reset_index()
    return out.merge(flags, on=keys, how="left")


def recording_summary(df):
    keys = ["Group", "Condition", "Subject"]
    g = df.groupby(keys)
    rec = g.agg(Filename=("Filename", "first"), Epochs=("Epochs", "first"),
                Seconds=("Seconds", "first"),
                Channels_fitted=("Exponent", lambda x: int(x.notna().sum())),
                Channels_QC_ok=("QC_ok", "sum"),
                Mean_R2=("R_squared", "mean"), Mean_exponent=("Exponent", "mean"),
                Excluded=("Excluded", "first"), Exclusion_reason=("Exclusion_reason", "first"),
                Sensitivity=("Sensitivity", "first")).reset_index()
    narrow = g["Narrow_peaks_Hz"].apply(
        lambda s: " ".join(sorted({f for x in s if x for f in x.split()}, key=float)))
    rec["Narrow_peaks_Hz_any_channel"] = narrow.values
    rec["Channels_with_narrow_peak"] = g["Narrow_peaks_Hz"].apply(
        lambda s: int((s != "").sum())).values
    return rec


def write_settings(out_dir, settings):
    with open(os.path.join(out_dir, "FOOOF_settings.txt"), "w") as f:
        f.write(f"Run: {datetime.now():%Y-%m-%d %H:%M}\n")
        f.write("Input: NH _ADJeye_ICL, CI _ADJeye_ICL_MAN (0.1-45 Hz, 2-s epochs)\n")
        f.write("PSD: Welch, Hann window = 2-s epoch, no overlap, mean over epochs, uV^2/Hz\n")
        f.write(f"Fit range: {FREQ_RANGE[0]}-{FREQ_RANGE[1]} Hz, one fit per channel\n")
        f.write(f"FOOOF settings: {settings}\n")
        f.write(f"Bands: {BANDS}\n")
        f.write(f"Channel QC: R2 >= {MIN_R2}, error <= {MAX_ERROR}, exponent > 0, and "
                f"exponent within {OUTLIER_MAD:g} robust SD (MAD) of the recording median "
                f"(QC_fit_ok = fit criteria only)\n")
        f.write(f"Band peaks: FOOOF peaks within {LINE_GUARD_HZ:g} Hz of a narrow line ignored\n")
        f.write(f"ROIs: {ROIS}\n")
        f.write(f"Excluded: {EXCLUDE}; and < {MIN_SECONDS} s clean data\n")
        f.write(f"Sensitivity flags: {SENSITIVITY}\n")
        f.write(f"Narrow-peak screen: >= {NARROW_FMIN} Hz, > x{10 ** NARROW_THRESH:.1f} "
                f"above the 4-Hz running median, width <= {NARROW_MAX_WIDTH} Hz\n")


# =============================================================================
# MAIN
# =============================================================================
def recordings(base_dir):
    """Yield (group, cond, sid, path) for every expected recording."""
    for (group, cond) in DATASETS:
        for sid in SUBJECT_IDS[group]:
            if (group, cond, sid) in NO_RECORDING:
                continue
            yield group, cond, sid, find_file(base_dir, group, cond, sid)


def use_ci_auto_files():
    """Sensitivity analysis: CI files WITHOUT the manual implant-IC review
    (same automatic cleaning as NH)."""
    for cond in ("closed", "open"):
        folder, template = DATASETS[("CI", cond)]
        DATASETS[("CI", cond)] = (folder, template.replace("_ADJeye_ICL_MAN.set", "_ADJeye_ICL.set"))


def main(base_dir, aperiodic_mode, ci_auto=False):
    out_dir = os.path.join(base_dir, OUT_SUBDIR + ("" if aperiodic_mode == "fixed" else "_knee")
                           
                           + ("" if FREQ_RANGE == [1, 40] else f"_{FREQ_RANGE[0]:g}-{FREQ_RANGE[1]:g}Hz"))
    qc_dir = os.path.join(out_dir, "FOOOF_QC")
    os.makedirs(qc_dir, exist_ok=True)
    settings = dict(FOOOF_SETTINGS, aperiodic_mode=aperiodic_mode)

    all_rows, missing_files = [], []
    current = None
    for group, cond, sid, path in recordings(base_dir):
        if (group, cond) != current:
            current = (group, cond)
            print(f"\n===== {group} / eyes {cond} =====")
        if not os.path.isfile(path):
            print(f"  [MISSING] {path}")
            missing_files.append(path)
            continue
        print(f"  {group} {cond:6s} {sid:2d}", end=" ... ")
        try:
            rows = process_file(path, group, cond, sid, qc_dir, settings)
            all_rows.extend(rows)
            fitted = [r for r in rows if not np.isnan(r["Exponent"])]
            ok = sum(r["QC_ok"] for r in rows)
            mean_r2 = np.mean([r["R_squared"] for r in fitted]) if fitted else np.nan
            msg = (f"{rows[0]['Seconds']:5.0f} s | {len(fitted)}/{len(VALID_CHANNELS)} fitted, "
                   f"{ok} QC ok, mean R2 = {mean_r2:.3f}")
            if rows[0]["Excluded"]:
                msg += f"  [EXCLUDED: {rows[0]['Exclusion_reason']}]"
            n_narrow = sum(1 for r in rows if r["Narrow_peaks_Hz"])
            if n_narrow:
                msg += f"  [narrow peaks in {n_narrow} ch]"
            print(msg)
        except Exception as e:
            print(f"[ERROR] {e}")

    if not all_rows:
        print("\nNothing was processed.")
        return

    df = pd.DataFrame(all_rows)
    out = safe_to_csv(df, os.path.join(out_dir, OUTPUT_FILE))
    print(f"\n[DONE] channel level : {out}  ({len(df)} rows)")
    out = safe_to_csv(roi_means(df), os.path.join(out_dir, ROI_FILE))
    print(f"[DONE] ROI means     : {out}")
    rec = recording_summary(df)
    out = safe_to_csv(rec, os.path.join(out_dir, RECORDING_FILE))
    print(f"[DONE] recording QC  : {out}")
    write_settings(out_dir, settings)

    used = df[~df["Excluded"]]
    fitted = used[used["Exponent"].notna()]
    print(f"\n[QC] {(~fitted['QC_fit_ok']).sum()} of {len(fitted)} channel fits below the fit "
          f"thresholds (R2/error/exponent); recordings not excluded")
    outl = fitted[fitted["QC_fit_ok"] & ~fitted["QC_ok"]]
    print(f"[QC] {len(outl)} more channels flagged as exponent outliers within their "
          f"recording (|robust z| > {OUTLIER_MAD:g})")
    if len(outl):
        print("     per group/condition:")
        print(outl.groupby(["Group", "Condition"]).size().to_string())
        print("     per ROI:")
        print(outl.groupby(["Group", outl["ROI"].replace("", "none")]).size().to_string())
        print("     recordings with >= 3 outlier channels:")
        many = outl.groupby(["Group", "Condition", "Subject"])["Channel"].apply(" ".join)
        many = many[many.str.split().str.len() >= 3]
        print(many.to_string() if len(many) else "     none")
    print(f"[QC] excluded recordings: {int(rec['Excluded'].sum())}; missing files: {len(missing_files)}")
    nar = rec[rec["Channels_with_narrow_peak"] > 0]
    if len(nar):
        print("\nRecordings with narrow spectral lines (check in FOOOF_QC):")
        print(nar[["Group", "Condition", "Subject", "Channels_with_narrow_peak",
                   "Narrow_peaks_Hz_any_channel"]].to_string(index=False))
    good = df[df["QC_ok"]]
    print("\nMean exponent per group/condition (QC-passed channels):")
    print(good.groupby(["Group", "Condition"])["Exponent"]
              .agg(["mean", "std", "count"]).round(3).to_string())


def main_psd(base_dir):
    """Save only the power spectra (for the classic spectrum figure); no FOOOF."""
    out_dir = os.path.join(base_dir, OUT_SUBDIR)
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    for group, cond, sid, path in recordings(base_dir):
        if not os.path.isfile(path):
            print(f"  [MISSING] {path}")
            continue
        print(f"  {group} {cond} {sid}")
        try:
            data, labels, srate = load_set(path)
            freqs, psd = compute_psd(data, srate)
            keep = (freqs >= FREQ_RANGE[0] - 1) & (freqs <= FREQ_RANGE[1] + 2)
            lookup = {lab.upper(): i for i, lab in enumerate(labels)}
            for ch in VALID_CHANNELS:
                if ch.upper() not in lookup:
                    continue
                r = dict(Group=group, Condition=cond, Subject=sid, Channel=ch)
                r.update({f"{f:.2f}": v for f, v in zip(freqs[keep], psd[lookup[ch.upper()], keep])})
                rows.append(r)
        except Exception as e:
            print(f"  [ERROR] {e}")
    out = safe_to_csv(pd.DataFrame(rows), os.path.join(out_dir, PSD_FILE))
    print(f"\n[DONE] power spectra saved: {out}  ({len(rows)} channel spectra)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dir", default=BASE_DIR,
                    help="folder that contains eeg_close_CI, eeg_close_eye, ...")
    ap.add_argument("--aperiodic-mode", default="fixed", choices=["fixed", "knee"],
                    help="'knee' = sensitivity analysis, written to FOOOF_ADJeye_ICL_knee")
    ap.add_argument("--psd-only", action="store_true",
                    help="only save the power spectra (ALL_PATIENTS_PSD.csv), no FOOOF")
    ap.add_argument("--ci-auto", action="store_true",
                    help="sensitivity: CI files without the manual implant-IC review "
                         "(_ADJeye_ICL, like NH); always on in this copy")
    ap.add_argument("--freq-range", nargs=2, type=float, metavar=("LOW", "HIGH"),
                    help="sensitivity: fit range in Hz, e.g. --freq-range 1 25 to stay below "
                         "the main EMG band; written to FOOOF_ADJeye_ICL_1-25Hz")
    args = ap.parse_args()
    if args.freq_range:
        FREQ_RANGE[:] = args.freq_range
    args.ci_auto = True   # CI-auto copy: CI files WITHOUT manual implant-IC removal
    use_ci_auto_files()
    if args.psd_only:
        main_psd(args.base_dir)
    else:
        main(args.base_dir, args.aperiodic_mode, args.ci_auto)
