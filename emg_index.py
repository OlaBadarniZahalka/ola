"""
emg_index.py  -  muscle (EMG) index per channel, from the same cleaned .set files
                 that were used for FOOOF (extract_aperiodic_EEG.py).

Muscle activity adds broadband power above ~20 Hz, which flattens the spectrum
(lower exponent). Three indices per channel (all from 2-s epochs, Welch/Hann,
as in the FOOOF extraction; 30-40 Hz stays inside the 0.1-45 Hz filter):

  EMG_HF       log10 mean power 30-40 Hz (uV^2/Hz)
  EMG_HF_excess  EMG_HF minus the same recording's mean EMG_HF at Cz, CPz and Pz
               (midline sites far from the temporal muscles); muscle activity is
               focal at temporal / frontal sites, brain activity much less so
  EMG_burst    log10( 95th percentile / median ) of the per-epoch 30-40 Hz power:
               muscle activity comes in bursts (jaw clenching, swallowing), the
               aperiodic background does not. Largely independent of the exponent.

Output (in <BASE_DIR>\\FOOOF_ADJeye_ICL):  EMG_index_per_channel.csv
  Group, Condition, Subject_ID (e.g. NH_3), Channel, EMG_HF, EMG_HF_excess, EMG_burst

Run (in a terminal, in the folder with this script):
    python emg_index.py
    python emg_index.py --base-dir "C:\\Users\\A\\Dropbox\\OlaEEG\\eeganalysis"
Then run R_analysis/01_main_analysis.R: section 7c uses the file when it is there.
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.signal import welch

BASE_DIR = r"C:\Users\A\Dropbox\OlaEEG\eeganalysis"
OUT_SUBDIR = "FOOOF_ADJeye_ICL"
OUT_FILE = "EMG_index_per_channel.csv"

# Same files as extract_aperiodic_EEG.py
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
NO_RECORDING = {("CI", "open", 1), ("CI", "open", 10)}

VALID_CHANNELS = ['Fp1', 'Fp2', 'F7', 'F3', 'Fz', 'F4', 'F8', 'FT7',
                  'FC3', 'FCz', 'FC4', 'FT8', 'T7', 'C3', 'Cz', 'C4',
                  'T8', 'CP3', 'CPz', 'CP4', 'P3', 'Pz', 'P4', 'O1', 'Oz', 'O2']
REFERENCE = ["Cz", "CPz", "Pz"]
HF_BAND = (30.0, 40.0)


def _field(s, name, default=None):
    return getattr(s, name, default) if not isinstance(s, dict) else s.get(name, default)


def load_set(path):
    """EEGLAB .set (+ .fdt) -> data (trials, channels, samples), labels, srate."""
    m = loadmat(path, squeeze_me=True, struct_as_record=False)
    eeg = m["EEG"] if "EEG" in m else m
    nbchan, pnts = int(_field(eeg, "nbchan")), int(_field(eeg, "pnts"))
    trials, srate = int(_field(eeg, "trials")), float(_field(eeg, "srate"))
    data = _field(eeg, "data")
    if isinstance(data, str):
        fdt = os.path.join(os.path.dirname(path), data)
        if not os.path.isfile(fdt):
            fdt = os.path.splitext(path)[0] + ".fdt"
        raw = np.fromfile(fdt, dtype="<f4")
        data = raw.reshape((nbchan, pnts * trials), order="F")
    data = np.asarray(data, dtype=np.float64).reshape((nbchan, pnts, trials), order="F")
    data = np.transpose(data, (2, 0, 1))
    labels = [str(_field(c, "labels")).strip() for c in np.atleast_1d(_field(eeg, "chanlocs"))]
    return data, labels, srate


def emg_rows(path, group, cond, sid):
    data, labels, srate = load_set(path)
    n = data.shape[-1]
    freqs, p = welch(data, fs=srate, window="hann", nperseg=n, noverlap=0,
                     detrend="constant", axis=-1)          # epochs x channels x freqs
    band = (freqs >= HF_BAND[0]) & (freqs <= HF_BAND[1])
    hf_ep = p[:, :, band].mean(axis=2)                      # epochs x channels
    hf = np.log10(hf_ep.mean(axis=0))
    burst = np.log10(np.percentile(hf_ep, 95, axis=0) / np.median(hf_ep, axis=0))
    lookup = {lab.upper(): i for i, lab in enumerate(labels)}
    ref = [lookup[c.upper()] for c in REFERENCE if c.upper() in lookup]
    ref_hf = hf[ref].mean() if ref else np.nan
    rows = []
    for ch in VALID_CHANNELS:
        i = lookup.get(ch.upper())
        if i is None:
            continue
        rows.append(dict(Group=group, Condition=cond, Subject_ID=f"{group}_{sid}", Channel=ch,
                         EMG_HF=hf[i], EMG_HF_excess=hf[i] - ref_hf, EMG_burst=burst[i]))
    return rows


def main(base_dir):
    out_dir = os.path.join(base_dir, OUT_SUBDIR)
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    for (group, cond), (folder, template) in DATASETS.items():
        for sid in SUBJECT_IDS[group]:
            if (group, cond, sid) in NO_RECORDING:
                continue
            path = os.path.join(base_dir, folder, str(sid), template.format(id=sid))
            if not os.path.isfile(path):
                print(f"  [MISSING] {path}")
                continue
            print(f"  {group} {cond} {sid}")
            try:
                rows += emg_rows(path, group, cond, sid)
            except Exception as e:  # keep going; report the file
                print(f"  [ERROR] {path}: {e}")
    df = pd.DataFrame(rows)
    out = os.path.join(out_dir, OUT_FILE)
    try:
        df.to_csv(out, index=False)
    except PermissionError:
        out = out.replace(".csv", "_new.csv")
        df.to_csv(out, index=False)
        print(f"[WARN] file open in Excel -> saved as {out}")
    print(f"\n[DONE] {len(df)} channels saved to {out}")
    tmp = df[df.Channel.isin(["FT7", "T7", "FT8", "T8"])]
    print("\nTemporal channels, median per group x condition:")
    print(tmp.groupby(["Condition", "Group"])[["EMG_HF", "EMG_HF_excess", "EMG_burst"]]
          .median().round(3))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dir", default=BASE_DIR,
                    help="folder that contains eeg_close_CI, eeg_close_eye, ...")
    main(ap.parse_args().base_dir)
