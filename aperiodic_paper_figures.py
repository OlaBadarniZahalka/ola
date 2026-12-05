r"""
aperiodic_paper_figures.py
Paper figures built from the channel-level FOOOF output:

  Fig1B_group_aperiodic_fits.png
      Group-average aperiodic component (log10 power = offset - exponent * log10 f),
      1-25 Hz, mean +/- 95% CI across children, eyes closed / eyes open.
  Fig2B_topography_exponent.png
      Exponent per electrode: NH mean, CI mean, and the age-adjusted CI - NH
      difference (OLS per electrode: Exponent ~ Group + Age, child level,
      averaged over conditions). Descriptive map, no per-electrode inference.

Same sample as the main LMM: without CI_9, only children with both conditions,
QC-passed channels, no statistical outlier removal.

Usage:
  python aperiodic_paper_figures.py --base-dir "C:\Users\A\Dropbox\OlaEEG\eeganalysis"
Needs ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv and ages_per_subject.csv in base dir.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import mne
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

COL = {"NH": "#257de0", "CI": "#f47230"}
EXCLUDE = ["CI_9"]
ROI_CH = ["F3", "Fz", "F4", "FC3", "FCz", "FC4", "Cz", "FT7", "T7", "FT8", "T8",
          "CP3", "CPz", "CP4", "Pz", "O1", "Oz", "O2"]
COND_LAB = {"closed": "Eyes closed", "open": "Eyes open"}

plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#888888", "axes.labelcolor": "#222222",
                     "xtick.color": "#555555", "ytick.color": "#555555"})


def load(base):
    d = pd.read_csv(os.path.join(base, "ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv"))
    d = d[d["QC_ok"] == True].copy()
    d["Channel"] = d["Channel"].replace({"PZ": "Pz"})
    d["Subject_ID"] = d["Group"] + "_" + d["Subject"].astype(str)
    d = d[~d["Subject_ID"].isin(EXCLUDE)]
    both = d.groupby("Subject_ID")["Condition"].nunique()
    d = d[d["Subject_ID"].isin(both[both == 2].index)]
    ages = pd.read_csv(os.path.join(base, "ages_per_subject.csv"))[["Subject_ID", "Age_years"]]
    return d.merge(ages, on="Subject_ID", how="left")


def fig_fits(d, out):
    f = np.linspace(1, 25, 200)
    lf = np.log10(f)
    roi = d[d["Channel"].isin(ROI_CH)]
    ch = roi.groupby(["Group", "Subject_ID", "Condition"])[["Offset", "Exponent"]].mean().reset_index()
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.6), sharey=True)
    for ax, cond in zip(axes, ["closed", "open"]):
        for g in ["NH", "CI"]:
            x = ch[(ch.Group == g) & (ch.Condition == cond)]
            curves = -x["Exponent"].values[:, None] * lf[None, :]       # aligned at 1 Hz (offset removed)
            m = curves.mean(0)
            ci = stats.t.ppf(0.975, len(x) - 1) * curves.std(0, ddof=1) / np.sqrt(len(x))
            ax.fill_between(f, m - ci, m + ci, color=COL[g], alpha=0.15, linewidth=0)
            ax.plot(f, m, color=COL[g], linewidth=2,
                    label=f"{g}  (exponent {x['Exponent'].mean():.2f})")
        ax.legend(frameon=False, loc="lower left", fontsize=10)
        ax.set_xscale("log")
        ax.set_xticks([1, 2, 5, 10, 20])
        ax.set_xticklabels(["1", "2", "5", "10", "20"])
        ax.set_xlim(1, 25)
        ax.set_title(COND_LAB[cond], fontweight="bold")
        ax.set_xlabel("Frequency (Hz, log scale)")
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    axes[0].set_ylabel("Aperiodic power relative to 1 Hz (log10)")
    n = ch.groupby("Group")["Subject_ID"].nunique()
    fig.suptitle("Aperiodic component by group (mean \u00b1 95% CI across children)",
                 fontweight="bold", x=0.02, ha="left")
    fig.text(0.02, 0.905, f"Mean of the 18 ROI electrodes | CI n = {n['CI']}, NH n = {n['NH']} | "
             "aligned at 1 Hz to show the slope (lower at high frequencies = steeper)", color="#555555", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    fig.savefig(os.path.join(out, "Fig1B_group_aperiodic_fits.png"), dpi=300, facecolor="white")
    plt.close(fig)


def fig_topo(d, out):
    ch = d.groupby(["Group", "Subject_ID", "Channel"]).agg(
        Exponent=("Exponent", "mean"), Age=("Age_years", "first")).reset_index()
    chans = sorted(ch["Channel"].unique())
    nh = ch[ch.Group == "NH"].groupby("Channel")["Exponent"].mean().reindex(chans)
    ci = ch[ch.Group == "CI"].groupby("Channel")["Exponent"].mean().reindex(chans)
    diff = []
    for c in chans:
        x = ch[(ch.Channel == c) & ch.Age.notna()].copy()
        x["CI"] = (x.Group == "CI").astype(int)
        diff.append(smf.ols("Exponent ~ CI + Age", data=x).fit().params["CI"])
    diff = np.array(diff)

    info = mne.create_info(chans, sfreq=250, ch_types="eeg")
    info.set_montage(mne.channels.make_standard_montage("standard_1020"), match_case=False)

    seq = LinearSegmentedColormap.from_list("seq", ["#e8f1fc", "#84b9f3", "#2370cd", "#0e3d7e"])
    div = LinearSegmentedColormap.from_list("div", [COL["NH"], "#ececec", COL["CI"]])
    lo, hi = np.nanmin([nh.min(), ci.min()]), np.nanmax([nh.max(), ci.max()])
    lim = np.nanmax(np.abs(diff))

    fig, axes = plt.subplots(1, 3, figsize=(11, 4.2))
    panels = [(nh.values, "NH", seq, (lo, hi)), (ci.values, "CI", seq, (lo, hi)),
              (diff, "CI \u2212 NH (age-adjusted)", div, (-lim, lim))]
    for ax, (vals, title, cmap, vlim) in zip(axes, panels):
        im, _ = mne.viz.plot_topomap(vals, info, axes=ax, cmap=cmap, vlim=vlim, show=False,
                                     contours=0, sensors=True, extrapolate="local")
        ax.set_title(title, fontweight="bold")
        cb = fig.colorbar(im, ax=ax, shrink=0.7, orientation="horizontal", pad=0.05)
        cb.ax.tick_params(labelsize=9)
        cb.set_label("\u0394 exponent (CI \u2212 NH)" if "\u2212" in title else "Exponent", fontsize=9)
    fig.suptitle("Aperiodic exponent across the scalp (mean of eyes closed and open)",
                 fontweight="bold", x=0.02, ha="left")
    fig.text(0.02, 0.9, f"Orange = steeper in CI. Range of CI \u2212 NH: {diff.min():+.3f} to {diff.max():+.3f}; "
             f"positive at {np.sum(diff > 0)}/{len(diff)} electrodes. Descriptive map.",
             color="#555555", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    fig.savefig(os.path.join(out, "Fig2B_topography_exponent.png"), dpi=300, facecolor="white")
    plt.close(fig)
    pd.DataFrame({"Channel": chans, "NH_mean": nh.values, "CI_mean": ci.values,
                  "CI_minus_NH_age_adj": diff}).to_csv(os.path.join(out, "topography_values.csv"), index=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dir", default=r"C:\Users\A\Dropbox\OlaEEG\eeganalysis")
    a = ap.parse_args()
    out = os.path.join(a.base_dir, "paper_figures")
    os.makedirs(out, exist_ok=True)
    data = load(a.base_dir)
    fig_fits(data, out)
    fig_topo(data, out)
    print("[DONE] Figures saved in:", out)
