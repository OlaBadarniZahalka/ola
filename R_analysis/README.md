# R_analysis – ניתוח ה-aperiodic (FOOOF) – NH מול CI

כל הקודים של R שבהם השתמשנו בניתוח הסופי. כל סקריפט עומד בפני עצמו.

## איך מריצים
1. מעתיקים את כל התיקייה `R_analysis` ל־`...\eeganalysis\MatlabCodes\R_analysis`.
2. בראש כל סקריפט יש `DATA_DIR` = `C:/Users/A/Dropbox/OlaEEG/eeganalysis/FOOOF_ADJeye_ICL`. משנים אותו אם התיקייה אחרת.
3. ב-RStudio פותחים את `run_all.R` ולוחצים **Source**: כל השלבים ירוצו לפי הסדר. אפשר גם להריץ כל סקריפט לבד (Source).
4. הפלטים (.txt, .png) נשמרים ב־`DATA_DIR`.

חבילות (מותקנות אוטומטית אם חסרות): lme4, lmerTest, emmeans, dplyr, readr, ggplot2, BayesFactor.

## קבצי קלט (ב-DATA_DIR)
| קובץ | נוצר על ידי |
|---|---|
| `APERIODIC_ALL_DATA_ROI*.csv` (גם "(1)" בשם עובד) | `build_analysis_files.py` |
| `APERIODIC_ALL_DATA_CHANNEL*.csv` | `build_analysis_files.py` |
| `ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv` | `extract_aperiodic_EEG.py` (התאמה 1–40 Hz) |
| `EMG_index_per_channel.csv` (לסעיף 7c, לא חובה) | `emg_index.py` |
| `..\FOOOF_ADJeye_ICL_1-30Hz\ALL_PATIENTS_APERIODIC_DATA_PAPER_ALIGNED.csv` | `extract_aperiodic_EEG_1-30Hz.py` |
| `IC_removal_per_recording.csv` (בתיקייה הזו) | מתוך `IC_removal_summary_ADJeye_ICL.xlsx` (`IC_removal_summary.m`) |

## הסקריפטים לפי הסדר
| # | סקריפט | מה עושה | פלט |
|---|---|---|---|
| – | `LMM_models.R` | רק מודלי ה-LMM של המאמר בגרסה קצרה (exponent, offset, אלקטרודה, פריודי, התנהגות). אותם מודלים כמו ב-01 | `LMM_models_output.txt` |
| 01 | `01_main_analysis.R` | המודל הראשי (Exponent/Offset ~ Group×Condition×ROI + Age), רמת אלקטרודה, מדדים פריודיים (theta/alpha/beta) ו-FDR, בדיקות EMG (7a–7c), permutation + bootstrap (סעיף 8). ~15 דקות | `main_analysis_output_without_CI_9_no_outliers_SD2.5.txt` |
| 02 | `02_behaviour_analysis.R` | קשר exponent–התנהגות (MELE, DigitSpan) בתוך קבוצה ובכל המדגם | `behaviour_analysis_output*.txt` |
| 03 | `03_midline_analysis.R` | מודל על Fz/Cz/Pz/Oz | `midline_analysis_output*.txt` |
| 04 | `04_scatter_plot_MELE.R` | גרף: exponent טמפורלי מול MELE, קו רגרסיה אחד | `scatter_exponent_MELE.png` |
| 05 | `05_bayes_factors.R` | Bayes factors להבדל בין הקבוצות ולקשרים התנהגותיים | `bayes_factors_output.txt` |
| 06 | `06_IC_removal_comparison.R` | מספר הרכיבים שהוסרו ושניות נתונים נקיים לפי קבוצה + בדיקה שהם לא מסבירים את האפקט | `IC_removal_comparison_output.txt` |
| 07 | `07_range_check_1-30Hz.R` | השוואת התאמת FOOOF 1–30 Hz מול 1–40 Hz (בדיקת EMG) | `range_check_output.txt` |
| 08 | `08_check_CI_noManualIC.R` | CI בלי הסרה ידנית של רכיבי שתל מול NH (דורש `python extract_aperiodic_EEG_CI_noManualIC.py`) | `CI_noManualIC_check_output.txt` |
| 09 | `09_QC_outliers_interpolation.R` | אינטרפולציה וסינון חריגים (robust z בפייתון, SD2.5 ב-R) לפי קבוצה + המודל הראשי בכל צירוף ובלי ערוצים מאונטרפלים (דורש `MADE_report_0145.csv` ב-MatlabCodes) | `QC_outliers_interpolation_output.txt` |

## הגדרות עיקריות (בראש 01)
- `EXCLUDE <- c("CI_9")` – ילד שהוצא מכל הניתוחים.
- `REMOVE_OUTLIERS <- "SD2.5"` – הכלל הראשי (אפשרויות לרגישות: SD3, SD2, MAD2.5, IQR1.5, none).
- `EXCLUDE_RECORDINGS`, `BOTH_CONDITIONS`, `RUN_LEAVE_ONE_OUT`, `RUN_RESAMPLING` – בדיקות רגישות.

## מה לא בשימוש
הקבצים הישנים בתיקייה הראשית (`aperiodic_LMM.R`, `aperiodic_behaviour.R`, `aperiodic_outliers.R`, `aperiodic_outlier_check.R`, `aperiodic_questionnaires.R`, `aperiodic_final_figures.R`) הם גרסאות קודמות ולא שימשו לתוצאות הסופיות.

## שלבי העיבוד שקדמו (MATLAB / Python)
`script1_importrawdata_filter_0145.m` → `script2_MADE_0145.m` → `script3_MADE_ICLabel_0145.m` → `script4_manual_IC_review.m` (CI בלבד) → `IC_removal_summary.m` → `extract_aperiodic_EEG.py` → `build_analysis_files.py` → (`emg_index.py`, `extract_aperiodic_EEG_1-30Hz.py`). פירוט במסמך הסיכום.
