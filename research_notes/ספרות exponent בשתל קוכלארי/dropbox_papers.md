# Dropbox papers (/OlaEEG/eeg resting articlaes/): aperiodic exponent, notes for the discussion

Source: full text of six PDFs, read-only from Dropbox (2026-12-16).
Our finding, for reference: resting EEG in children aged 6-12, bilateral CI vs NH, FOOOF fixed mode 1-40 Hz. CI had a higher (steeper) exponent over temporal electrodes only (Δ≈0.18). The exponent did not correlate with speech-in-noise.

Only 3 of the 6 papers measure the aperiodic exponent in humans (Dakwar-Kawar 2024, Dakwar-Kawar 2023, Woods 2024). Kim 2022 measures it in rat LFP. Yong 2022 (fMRI) and Paul 2021 (alpha only) do not measure it at all.

---

## 1. Dakwar-Kawar, Mentch-Lifshits et al. (2024), the most relevant paper

**Citation:** Dakwar-Kawar O, Mentch-Lifshits T, Hochman S, Mairon N, Cohen R, Balasubramani P, Mishra J, Jordan J, Cohen Kadosh R, Berger I, Nahum M. (2024). Aperiodic and periodic components of oscillatory brain activity in relation to cognition and symptoms in pediatric ADHD. *Cerebral Cortex*, 34(6), bhae236. https://doi.org/10.1093/cercor/bhae236

- **Population:** 66 children aged 6-12. 33 had ADHD (drug-naive, 29 boys, mean age 9.61±1.73). 33 were age-matched controls (24 boys, 9.42±1.6). Israel (Hebrew University).
- **Rest or task:** resting state, **eyes open**, 5 min. g.Nautilus, 32 channels (10-20), average reference, FIR filter 0.1-30 Hz, 4-s epochs.
- **FOOOF:** fitted range **1-40 Hz** (Fig. 2 caption: "across the entire frequency range (1 to 40Hz)"). The main text does not report the aperiodic mode or the peak settings. Fit at Fz was good (mean R²=0.98). Fit at Cz was poor (R² range 0.74-0.99), so Cz results went to the supplement. FOOOF could not detect theta peaks in most children.
- **Electrodes:** single electrode **Fz** (midline frontal) for the exponent. FFT measures used Fz, Cz and the F3/Fz/F4 cluster. **No temporal electrodes were analysed.**
- **Exponent group difference:** **higher exponent in ADHD** than in controls. Group (HC) β=−0.481 (SE 0.241), t(64)=−2.0, p=0.0497. With age as a covariate: group β=−0.51, p=0.033.
- **Exponent and age:** age β=−0.26 (SE 0.118), t(63)=−2.21, p=0.031. Older children had lower exponents in both groups. An additive model with no group×age interaction was preferred.
- **Offset:** not reported.
- **Correlations with behaviour:** across the **whole sample** (FDR-corrected), the exponent correlated negatively with processing speed (MOXO-CPT timing): **r=−0.41, p=0.017**. A lower exponent went with faster processing. The exponent did not correlate with ADHD symptoms. Theta (FFT) correlated with symptoms in the ADHD group only (r=−0.544). The exponent also correlated with FFT beta (r=−0.341, p=0.03) and, marginally, with FOOOF beta (r=−0.328, p=0.06).
- **Authors' interpretation:** a higher exponent means lower E/I (more inhibition). They cite Gao 2017 and the caveat from van Bueren 2023 that the link "is not direct and may be reversed". They frame it developmentally: infants and young children with ADHD have steeper slopes, while adolescents have flatter ones. They also cite the "neural noise" hypothesis.
- **Quotes:**
  - "we found a higher aperiodic exponent, which has been suggested to reflect lower neuronal excitation-inhibition, in the attention-deficit/hyperactivity disorder group."
  - "This study confirms age-related changes in the aperiodic exponent and the association to processing speed in children, regardless of ADHD symptoms."
  - "a recent finding suggests that this link is not direct and may be reversed, showing that an increased aperiodic exponent was associated with higher glutamate/GABA measured with magnetic resonance spectroscopy (i.e. lower E/I)"

**How it relates to our finding: it agrees on direction, with methodological differences.** This is the closest methodological match to our study: same age range (6-12), same 1-40 Hz fit range, resting state, a clinical group against matched controls. The clinical group again shows a *higher* exponent. The sizes cannot be compared directly: they report a standardized β≈0.5 on log-normalized values, while our Δ≈0.18 is in raw exponent units. Their exponent fell with age, so a higher exponent in CI children can be framed as a **less mature, younger-looking aperiodic profile**. That argues for age as a covariate and for discussing duration of auditory deprivation. The **topography differs**: they looked only at Fz, while our effect is temporal-only. A temporal, modality-specific effect could be argued to be more specific to auditory deprivation than a frontal-midline effect. They also differ from us on behaviour: they found a whole-sample exponent-behaviour correlation (processing speed, r=−0.41), while our exponent did not correlate with speech-in-noise. One could argue that the exponent tracks general processing efficiency or maturation rather than a specific auditory skill, or that the effect is too small to show up with our n. Note also that they used **eyes open**; check whether our recording condition matches.

---

## 2. Dakwar-Kawar et al. (2023), an RCT (exponent as a modifiable marker)

**Citation:** Dakwar-Kawar O, Mairon N, Hochman S, Berger I, Cohen Kadosh R, Nahum M. (2023). Transcranial random noise stimulation combined with cognitive training for treating ADHD: a randomized, sham-controlled clinical trial. *Translational Psychiatry*, 13, 271. https://doi.org/10.1038/s41398-023-02547-7

- **Population:** 23 unmedicated children with ADHD aged 6-12. 11 received tRNS plus cognitive training (CT); 12 received sham plus CT. Stimulation was over right IFG and left DLPFC, 10 sessions over 2 weeks. Assessments at baseline (t0), after treatment (t1) and at 3-week follow-up (t2). There was no typically developing group.
- **Rest or task:** resting state, **eyes open**, 5 min, g.Nautilus 32 channels (same lab and system as paper 1).
- **FOOOF:** the main text does not give the fit range or mode (FFT "total power (1–40 Hz)" is mentioned; full details are in Supplementary Material 1). Alpha and theta peaks were not detected in most children.
- **Electrodes:** F3 and F8 (stimulation sites) and **Fz**. The exponent was analysed at Fz.
- **Exponent result:** a **lower exponent after active tRNS than after sham**. β=−0.11 (SE 0.06), t(20)=−1.99. One-sided p=0.03; the authors state it is **p=0.06 two-sided**, i.e. a trend. No time effect: the change held at follow-up. Offset not reported.
- **Correlations:** the change from t0 to t2 in frontal beta bandwidth correlated with the change in exponent, **r=0.503, p=0.013, whole sample**. No exponent-symptom or exponent-cognition correlation was reported. Executive functions and processing speed did not change.
- **Authors' interpretation:** lower exponent = higher E/I. tRNS is excitatory and increases E/I. The exponent is linked to neuroplasticity, GABA and glutamate. They cite the developmental reversal: in infancy, a larger exponent goes with family risk for ADHD, while in adolescence ADHD goes with a smaller exponent.
- **Quotes:**
  - "A lower aperiodic exponent, which reflects a higher cortical excitation/inhibition (E/I) balance and has been related to cognitive improvement, was seen in the experimental compared to control group."
  - "we recognize that our results are based on a relatively modest sample size and a directional hypothesis in the case of the aperiodic exponent."

**How it relates to our finding: indirect support for interpretation.** This paper shows that in children aged 6-12 (same age, same EO protocol), the resting exponent is **modifiable by input or stimulation** and moves toward lower values (more excitation) after excitatory stimulation. It supports framing our higher temporal exponent in CI as a state that depends on experience and plasticity, possibly reflecting reduced or altered auditory drive to temporal cortex, rather than a fixed trait. The effect is weak (two-sided p=0.06), so cite it cautiously. Like us, they found no exponent-behaviour link.

---

## 3. Yong et al. (2022), age-related hearing loss (fMRI, no exponent)

**Citation:** Yong W, Song J, Xing C, Xu J-J, Xue Y, Yin X, Wu Y, Chen Y-C. (2022). Disrupted topological organization of resting-state functional brain networks in age-related hearing loss. *Frontiers in Aging Neuroscience*, 14, 907070. https://doi.org/10.3389/fnagi.2022.907070

- **Population:** 46 adults with age-related hearing loss (ARHL; PTA >25 dB HL, age ≥50, mean 62.7) and 45 matched controls (mean 61.3). Nanjing, China.
- **Rest or task:** **resting-state fMRI** (3T), **eyes closed**, 8 min. **Not EEG. No aperiodic or FOOOF analysis.**
- **Regions:** graph theory over 90 AAL regions, in six modules (frontal, prefrontal, subcortical, temporal, occipital, parietal).
- **Results:** ARHL had higher local efficiency (p=0.013) and higher clustering coefficient (p=0.019). Degree centrality and nodal efficiency were lower in left inferior occipital gyrus. Occipital intra-module and parieto-occipital inter-module interactions were reduced. Spearman correlations were run between network measures only. ARHL was worse only on TMT-B (p=0.044). Network measures were not correlated with hearing or behaviour.
- **Authors' interpretation:** cross-modal reorganization or compensation, and a shift toward a more regular network. The introduction cites MRS evidence of **reduced GABA in auditory cortex in ARHL**, related to speech-in-noise (Gao 2015; Dobri & Ross 2021).
- **Quotes:**
  - "Recent studies using magnetic resonance spectroscopy (MRS) have shown decreased neurotransmitters such as gamma-aminobutyric acid (GABA) in ARHL related to age and speech in noise, indicating that the reduction of neurotransmitters in the auditory system is related to functional impairment"
  - "The cross-modal plasticity is an internal ability of the brain, which represents a compensation mechanism when a specific sensory pattern is deprived"

**How it relates to our finding: background only, and potentially in tension.** It gives no exponent data and covers a different modality, age group and type of hearing loss (older adults, mild-moderate, unaided). It is useful in two ways. (a) It shows that hearing loss reorganizes resting-state networks beyond auditory cortex. (b) Its GABA citation, read through the simple Gao model (less GABA → more E/I → *flatter* exponent), would predict a *lower* exponent in hearing loss, which is opposite to our *higher* temporal exponent in CI children. That tension is worth stating, together with the reasons it may not apply: developmental vs age-related loss, bilateral CI restoring input, and the caveat that the exponent-E/I mapping may be reversed (see papers 1 and 6). Do not cite it as evidence about the exponent.

---

## 4. Woods, Silcox & Payne (2024): listening effort and the aperiodic component (task, NH adults)

**Citation:** Woods SJ, Silcox JW, Payne BR. (2024). Evaluating aperiodic and periodic neural activity as markers of listening effort in speech perception. *Auditory Perception & Cognition* (published online 2 Sep 2024). https://doi.org/10.1080/25742442.2024.2395217. The PDF shows no volume or pages; it is online-first.

- **Population:** 44 young adults with normal hearing were recruited (mean age 20.6, range 18-34). After exclusions about 35 were analysed (df=34). This is a secondary analysis of Silcox & Payne (2021).
- **Rest or task:** **task**, not rest. Sentence listening in quiet vs speech-shaped noise at −3 dB SNR (high intelligibility). The 1000 ms before the sentence-final word was analysed. Eyes open (implied).
- **FOOOF/specparam v1.1.0:** range **1-40 Hz**, aperiodic mode **fixed**, peak width limits [0.5, 12], max 4 peaks, min peak height 0, peak threshold 2.0. **Same mode and range as ours; check our peak settings against these.** 32-channel actiCap, linked-mastoid reference.
- **Electrodes:** alpha ROI Pz, P3, P4, O1, Oz, O2. Mass-univariate analysis over all 32 channels with FDR correction.
- **Exponent and offset (noise vs quiet, within subject):** noise made the spectrum **flatter**: a **lower exponent and a lower offset**, mostly over prefrontal channels. Effects surviving FDR: Fp1 offset t(34)=3.18, q=.049; **F7** offset t(34)=3.75, q=.021; **F7 exponent t(34)=3.69, q=.025**. In the parietal ROI: exponent t(34)=1.79, p=.082 (trend toward lower in noise); offset p=.32.
- **Alpha:** band-power alpha did not differ between noise and quiet (p=.098, d=.29). Specparam (aperiodic-corrected) alpha increased in noise (p=.023, d=.40).
- **Correlations with behaviour:** none computed (no individual-difference analysis).
- **Authors' interpretation:** flattening reflects either more "neural noise" (Voytek 2015) or a transient shift toward **excitation** (E/I) in prefrontal circuits under acoustic challenge. Aperiodic changes can confound band-power alpha.
- **Quotes:**
  - "a noise-induced flattening of the broadband neural spectra that was dominant over prefrontal electrodes but present across the scalp – and a noise-induced increase in parietal alpha activity."
  - "accounting for the broadband aperiodic activity was necessary for a reliable measurement of noise-effects on alpha oscillations."
  - "Future work should examine the difference in aperiodic EEG components for both older adults and those with hearing impairments."

**How it relates to our finding: same method, different construct.** It uses the same specparam settings as ours (fixed, 1-40 Hz), which helps justify our method. It shows the exponent is **state-sensitive to listening demands**: acute effort *lowers* it. Our finding is a *trait* resting difference in the opposite direction (CI higher). The two do not conflict. One could argue that resting steepness in CI children reflects a lower baseline E/I in under-stimulated temporal cortex, while task demands transiently flatten the spectrum. Their only lateral significant site, **F7, is fronto-temporal**, which is loosely relevant to our temporal locus. They explicitly call for aperiodic studies in hearing-impaired listeners, which is our gap statement. They report no behaviour correlation, so they cannot speak to our null SiN correlation.

---

## 5. Paul, Chen, Le, Lin & Dimitrijevic (2021): alpha in CI users during speech-in-noise (no exponent)

**Citation:** Paul BT, Chen J, Le T, Lin V, Dimitrijevic A. (2021). Cortical alpha oscillations in cochlear implant users reflect subjective listening effort during speech-in-noise perception. *PLoS ONE*, 16(7), e0254162. https://doi.org/10.1371/journal.pone.0254162

- **Population:** 16 adult CI users aged 23-75 (mean 59.2±14.2; 7 male, 9 female). All used MED-EL devices; 13 unilateral and 3 bilateral (only the first CI was used). CI experience 1 yr 2 mo to 8 yr 1 mo. Mostly post-lingual or progressive loss. There was no NH control group.
- **Rest or task:** **task**: digit triplets in four-talker babble at individually titrated SNRs, with a 1-10 effort rating after each trial. EEG was 64-channel equidistant, sampled at 2000 Hz. CI artifact was removed with SOBI ICA (0-2 components).
- **Spectral method:** multitaper time-frequency 2-30 Hz. Alpha (8-12 Hz) in the 3-6 s window, expressed as **dB change from the pre-stimulus baseline**. **No FOOOF and no aperiodic analysis.**
- **Electrodes:** 7 parietal sensors, plus a source estimate of left IFG (LCMV beamformer).
- **Results:** parietal alpha showed an **inverted-U (quadratic) relation to single-trial effort**: standardized β=−0.073, SE 0.0265, F=7.66, p=0.006. No linear effect. Left IFG alpha showed no significant effect (linear p=0.19). Behaviourally, CNC word score correlated with task performance (rho=0.73, p=0.009 FDR). Average effort and performance were not correlated (ps>0.19).
- **Authors' interpretation:** alpha reflects inhibitory or attentional allocation. The inverted U reflects cognitive overload or a shift between target enhancement and distractor suppression. Nothing about E/I in the aperiodic sense.
- **Quotes:**
  - "The parietal relationship was not linear but quadratic, with alpha power comparatively lower when effort ratings were at the top and bottom of the effort scale, and higher when effort ratings were in the middle of the scale."
  - "Relatively increased alpha power in these tasks is hypothesized to arise from the synchronization of inhibitory circuits that suppress neural activity in task-irrelevant brain areas"

**How it relates to our finding: methodological contrast, no direct comparison.** It is a CI study but used adults, a task paradigm and baseline-normalized alpha. Read together with Woods 2024, it supports our point that traditional alpha measures in CI/speech-in-noise research **do not separate aperiodic activity**, so earlier "alpha" effects may partly reflect broadband shifts. Its finding that neural measures relate to effort **non-linearly**, and its lack of linear relationships, gives a possible reason why our linear exponent-SiN correlation was null. Its SOBI approach to CI artifact is relevant to our preprocessing. CI artifact is mainly locked to sound stimulation, so it is smaller at rest, but it is still worth mentioning, especially since our effect sits over temporal sites near the implant.

---

## 6. Kim, Lee et al. (2022): aperiodic exponent in Parkinsonian rats (STN LFP)

**Citation:** Kim J, Lee J, Kim E, Choi JH, Rah J-C, Choi J-W. (2022). Dopamine depletion can be predicted by the aperiodic component of subthalamic local field potentials. *Neurobiology of Disease*, 168, 105692. https://doi.org/10.1016/j.nbd.2022.105692

- **Population:** 7-8-week-old male Sprague-Dawley rats: 13 controls and 22 with unilateral 6-OHDA lesions (hemi-parkinsonian). A subset of 8 lesioned rats received acute L-DOPA. **Animal study.**
- **Rest or task:** anesthetized (isoflurane), 5-min spontaneous LFP from the **left subthalamic nucleus** (16-channel probe; one dorsal-STN channel used).
- **FOOOF:** range **1-50 Hz**, mode **fixed** (knee mode tested and rejected because MAE was worse: 0.060 vs 0.066). Max 6 peaks, lower peak-width limit 1 Hz, other settings default.
- **Exponent and offset:** **both lower (flatter, lower offset) after dopamine depletion.** Exponent 2.242±0.077 (control) vs 1.968±0.066 (6-OHDA), t33=2.623, p<0.01. Offset 3.792±0.125 vs 3.235±0.117, p<0.001. L-DOPA **restored the offset** (2.923→3.326, p<0.05). The exponent showed a non-significant rise (1.771→1.883, p=0.189).
- **Correlations:** offset-exponent rp=0.859. Beta-exponent rs=−0.439 and beta-offset rs=−0.440 (p<0.01, across all animals). The aperiodic parameters correlated **positively** with the behavioural (motor) score (Supp. Fig. 3E-F; values not given in the main text). In SVM classification, offset alone gave AUC 0.814 and beta plus offset gave the best AUC, 0.841.
- **Authors' interpretation:** synaptic and E/I changes. Cortical AMPA input to STN goes down and GPe→STN GABA-A input goes up. "If the number of synaptic contacts by GABAA receptors is greater than the decrease in glutamatergic synapses, the aperiodic exponent of the PSD will decrease". Fast transmission makes the PSD flatter. A lower offset reflects more synchronous, beta-band firing.
- **Quotes:**
  - "We found that a set of aperiodic parameters, aperiodic offset and exponent, were significantly decreased by the nigrostriatal lesion."
  - "ionotropic synaptic transmissions via GABAA or AMPA receptors with a fast time constant contribute less to the power at lower frequencies than relatively slow ionotropic transmissions through metabotropic transmissions such as the GABAB receptor with a slow time constant (Buzsaki et al., 2012). If true, the net increase in fast transmission will lead to flatter PSDs."

**How it relates to our finding: a mechanistic caveat, not a direct comparison.** A rodent subcortical LFP under anesthesia cannot be compared with scalp EEG in children. Its value for our discussion is that **loss of an input system (dopamine) produced a flatter exponent**, and the authors explain it by *increased* fast GABA-A inhibition. That runs against the simple rule "steeper = more inhibition". Use it to argue that the exponent's direction depends on synaptic time constants and circuit-specific mechanisms, so our steeper temporal exponent in CI should be interpreted cautiously as "altered E/I or synaptic dynamics" rather than definitively as "more inhibition". It also shows that the exponent and offset move together (r=0.86), which argues for **reporting the offset alongside the exponent** in our results. Finally, it shows that aperiodic and periodic beta carry complementary information (Dakwar-Kawar 2024 cites it for this).

---

## Summary for the discussion

| Paper | Measure | Group/condition effect on exponent | Region | Behaviour link |
|---|---|---|---|---|
| Dakwar-Kawar 2024 | rest EO EEG, FOOOF 1-40 Hz, children 6-12 | **ADHD > TD (steeper)**; exponent falls with age | Fz | whole-sample r=−0.41 with processing speed |
| Dakwar-Kawar 2023 | rest EO EEG, children 6-12 RCT | tRNS **lowers** exponent (two-sided p=.06) | Fz | none with symptoms; r=.50 with beta bandwidth change |
| Woods 2024 | task EEG, specparam fixed 1-40 Hz, NH adults | noise **lowers** exponent and offset (flatter) | prefrontal, F7 | not tested |
| Kim 2022 | rat STN LFP, FOOOF fixed 1-50 Hz | DA depletion **lowers** exponent and offset | STN | positive with motor score |
| Paul 2021 | task EEG alpha (dB), adult CI | no exponent | parietal / L-IFG | inverted-U alpha vs effort |
| Yong 2022 | rest fMRI, ARHL | no exponent | networks | none |

Main points:

1. **Direction.** Our higher exponent in a clinical paediatric group, against controls, at rest, fitted over 1-40 Hz, matches Dakwar-Kawar 2024 (ADHD). Their exponent decreased with age, which supports a "delayed maturation" framing: CI children look like younger NH children.
2. **Specificity.** Our effect is temporal-only, and prior paediatric work examined only Fz. A regional effect over auditory cortex is plausibly specific to deprivation and reafferentation.
3. **Mechanism.** "Higher exponent = more inhibition / lower E/I" is the standard reading (Gao 2017). Dakwar-Kawar 2024 (citing van Bueren 2023) and Kim 2022 both show the mapping can reverse, so the wording should stay cautious.
4. **No correlation with speech-in-noise.** Dakwar-Kawar 2023 also found no exponent-symptom link. The exponent is state-sensitive to listening effort (Woods 2024), and neural-effort relations can be non-linear (Paul 2021). Where an exponent-behaviour link exists, it concerns general processing speed (Dakwar-Kawar 2024) rather than a specific auditory skill.
5. **Methods support.** Woods 2024 (and Kim 2022) used the fixed mode. Woods 2024 used exactly 1-40 Hz in fixed mode (peak settings listed above for comparison).
