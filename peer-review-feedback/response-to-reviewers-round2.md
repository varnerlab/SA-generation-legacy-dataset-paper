# Response to Reviewers, Round 2

**Manuscript:** Validated Synthetic Patient Generation for Small Longitudinal Cohorts: Coagulation Dynamics Across Pregnancy\
**Journal:** npj Systems Biology and Applications\
**Decision:** Minor revision\
**Date:** 23 December 2026

---

## Changes in this revision

We thank the reviewers for their comments. We quote each comment below and identify where we revised the manuscript. Green text in the marked manuscript shows changes made in this round. The supplement is unmarked. The new bandwidth and positivity analyses appear in Supplementary Tables 17 and 18.

**Which patients entered the comparisons.** During our final checks, we found that some comparisons used all 90 available visits from 35 patients, although the text described the 23 patients with complete records. We repeated the longitudinal comparisons using only the 69 visits of those 23 patients. The synthetic profiles and overall median relative error (1.24%) were unchanged. We updated Table 2, Figures 1, 2 and 5, Supplementary Table 10 and Supplementary Figures 3, 4 and 8. We corrected assay units in Figures 2 and 5 and clarified that shading in Figure 2 shows standard deviations.

The subgroup means retained their order for seven of eight assays. With the corrected reference, 21 of 24 assay–subgroup pairs met the descriptive 90% threshold, compared with 20 previously. We now specify that the subsampling unit was a visit and that visits from one patient were related. We retained all 90 visits for the single-visit deep generative models and for the reference means and standard deviations in the biological screen. We removed the longitudinal reference rows from Supplementary Table 6 because the two analyses used different samples and units.

**Gaussian baseline.** We previously described the multivariate normal baseline as using Ledoit–Wolf shrinkage. It used the sample covariance with $10^{-6}$ added to each diagonal element. The Gaussian baseline reproduced the observed correlations more closely than stochastic attention did (Frobenius distances of $20.7$ and $38.7$, respectively). The median relative errors of the means were $1.42\%$ and $1.24\%$, respectively. We corrected the text, Figure 3 legend and Supplementary Figure 2.

**Mechanistic calibration.** We distinguished the fixed constants used for the consistency check from the two separate fits for the downstream comparison. Visits 2 and 3 were excluded from those fits but informed generation. We now describe the comparison as an evaluation at later visits of the same patients. We corrected the optimization details and the summary of rank correlations in the Results, Methods, Figure 7, Supplementary Tables 4 and 12 and Supplementary Figures 6 and 7.

We clarified the calibration comparison in the abstract, corrected the Data Availability statement and updated citations and reference details. We clarified the units of analysis in Supplementary Tables 1 and 9 and corrected the ranges for the principal component and sampler comparisons.

# Reviewer 1

> The reviewer thanks the authors for the effort in making the revisions. The authors have answered all my questions and the manuscript is now suitable for publication.

We thank Reviewer 1 for helping us clarify the method, privacy analysis and robustness tests.

# Reviewer 3

### R3.1. Gaussian mixtures and kernel-density estimation

> The revised results show that simpler approaches, particularly the Gaussian mixture and copula models, achieve comparable or better performance on several metrics. The authors should clarify the specific methodological advantage of stochastic attention, particularly given its exact representation as a finite Gaussian mixture. The relationship between stochastic attention and conventional Gaussian kernel-density estimation deserves further discussion.

*We agree that the fitted Gaussian mixture and copula matched or exceeded stochastic attention on several measures.* The practical advantage here was that we could change the probability of sampling a clinical subgroup without refitting a model. Each stored profile defined a component center. For unit-normalized profiles, the multiplicity weights set the component probabilities and the inverse temperature set the common variance. The fitted two-component model estimated two means, two diagonal covariance matrices and the mixture weights. Neither approach added information about the three patients with polycystic ovary syndrome.

With equal weights, the distribution is exactly a Gaussian kernel-density estimate on the unit-normalized profiles, with kernel width $h=\beta^{-1/2}$. Unequal weights give a weighted kernel-density estimate. We sampled the magnitude separately. The kernel-density baseline in our earlier comparison used the unnormalized principal component coordinates and their full empirical covariance.

To isolate the choice of width, we applied three bandwidth rules to the same normalized profiles. The entropy transition gave $h=0.58$, compared with $0.29$ for leave-one-out likelihood, $0.21$ for Scott's rule and $0.19$ for Silverman's rule. The narrower kernels reduced median novelty from $0.50$ to $0.21$–$0.34$ and reduced cross-visit correlation error from $0.60$ to $0.43$–$0.50$. Median relative error of the means rose from $1.7\%$ to $2.1$–$2.2\%$. Mechanistic overlap remained between $0.91$ and $0.92$. The entropy transition gave the lowest marginal error and the highest correlation error.

The energy formulation also let us add a penalty for negative hormone values. The resulting target was no longer a Gaussian mixture. We compared Langevin sampling with exact rejection sampling from this target in the analysis described under R3.3.

**Manuscript changes.** We revised the Methods on multiplicity weighting and baseline comparisons, the Marginal Plausibility results and the Discussion of generator choice. Supplementary Table 17 gives the bandwidth comparison.

### R3.2. Membership inference and sharing synthetic data

> The membership-inference analysis reports an AUC of approximately 0.97, indicating substantial privacy risk. The authors should clarify the implications for sharing synthetic patient data and distinguish exploratory computational applications from privacy-preserving release.

*The synthetic cohorts disclosed information about membership.* Across 40 splits, the mean area under the receiver operating characteristic curve was $0.97$ for Langevin sampling and $0.98$ for direct sampling. A person who already held a de-identified profile could often distinguish whether that profile had been stored. We did not test whether someone could identify a participant or reconstruct an unknown record.

The de-identified source records for this study are public. For restricted source data, we recommend applying the same sharing restrictions to the synthetic profiles. The method can support exploratory modeling but provides no formal privacy guarantee. We did not test differential privacy.

**Manuscript changes.** We revised the limitations paragraph of the Discussion and the Data Availability statement. Supplementary Tables 15 and 16 report the membership results.

### R3.3. Biological plausibility and positivity

> Only 54% of the generated profiles satisfy the biological plausibility criteria, and 24% satisfy both biological and strict mechanistic criteria. The authors should emphasize this limitation and discuss whether positivity-preserving transformations or constrained reconstruction are necessary for future applications.

*We agree that the 54% and 24% pass rates limit how these profiles can be used.* We now specify the scope of the screen, report the overlap between the two checks and compare two ways to prevent negative hormone values.

**Scope of the biological screen.** We checked 14 of 72 assays for negative values and 11 of those 14 for extreme values. All 46 profiles that failed had a negative estradiol or progesterone value. We also checked all 72 assays separately. Of the 100 synthetic profiles, 91 had at least one negative value, including 45 of the 54 that passed the biological screen and 19 of the 24 that passed both checks. A passing result therefore gives no assurance of positivity for the other assays.

**Overlap between checks.** The strict mechanistic check required all 15 predicted-to-recorded thrombin generation ratios to lie within the real 5th–95th percentile ranges for their respective features. This criterion excluded some real observations by construction. Eight of the 23 real patients and 41 of the 100 synthetic profiles passed. Among the 41 synthetic profiles, 17 failed the biological screen. Among the 54 that passed the biological screen, 30 failed the mechanistic check.

**Penalty for negative values.** We added a penalty to the energy for negative estradiol and progesterone values at each of the three visits. At the highest finite penalty, 4 to 6 profiles per 100 still had a negative hormone value, compared with about 50 without the penalty. The median relative error of the six hormone means rose from about 5% to 22–27%. A hard constraint removed all negative hormone values but raised this error to 30%. At each penalty strength, we compared Langevin and exact rejection sampling using 1,000 draws per sampler. None of the 24 comparisons detected a difference at the Bonferroni threshold of $0.0004$.

**Log transformation.** We also replaced estradiol and progesterone with their logarithms before standardization and principal component analysis, then exponentiated the decoded hormone values. For a matched comparison, we used direct sampling for both cohorts. Without transformation, 48 of 100 profiles passed the biological screen and 20 passed both checks. With the transform, all 100 passed the biological screen and 45 passed both. Median hormone error changed from 6.4% to 6.2%, overall median relative error from 1.68% to 1.41%, cross-visit correlation error from 0.60 to 0.58 and mechanistic overlap from 0.91 to 0.90.

We favor the log transform for applications that require positive hormone values. It guarantees positivity only for the transformed variables. Transforming all 72 assays gave a median relative error of 1.28% and mechanistic overlap of 0.88. The original synthetic cohort remains the basis of the main analysis.

**Manuscript changes.** The Methods now list the screened assays and define both checks. The Interpolation and Extrapolation results and the Discussion give the pass rates and limitations. Supplementary Tables 14 and 18 report the broader check and the positivity comparisons.
