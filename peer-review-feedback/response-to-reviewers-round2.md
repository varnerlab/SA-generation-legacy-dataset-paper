# Response to Reviewers, Round 2

**Manuscript:** Validated Synthetic Patient Generation for Small Longitudinal Cohorts: Coagulation Dynamics Across Pregnancy\
**Journal:** npj Systems Biology and Applications\
**Decision:** Minor revision\
**Date:** 9 December 2026

---

## Note on this document

Each reviewer comment is quoted, and our response and the manuscript locations that changed follow the quoted comment. Text added or changed in this round is green in the marked manuscript. Text added in the first round is now black.

All new supplementary material is in one new section of the Supplementary Information, "Supplementary Bandwidth and Plausibility Results" (pages 14--17). The new section contains the new results and Supplementary Tables 17 and 18. No other part of the supplement changed. The supplement is supplied without color.

We also corrected the Data Availability statement, which now says that the de-identified real patient data are in the public project repository.

While preparing this revision, we found an error in the description of the multivariate-normal baseline. The Methods said that the multivariate-normal baseline used Ledoit--Wolf shrinkage. The baseline used the sample covariance with $10^{-6}$ added to each diagonal element so that the covariance matrix could be sampled. The multivariate-normal samples reproduced the real correlation matrix more closely than stochastic attention did (Frobenius distance $20.7$ versus $38.7$, shown in the panel titles of Supplementary Figure 1). We corrected every passage in the Methods, Results, Discussion, and figure legends that said the baseline used Ledoit--Wolf shrinkage or that stochastic attention reproduced the real correlations more closely than the baseline did. No previously reported number changed.

We also corrected several citations in the Introduction, Methods, and Discussion, and corrected author names and issue numbers in the reference list.

---

# Reviewer 1

> The reviewer thanks the authors for the effort in making the revisions. The authors have answered all my questions and the manuscript is now suitable for publication.

We thank Reviewer 1 for the careful reading in both rounds. Reviewer 1's comments improved the privacy analysis, the robustness tests, and the description of the method.

---

# Reviewer 3

We thank Reviewer 3 for the careful reading and for the three remaining comments.

### R3.1: Advantage over a Gaussian mixture, and the relation to kernel-density estimation

> The revised results show that simpler approaches, particularly the Gaussian mixture and copula models, achieve comparable or better performance on several metrics. The authors should clarify the specific methodological advantage of stochastic attention, particularly given its exact representation as a finite Gaussian mixture. The relationship between stochastic attention and conventional Gaussian kernel-density estimation deserves further discussion.

*We agree that the fitted Gaussian mixture and the copula performed as well as or better than stochastic attention on several metrics. The manuscript does not claim that stochastic attention outperformed the Gaussian mixture or the copula.* Stochastic attention differs from the Gaussian mixture and the copula in how the distribution is built. The stored profiles define the stochastic-attention distribution directly, with no fitting step. Each stored profile is the center of one mixture component, and every component has the same isotropic variance. The inverse temperature $\beta$ is the only parameter of the stochastic-attention distribution, and we chose $\beta$ from the attention-entropy transition without held-out data. The fitted two-component mixture instead estimated two component means, two diagonal variance vectors, and the mixing weights from the $23$ profiles. The energy of stochastic attention can also take added terms, and the same Langevin sampler applies. We tested one added term, a positivity penalty. The last paragraph of our response to R3.1 and our response to R3.3 give the results.

The relation to kernel-density estimation is exact. With equal multiplicity weights, the stochastic-attention distribution is an isotropic Gaussian kernel-density estimate on the $23$ unit-normalized profiles, with kernel width $h=\beta^{-1/2}$. With unequal weights, the distribution is a weighted kernel-density estimate, which is the form we used for conditional generation. Stochastic attention differs from conventional kernel-density estimation in two ways. First, stochastic attention places the kernels on unit-normalized profiles and draws each profile's magnitude separately. Second, stochastic attention sets the kernel width from the entropy transition instead of a bandwidth rule.

To test the choice of kernel width, we asked whether the entropy transition chose the same kernel width as three standard bandwidth rules on the same profiles (new Supplement section, Supplementary Table 17). The entropy transition gave $h=0.58$. Leave-one-out likelihood gave $0.29$, Scott's rule gave $0.21$, and Silverman's rule gave $0.19$. The three rule-based widths corresponded to $\beta$ values $4.1$ to $9.0$ times $\beta^*$. Profiles drawn with the three rule-based widths stayed closer to the stored profiles. Median novelty fell from $0.50$ to $0.21$--$0.34$, and the median distance to the closest real record fell from $13.9$ to $9.9$--$11.9$. Cross-visit correlation error fell from $0.60$ to $0.43$--$0.50$, and median relative error rose from $1.7\%$ to $2.1$--$2.2\%$. Mechanistic overlap was $0.91$--$0.92$ for every width. Of the four widths, the entropy transition gave the widest kernel, the most novel profiles, and the lowest marginal error, but the highest cross-visit correlation error. The kernel-density baseline in the first-round comparison was a different estimator. The first-round baseline applied Scott's rule to the raw PCA coordinates with the full empirical covariance. The revised Results now describe how the first-round baseline was built.

With no added terms in the energy, the target is the Gaussian mixture. We used the Gaussian-mixture target in the first round to check the Langevin sampler against exact draws. An added term $\lambda C$ changes the target, and the same Langevin sampler applies. A convex quadratic term keeps the target a Gaussian mixture. The positivity penalty we tested (R3.3) is not quadratic, and with the positivity penalty the target is no longer a Gaussian mixture. At every penalty strength $\lambda$, the hormone values from Langevin sampling did not differ detectably from the hormone values from exact rejection sampling of the same target. Rejection sampling was cheaper for the positivity penalty. Rejection sampling kept $50$ to $100\%$ of the draws, while the number of Langevin steps grew in proportion to $\lambda$.

**Changes:** Methods, "Multiplicity-Weighted Stochastic Attention" (one sentence stating the kernel-density form and the kernel width); Methods, "Baseline and Validation Framework" (new paragraph describing the bandwidth comparison); Results, "Marginal Plausibility" (two sentences on how the kernel-density baseline differed from the kernel-density form of stochastic attention); Discussion (three sentences added to the paragraph on the PCA representation and the generator); new Supplement section "Supplementary Bandwidth and Plausibility Results," first paragraph and Supplementary Table 17.

---

### R3.2: Membership-inference AUC and sharing synthetic data

> The membership-inference analysis reports an AUC of approximately 0.97, indicating substantial privacy risk. The authors should clarify the implications for sharing synthetic patient data and distinguish exploratory computational applications from privacy-preserving release.

*We agree. An AUC of $0.97$ means that the synthetic cohort does not protect membership. Stochastic attention, as used in this study, is not a privacy-preserving release method.* Someone who already holds a candidate de-identified profile can usually tell whether the candidate profile was stored in the memory matrix. The revised Discussion now states directly that the synthetic cohort does not protect membership. Synthetic cohorts generated with stochastic attention can support exploratory work, such as hypothesis generation and mechanistic modeling. A cohort generated from restricted data should be shared under the same terms as the restricted data. Releasing synthetic data from sensitive cohorts would require a formal privacy method, such as differential privacy, which we did not test.

The membership signal came from the target distribution, not from the numerical sampler. Direct samples from the exact mixture gave a mean AUC of $0.98$. In the first round, we also varied the inverse temperature over a $40$-fold range. Lower inverse temperatures widened the kernels, but the median distance from synthetic profiles to the closest real record plateaued near $14.3$. The $14.3$ plateau stayed below $15.9$, the median distance from each real patient to its nearest other real patient. Lowering the inverse temperature is not a formal privacy method.

In this study, the de-identified source data are public in the project repository, together with the list of the $23$ patients used to build the memory matrix. Because the source data are public, the synthetic cohorts reveal nothing about the participants that the repository does not already show.

**Changes:** Discussion (four sentences added to the limitations paragraph, after the sentences on what the membership-inference test showed); Data Availability (corrected).

---

### R3.3: Biological plausibility and positivity

> Only 54% of the generated profiles satisfy the biological plausibility criteria, and 24% satisfy both biological and strict mechanistic criteria. The authors should emphasize this limitation and discuss whether positivity-preserving transformations or constrained reconstruction are necessary for future applications.

*We agree that the $54\%$ and $24\%$ pass rates are a limitation, and the revised Discussion now states both rates. Future applications that use hormone values need a step that keeps the hormone values positive. Of the two remedies the reviewer named, the log transform worked better in our tests.* The results for both remedies are in paragraphs 2--4 of the new Supplement section and in Supplementary Table 18.

The $24\%$ combines two checks, and the two checks fail for different reasons. The strict mechanistic check rejects most real patients as well. The strict mechanistic check compares the predicted-to-recorded ratio for each TGA feature at each visit (the TGA value that the BZ2012 coagulation model predicted from the patient's coagulation-factor levels, divided by the patient's TGA value) with the real 5th to 95th percentile range for that feature, and the check fails a profile if any one ratio falls outside its range. Each range leaves out the most extreme real values, so most real profiles have at least one ratio outside. With the ranges that were applied to the synthetic profiles, only $8$ of the $23$ real profiles ($35\%$) passed, compared with $41$ of $100$ synthetic profiles. The synthetic profiles therefore passed the strict mechanistic check at about the real-patient rate.

The drop from $41$ to $24$ came from the biological check. Every profile that failed the biological check had a negative estradiol or progesterone value. Linear decoding can return negative values, and the hormone values lie closer to zero, relative to their spread across patients, than the coagulation factor values do. The Results, the Discussion, and the Supplement now explain the strict check and give the real-patient rate, and the Methods give the details of the ranges.

We first tested constrained reconstruction. We added a positivity penalty $\lambda C$ to the energy. The penalty $C$ sums the squared negative parts of the six decoded hormone values, each divided by its real-cohort standard deviation. We sampled with Langevin dynamics at $\lambda=0$, $1$, $10$, and $100$, and compared each run with exact rejection sampling from the same target. The Langevin and exact samples did not differ detectably at any $\lambda$. Two-sample Kolmogorov-Smirnov tests on the six hormone values, with $1{,}000$ draws per sampler, gave $p\ge0.002$ for all $24$ comparisons, above the Bonferroni threshold of $0.0004$. As $\lambda$ increased, the number of profiles with a negative hormone value fell from about $50$ at $\lambda=0$ to $4$--$6$ at $\lambda=100$. A hard constraint removed every negative hormone value and kept $51\%$ of exact draws. The penalty also distorted the hormone distributions, and the median hormone error rose from about $5\%$ at $\lambda=0$ to $22$--$27\%$ at $\lambda=100$ and $30\%$ with the hard constraint. The median relative error across all features rose from $1.2$--$1.3\%$ to $2.4$--$2.5\%$.

We then tested a positivity-preserving transform. We replaced the six hormone values with their logarithms before standardization and PCA, and exponentiated the decoded hormone values. All $100$ profiles passed the biological check, and $45$ also passed the strict mechanistic check. With the exact sampler and no transform, $48$ profiles passed the biological check and $20$ passed both checks. Median relative error was $1.4\%$, compared with $1.7\%$ without the transform. Median hormone error was $6.2\%$, compared with $6.4\%$. Cross-visit correlation error was $0.58$, compared with $0.60$, and mechanistic overlap was $0.90$, compared with $0.91$. Log-transforming all $72$ assays also removed the negative values and gave a median relative error of $1.3\%$, but mechanistic overlap fell to $0.88$.

The log transform of the hormones removed the negative hormone values, and the other measures stayed close to their values without the transform. The penalty reduced the negative hormone values but raised the hormone error. The reported synthetic cohort and its results are unchanged. The Supplement reports the log representation, and the Discussion recommends the log representation for future applications.

**Changes:** Methods, "Baseline and Validation Framework" (two new paragraphs describing the real-patient check, the positivity penalty, and the log representations); Results, "Interpolation and Extrapolation" (replaced the first-round sentence on positive-variable transformations with an explanation of the strict check, the real-patient pass rate, and the log-transform result); Discussion (new sentences in the paragraph on the linear representation, stating the $54/100$ and $24/100$ rates, the real-patient rate, both remedies, and the recommendation); new Supplement section "Supplementary Bandwidth and Plausibility Results," paragraphs 2--4 and Supplementary Table 18.
