# Validated Synthetic Patient Generation for Small Longitudinal Cohorts

The study evaluated stochastic attention using longitudinal measurements of coagulation
across pregnancy. This repository contains the [data](code/data/), [analysis scripts](code/experiments/)
and manuscript.

## Revision 2.3

- Read the [manuscript](Varner-Manuscript-Clean-v2.3.pdf) and [supplement](Varner-Supplementary-Information-v2.3.pdf).
- Review the [marked manuscript](Varner-Manuscript-Marked-v2.3.pdf) and [responses to reviewers](peer-review-feedback/response-to-reviewers-round2.md).
- For SNAPP, download the [complete package](Varner-SNAPP-Upload-v2.3.zip) or open the [upload folder](paper-revision-2.3/submission-files/). Both include the [plain-text abstract](paper-revision-2.3/submission-files/abstract.txt) and [upload instructions](SUBMIT-v2.3.md).

## Which subgroup results to use

[Figure 5](paper-revision-2.3/submission-files/4-FIGURES/Figure5.pdf) and Supplementary Table 10
use [complete_visit_subgroups.csv](code/data/complete_visit_subgroups.csv). The analysis
included 69 visits from the 23 patients with complete records. For **21 of 24 assay–subgroup
pairs**, the Mann–Whitney test detected no difference in at least 90% of subsamples.
The [earlier analysis](code/data/bootstrap_mw_nondetection.csv) included all 90 visits
from 35 patients and gave 20 of 24 pairs under the same rule.

For each pair, we held the real visits fixed and sampled an equal number of synthetic
visits without replacement 1,000 times. `Fraction` gives the proportion of tests with
*p* > 0.05. The median across pairs was 0.976. These results cannot establish equivalence.
`MRE` gives the absolute difference between the synthetic and real pooled means divided
by the real mean.

## Reproduce the longitudinal comparisons

Run these commands from the repository root with Julia 1.12.7 and Python 3.12.
We used NumPy 1.26.4, pandas 2.2.2 and Matplotlib 3.9.2. The commands create a
temporary Julia environment and write the results to the same directory.

```sh
out=$(mktemp -d)
julia --project="$out" -e 'using Pkg; Pkg.add(["CSV", "DataFrames", "Distributions", "HypothesisTests", "StatsBase"])'
julia --project="$out" code/experiments/complete_visit_comparisons.jl "$out"
cmp "$out/complete_visit_subgroups.csv" code/data/complete_visit_subgroups.csv
python code/experiments/plot_complete_visits.py "$out"
echo "$out"
```

The Julia script reads the saved cohorts from [code/data](code/data/) and writes
the subgroup results and Gaussian draws. A successful `cmp` prints nothing. The Python
script checks the results and draws Figures 1, 2 and 5 and Supplementary Figures 2, 3, 4 and 8.
