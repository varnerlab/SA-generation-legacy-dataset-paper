NPJ SYSTEMS BIOLOGY AND APPLICATIONS REVISION FILE GUIDE

Manuscript title:
Validated Synthetic Patient Generation for Small Longitudinal Cohorts:
Coagulation Dynamics Across Pregnancy

Manuscript ID:
47fd8ad0-aff2-4c70-b4d0-dda1c90c5458 v2.2


SUBMISSION FILES

The upload set is the folder paper-revision-2.2/submission-files/ in the
source repository. The archive Varner-SNAPP-Upload-v2.2.zip holds a copy of the
submission-files folder. Each numbered subfolder is named after the SNAPP
section that takes the subfolder's files.

MANUSCRIPT FILE
  File: 1-MANUSCRIPT-FILE/Varner-LaTeX-Source-Clean-v2.2.zip
  The clean LaTeX source of the manuscript. The archive has one main LaTeX
  file, main.tex, at the archive's top level, and main.tex compiles with
  pdfLaTeX to the clean manuscript, which has no highlights, tracked changes,
  or colored text.
  The archive includes the compiled bibliography (main.bbl) and the numbers of
  the supplementary figures and tables (supplementary-labels.tex), so every
  supplementary citation resolves without the supplement's auxiliary files.

RELATED FILES
  File: 2-RELATED-FILES/manuscript-marked.pdf
  The marked manuscript. The wording of the marked manuscript is identical to
  the wording of the clean manuscript.
  Text changed in the round-2 revision, in response to Reviewer 3, is green.
  Text changed in the round-1 revision is black.

  File: 2-RELATED-FILES/README.txt
  The guide to the submission files and their SNAPP sections.

SUPPLEMENTARY INFORMATION
  File: 3-SUPPLEMENTARY-INFORMATION/supplementary-information.pdf

FIGURES
  Files: 4-FIGURES/Figure1.pdf through 4-FIGURES/Figure7.pdf
  Each PDF contains all panels of one main figure. The figure legends are in
  the manuscript after the References. The image files contain no figure
  numbers or captions.

REBUTTAL LETTER TO THE REVIEWERS
  File: 5-REBUTTAL-LETTER/response-to-reviewers-round2.pdf

CLEAN MANUSCRIPT PDF (not uploaded)
  File: clean-pdf-for-proof-check/manuscript-clean.pdf
  The PDF that the clean LaTeX source compiles to, kept for comparison with
  the SNAPP proof.


SOURCE REPOSITORY

The source is at https://github.com/varnerlab/SA-generation-legacy-dataset-paper.

  paper/                 Manuscript and supplement source.
  arxiv/                 Preprint source: the manuscript and supplement text,
                         without color macros.
  paper-revision-2.2/    Build directory for the submission files.
  peer-review-feedback/  Reviewer and editor letters, and the response letters.

To rebuild every submission file and Varner-SNAPP-Upload-v2.2.zip, go to the
paper-revision-2.2 folder from the repository root and run make package:

  cd paper-revision-2.2
  make package

The build requires GNU Make, pdfLaTeX, BibTeX, XeLaTeX with latexmk, Python 3,
and zip.
