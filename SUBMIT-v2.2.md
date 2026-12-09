# Submitting revision v2.2 to npj Systems Biology and Applications

Every file for the submission is on the `main` branch of
https://github.com/varnerlab/SA-generation-legacy-dataset-paper. All files are already built,
so you do not need to build anything on the new machine unless you change the text.

## 1. Get the files

Clone the repository on the new machine:

```
git clone https://github.com/varnerlab/SA-generation-legacy-dataset-paper.git
```

If the machine already has a copy of the repository, run `git checkout main` and then
`git pull` inside the repository folder. On a machine without git, open the repository's GitHub
page, select **Code**, then **Download ZIP**, and unzip the downloaded file.

Every file to upload is in the folder `paper-revision-2.2/submission-files/`. The archive
`Varner-SNAPP-Upload-v2.2.zip` in the repository root holds a copy of the `submission-files/`
folder.

## 2. Review the files

Before you upload, read the marked manuscript, the response letter, the supplement, and the two
tracked-changes files. Each path starts at the repository root.

- The marked manuscript is
  `paper-revision-2.2/submission-files/2-RELATED-FILES/manuscript-marked.pdf`. Text changed
  in the round-2 revision is green.
- The response letter is
  `paper-revision-2.2/submission-files/5-REBUTTAL-LETTER/response-to-reviewers-round2.pdf`.
  The letter is dated 9 December 2026.
- The supplement is
  `paper-revision-2.2/submission-files/3-SUPPLEMENTARY-INFORMATION/supplementary-information.pdf`.
  The round-2 material is on pages 14 to 17.
- The tracked-changes files `docs/review/round2-tracked-changes-main.pdf` and
  `docs/review/round2-tracked-changes-supplement.pdf` show every change to the manuscript and
  the supplement since the v2.1 submission.

## 3. Upload the files in SNAPP

Log in to SNAPP (https://submission.springernature.com) with the email address you registered
with, and open the revision of manuscript 47fd8ad0-aff2-4c70-b4d0-dda1c90c5458. If SNAPP still
lists files from v2.1, delete the v2.1 files first. Then upload each file from
`paper-revision-2.2/submission-files/` under the SNAPP section that names the file's folder:

| SNAPP section | File |
| --- | --- |
| MANUSCRIPT FILE | `1-MANUSCRIPT-FILE/Varner-LaTeX-Source-Clean-v2.2.zip` |
| RELATED FILES | `2-RELATED-FILES/manuscript-marked.pdf` and `2-RELATED-FILES/README.txt` |
| SUPPLEMENTARY INFORMATION | `3-SUPPLEMENTARY-INFORMATION/supplementary-information.pdf` |
| FIGURES | `4-FIGURES/Figure1.pdf` to `4-FIGURES/Figure7.pdf`, one file at a time, in order |
| REBUTTAL LETTER TO THE REVIEWERS | `5-REBUTTAL-LETTER/response-to-reviewers-round2.pdf` |

Upload `Varner-LaTeX-Source-Clean-v2.2.zip` without unzipping the archive. SNAPP compiles the
manuscript from the LaTeX source ZIP. The final v2.1 upload used a LaTeX source ZIP with the
same layout: one main file, `main.tex`, at the top level, with the compiled bibliography and
the supplementary figure and table numbers included. If SNAPP asks for the main LaTeX
file, choose `main.tex`. If SNAPP asks for a compiler, choose pdfLaTeX.

Do not upload the clean PDF in `clean-pdf-for-proof-check/` unless SNAPP asks for a PDF of the
manuscript in addition to the LaTeX source ZIP. Use the clean PDF to check the SNAPP proof in step 5.

## 4. Fill in the SNAPP fields

If SNAPP asks for the abstract, paste the text of `abstract.txt`, which is in
`paper-revision-2.2/submission-files/`.

Enter the competing-interests statement word for word from the manuscript's Competing Interests
section:

> The authors declare no competing financial or non-financial interests.

Enter the funding statement word for word from the manuscript's Acknowledgements section:

> This work was supported by NIH NHLBI R-33 HL 141787 (PIs Bernstein, Orfeo) and NIH NHLBI
> R01 HL 71944 (PI Bernstein). The funders had no role in the study design.

If SNAPP asks about ethics approval, enter the committee and approval numbers that the Methods
give:

> University of Vermont Committee for Human Research in the Medical Sciences, CHRMS M10-226
> and CHRMS 18-0091. The research was conducted in accordance with the Declaration of
> Helsinki, and all participants provided written informed consent before enrollment.

## 5. Check the SNAPP proof, then submit

The technical checks of v2.0 and v2.1 sent the paper back for five kinds of problems. Before
you select **Submit manuscript**, confirm each of the five points in the SNAPP proof:

1. No table, figure, or supplementary citation in the manuscript reads `??`.
2. Supplementary items read "Supplementary Figure 1" and "Supplementary Table 1", never
   "Figure S1" or "Table S1".
3. The manuscript in the proof has no colored text, and the manuscript matches the 31-page
   clean PDF in `clean-pdf-for-proof-check/`.
4. The clean LaTeX source ZIP is under MANUSCRIPT FILE, and the marked manuscript is under
   RELATED FILES.
5. SNAPP lists the seven figures as separate files, in order.

## 6. Post arXiv v3

Replace the arXiv preprint with version 3, and upload `.zips/arxiv-paper-v3.zip` from the
repository root as the source of version 3. The file `.zips/arxiv-paper-v3.pdf` is the PDF
that `arxiv-paper-v3.zip` compiles to. The abstract has not changed since arXiv v2, so leave
the arXiv abstract field unchanged.

## If you change any text

To rebuild after a text change, the new machine needs TeX Live (pdfLaTeX, XeLaTeX, BibTeX, and
latexmk), Python 3, GNU Make, and zip.

1. Make each change in all three copies of the section file: `paper/sections/`,
   `paper-revision-2.2/sections/`, and `arxiv/sections/`. Wrap new text in `\rthree{...}` in
   `paper/sections/` and `paper-revision-2.2/sections/`, so that the marked manuscript shows
   the new text in green. The section files in `arxiv/sections/` use no color macros, so leave
   `\rthree{...}` out of the arXiv copy.
2. For a change to the response letter, edit
   `peer-review-feedback/response-to-reviewers-round2.tex`.
3. Rebuild every file from the repository root:

   ```
   cd paper-revision-2.2 && make package && cd ../paper && make && cd ../arxiv && make all && make arxiv-package && cd ..
   ```

4. Commit the rebuilt files and push the commit to `main`:

   ```
   git add -A && git commit -m "Describe the change" && git push origin main
   ```
