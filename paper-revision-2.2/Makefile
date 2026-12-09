TEX = pdflatex
BIB = bibtex
MAIN = main
MARKED = manuscript-marked
CLEAN = manuscript-clean
SUPP = supplementary-information
RESPONSE_DIR = ../peer-review-feedback
RELATED_DIR = related-files
RESPONSE_TEX = $(RELATED_DIR)/response-to-reviewers-round2.tex
RESPONSE_PDF = $(RELATED_DIR)/response-to-reviewers-round2.pdf
SUBMISSION_DIR = submission-files
ARCHIVE = ../Varner-SNAPP-Upload-v2.2.zip
LATEX_SOURCE_ZIP = ../Varner-LaTeX-Source-Clean-v2.2.zip
INSTRUCTIONS = ../SUBMIT-v2.2.md

.PHONY: all clean figures-upload response submission-files package latex-source

all:
	$(TEX) -jobname=$(MARKED) -interaction=nonstopmode '\input{$(MAIN).tex}'
	$(BIB) $(MARKED)
	$(TEX) -jobname=$(MARKED) -interaction=nonstopmode '\input{$(MAIN).tex}'
	$(TEX) -jobname=$(CLEAN) -interaction=nonstopmode '\def\cleanversion{1}\input{$(MAIN).tex}'
	$(BIB) $(CLEAN)
	$(TEX) -jobname=$(CLEAN) -interaction=nonstopmode '\def\cleanversion{1}\input{$(MAIN).tex}'
	$(TEX) -jobname=$(SUPP) -interaction=nonstopmode '\def\cleanversion{1}\input{supplementary.tex}'
	$(TEX) -jobname=$(SUPP) -interaction=nonstopmode '\def\cleanversion{1}\input{supplementary.tex}'
	$(TEX) -jobname=$(MARKED) -interaction=nonstopmode '\input{$(MAIN).tex}'
	$(TEX) -jobname=$(MARKED) -interaction=nonstopmode '\input{$(MAIN).tex}'
	$(TEX) -jobname=$(CLEAN) -interaction=nonstopmode '\def\cleanversion{1}\input{$(MAIN).tex}'
	$(TEX) -jobname=$(CLEAN) -interaction=nonstopmode '\def\cleanversion{1}\input{$(MAIN).tex}'
	$(MAKE) figures-upload response submission-files

figures-upload:
	mkdir -p figures-upload
	cp sections/figures/validate_bio_correlations.pdf figures-upload/Figure1.pdf
	cp sections/figures/validate_pregnancy_progression.pdf figures-upload/Figure2.pdf
	cp sections/figures/validate_cross_visit_corr.pdf figures-upload/Figure3.pdf
	cp sections/figures/sim_phase_diagram.pdf figures-upload/Figure4.pdf
	cp sections/figures/validate_conditioned_features_v2.pdf figures-upload/Figure5.pdf
	cp sections/figures/validate_mechanistic_combined_tf_only_v2.pdf figures-upload/Figure6.pdf
	cp sections/figures/downstream_utility_scatter_v2.pdf figures-upload/Figure7.pdf

response:
	$(MAKE) -C $(RESPONSE_DIR) round2
	mkdir -p $(RELATED_DIR)
	cp $(RESPONSE_DIR)/response-to-reviewers-round2.tex $(RESPONSE_TEX)
	cp $(RESPONSE_DIR)/response-to-reviewers-round2.pdf $(RESPONSE_PDF)

# Stage every SNAPP upload in one folder. Each numbered folder is named after
# the SNAPP section that takes its files, in upload order. SNAPP builds the
# manuscript from the LaTeX source ZIP, so the clean PDF is not uploaded; it is
# there to check the SNAPP proof against.
submission-files:
	rm -rf $(SUBMISSION_DIR)
	mkdir -p $(SUBMISSION_DIR)/1-MANUSCRIPT-FILE \
	         $(SUBMISSION_DIR)/2-RELATED-FILES \
	         $(SUBMISSION_DIR)/3-SUPPLEMENTARY-INFORMATION \
	         $(SUBMISSION_DIR)/4-FIGURES \
	         $(SUBMISSION_DIR)/5-REBUTTAL-LETTER \
	         $(SUBMISSION_DIR)/clean-pdf-for-proof-check
	cp $(MARKED).pdf $(SUBMISSION_DIR)/2-RELATED-FILES/
	cp README.txt $(SUBMISSION_DIR)/2-RELATED-FILES/
	cp $(SUPP).pdf $(SUBMISSION_DIR)/3-SUPPLEMENTARY-INFORMATION/
	cp figures-upload/Figure*.pdf $(SUBMISSION_DIR)/4-FIGURES/
	cp $(RESPONSE_PDF) $(SUBMISSION_DIR)/5-REBUTTAL-LETTER/
	cp $(CLEAN).pdf $(SUBMISSION_DIR)/clean-pdf-for-proof-check/
	cp abstract.txt $(SUBMISSION_DIR)/
	cp $(INSTRUCTIONS) $(SUBMISSION_DIR)/

# Build the LaTeX source ZIP, put it in the MANUSCRIPT FILE folder, copy the
# README and the three PDFs to the repository root, and zip the whole folder
# into one archive that holds every upload.
package: latex-source
	cp $(LATEX_SOURCE_ZIP) $(SUBMISSION_DIR)/1-MANUSCRIPT-FILE/
	cp README.txt ../README.txt
	cp $(CLEAN).pdf ../Varner-Manuscript-Clean-v2.2.pdf
	cp $(MARKED).pdf ../Varner-Manuscript-Marked-v2.2.pdf
	cp $(SUPP).pdf ../Varner-Supplementary-Information-v2.2.pdf
	rm -f $(ARCHIVE)
	zip -rq $(ARCHIVE) $(SUBMISSION_DIR) -x '*.DS_Store'

latex-source: all
	python3 scripts/build_latex_source_zip.py

clean:
	rm -f $(MARKED).aux $(MARKED).bbl $(MARKED).blg $(MARKED).log $(MARKED).out \
	      $(MARKED).pdf $(CLEAN).aux $(CLEAN).bbl $(CLEAN).blg $(CLEAN).log \
	      $(CLEAN).out $(CLEAN).pdf $(SUPP).aux $(SUPP).log $(SUPP).out $(SUPP).pdf
	$(MAKE) -C $(RESPONSE_DIR) clean
