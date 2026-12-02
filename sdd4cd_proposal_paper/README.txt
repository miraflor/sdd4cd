Spatial Durbin Decomposition for Causal Discovery - thesis proposal (LaTeX source)

Files
  sdd4cd_proposal_paper.tex    main file (title, abstract, contents; includes the sections)
  sections/                  one file per section and appendix
  refs.bib                   references (BibTeX)
  sdd4cd_proposal_paper.bbl    the formatted bibliography, so the document also compiles without BibTeX
  checks/                    Python scripts that compute the values quoted in Section 4 and in Appendices A and B

Compile with pdfLaTeX (standard packages only: amsmath, amsthm, booktabs, tabularx, longtable, enumitem, tikz, natbib, hyperref, caption, placeins, microtype, lmodern):
  pdflatex sdd4cd_proposal_paper.tex
  bibtex   sdd4cd_proposal_paper
  pdflatex sdd4cd_proposal_paper.tex
  pdflatex sdd4cd_proposal_paper.tex

Checks (need numpy; the last two also need scipy). Run them from inside checks/, because they import each other:
  python3 population_checks.py   # the three cases on the 30 x 30 grid: Y, L, [L,F]; case 1 factor and BIC shift
  python3 formula_checks.py      # closed forms of Examples 1 and 2; effective sample sizes and error rates
  python3 cyclic_check2.py       # the cyclic example of open question 1
  python3 ring_checks.py         # the ring example: field actions on one edge and on both edges
  python3 review_checks.py       # values added in the December 2026 revision: Example 2 at the cancelling gamma,
                                 # centred kappa_A, the variance factor for opposite strengths, the BIC null-edge chance
  python3 estimated_filter_check.py   # simulation for Proposition 3(iii); needs scipy; about one minute
  python3 illustrative_sim.py    # the illustrative simulation of Section 4.4 (Table 4); needs scipy; seconds
