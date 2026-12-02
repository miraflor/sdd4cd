# Spatial Durbin Decomposition for Causal Discovery

Thesis proposal for the MS in Computer Science, University of the Philippines Diliman.

James Matthew Miraflor · Adviser: Prof. Adrian Roy L. Valdez · Scientific Computing Laboratory, Department of Computer Science, College of Engineering, University of the Philippines Diliman

## Where the slides are

| What | Where | Notes |
|---|---|---|
| **Presentation** | **[miraflor.github.io/sdd4cd](https://miraflor.github.io/sdd4cd/)** | Opens in any web browser; nothing to install. This is the reference version. |
| Presentation, as files | [`sdd4cd_proposal_deck/`](sdd4cd_proposal_deck/) | To view it offline, download the whole folder and open `sdd4cd_proposal_deck.html`. |
| Slides as PDF | [`sdd4cd_proposal_beamer/sdd4cd_proposal_beamer.pdf`](sdd4cd_proposal_beamer/sdd4cd_proposal_beamer.pdf) | 46 pages: the content of the presentation without its step-by-step tutorials, then an appendix of draft calculations and three backup slides. |
| Proposal paper | [`sdd4cd_proposal_paper/sdd4cd_proposal_paper.pdf`](sdd4cd_proposal_paper/sdd4cd_proposal_paper.pdf) | 42 pages. |

The PDF slides and the paper follow the content of the presentation. The paper keeps its own order of chapters.

## Moving through the presentation

- Page Down, Page Up, the arrow keys or Space move one slide. Home and End go to the first and the last slide. Scrolling also works.
- The menu at the top (Data, Learner, What breaks, The model, Experiment, Plan) goes to the start of a part. The counter shows the number of the slide.
- Slide 2 is the outline. Select a part to see its slides, and go to any of them.
- A **+** next to a point shows its full text. A **+** next to an equation opens it: where it comes from, and each of its parts.
- **Terms** opens the list of terms and symbols. **Dark** switches to dark mode. **− EQ +** makes the equations smaller or larger.

## Where each part is in the three documents

| Part | Presentation, slides | Paper, sections | PDF slides, pages |
|---|---|---|---|
| Title, outline, research questions | 1–3 | 1.4 | 1–2, 13 |
| Data: sites in rows, measured quantities in columns | 4–5 | 1.1 | 3–4 |
| Causal structure learning: PC and GES | 6–19 | 2 (first view in 1.1) | 5 |
| Effects of spatial dependence | 20–29 | 1.2, 3.1 | 7–10 |
| Related work and research gap | 30–31 | 3.3–3.6 | 11–12 |
| Spatial Durbin decomposition | 32–35 | 1.3, 4.1–4.3 | 15–18 |
| Illustrative simulation | 36 | 4.4 | 19 |
| Methodology: design, proofs, simulations, application | 37–43 | 5 | 21–27 |
| Contributions, limitations, work plan | 44–45 | 6 | 28–29 |
| Statement on AI assistance | 46 | after Section 6 | 30 |
| Draft calculations | not in the presentation | Appendices A and B | 31–43 |
| Backup slides | not in the presentation | — | 44–46 |

## What else is here

- [`sdd4cd_proposal_paper/`](sdd4cd_proposal_paper/): the LaTeX source of the paper, one file per section, its bibliography, and in `checks/` the Python scripts that compute the values quoted in Section 4 and in Appendices A and B.
- [`sdd4cd_proposal_beamer/`](sdd4cd_proposal_beamer/): the LaTeX source of the PDF slides, and the logos.
- [`sdd4cd_proposal_deck_source/`](sdd4cd_proposal_deck_source/): the source of the presentation and the script that builds it.
- `.github/workflows/pages.yml`: publishes the presentation at miraflor.github.io/sdd4cd.

The paper, the PDF slides and the source of the presentation each have a `README.txt` with the steps to build them again.
