Spatial Durbin Decomposition for Causal Discovery - source of the presentation (HTML)

This folder holds the source of the presentation and the script that builds it. The finished presentation is in ../sdd4cd_proposal_deck/ and online at https://miraflor.github.io/sdd4cd/; reading it needs nothing from this folder.

Files
  sdd4cd_proposal_deck.src.html     the source: the presentation with its equations still written in LaTeX
  build.js                          renders the equations with KaTeX and writes the finished presentation
  package.json, package-lock.json   the exact versions of KaTeX and of the three text fonts that build.js uses
  patch_deck.py                     three small changes to the presentation: the question under the title on one line, a sentence
                                    removed from the title slide's byline, and the floating link to https://miraflor.github.io/sdd4cd/

To change the presentation
  1. Install Node.js (tested with version 22). Then, in this folder, run:
       npm ci
  2. Edit sdd4cd_proposal_deck.src.html. Inline equations are written between \( and \), displayed equations between \[ and \].
  3. In this folder, run:
       node build.js
     It writes ../sdd4cd_proposal_deck/sdd4cd_proposal_deck.html, and next to it katex.css, fonts.css and the fonts in fonts/. It does not touch the logos in that folder.
  4. Commit the changes. Then publish them: on GitHub, open Actions, choose "Publish selected SDD4CD site" and run the workflow. The site https://miraflor.github.io/sdd4cd/ then shows the new version.

The patches
  The source already contains them. To apply them to another copy of the presentation, run:
       python3 patch_deck.py FILE.html
  FILE.html can be the source or the finished presentation. Each patch is applied once: if it is already there, the script leaves it as it is, and it lists what it did. The address, the label and the number of slides of the link are set at the top of the script.
  On a laptop or a projector the link floats at the lower right of the last three slides. In a narrow or short window, where the slides are not full-screen, it is a plain line at the end of the presentation, so that it covers no text.
