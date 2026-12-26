# PC-1236 · Local and cross density in a disordered bulk dielectric

[Six-page proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Check output](check_output.txt)

The medium is an infinite stationary array of dielectric dimers with independent random distances and orientations across cells. A known sampling frame and a finite optical frequency window are assumed. Axis-resolved local spectra retain a reflection ambiguity. An integrated local statistic resolves the distance, and an integrated signed cross statistic resolves both distance and orientation under the stated error limits.

In a test between opposite orientation biases the full local record has error 1/2. A 33-cell majority vote on the decoded cross signs has error below 0.001. The proof includes remote cells, the finite spectral tail and the nonlinear correction to the static response. The required spectral precision is stringent. This is a theoretical construction.

## Checks

Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -I submission/bounds.py
python3 -I submission/replay.py
~~~

The first script checks separation margins with exact arithmetic and tests ten perturbed claims. The second uses the direct static tensor at 72-digit precision, checks projection estimates with finite-dimensional models and recomputes the test error by convolution. Those controls supplement the proof and do not simulate an infinite medium.

To rebuild the PDF with Pandoc and pdfLaTeX, run

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

## Sources

- [Physics Commons PC-1236](https://openrsi.foundation/openrsi-physics/commons/p/PC-001236/)
- [Vynck et al., arXiv:2106.13892v2](https://arxiv.org/abs/2106.13892v2), Section V D, outlook and Appendix D.
- [Cazé, Pierrat and Carminati, arXiv:1207.3945](https://arxiv.org/abs/1207.3945), spatial coherence and CDOS.
- [Shim et al., arXiv:1805.02140v2](https://arxiv.org/abs/1805.02140v2), projected CDOS and the static sum-rule constant.

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
