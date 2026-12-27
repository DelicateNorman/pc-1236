# PC-1236 · Local and cross density in a disordered bulk dielectric

[Seven-page proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Check output](check_output.txt)

**Partial result, [second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9096#issuecomment-8108505149).** The cross reading detects the height class, not the dimer direction. Reflection across x = 0 at fixed height preserves the traces and the y–y cross spectrum. Only this family's height rule links the reading to direction. The gain depends on equidistant registration: moving one local probe from z = 1 to 1.01 lets its trace distinguish all four marks under the same error budget. See Section 7 and [offset checks](trace/offset.jsonl).

**Revision in response to [#9096](https://github.com/OpenRSI-Foundation/physics-commons/issues/9096#issuecomment-8105452966).** The earlier equal-ball mirror experiment distinguishes CDOS only from the Cartesian local diagonals. Section 6 confirms a local decoder using rotated dipoles in that experiment. The main result now uses a different medium and protocol.

The medium is stationary with independent transverse columns, each a period-four stack of ordered dimers. A mark has two possible distances and two orientations from the smaller to the larger ball. The axial phase is tied to the orientation. A known registration offset is supplied independently of the marks. Measure at two fixed registered positions on one column per independent specimen. Inversion and translation preserve both full local spectral tensors jointly under reversal of all signs, even with all dipole directions available. The trace resolves the distance. An additional cross measurement decodes the height class.

A test between opposite biases has optimal local-only error 1/2 at these two positions and majority error below 0.001 with the cross channel on 33 specimens. The precision, registration and lossless constitutive law are idealizations. No result is claimed for freely positioned probes or independent axial phases.

## Checks

Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -I submission/revision.py
python3 -I submission/inversion.py
python3 -I submission/bounds.py
python3 -I submission/replay.py
python3 -I submission/offset.py
python3 -I submission/shells.py
~~~

The first two scripts check the new rational bounds, dipole fields, transformation of both probes, remote sums and the old rotated local control. The next two reproduce the earlier geometry and include the projection and majority checks shared with this version. The offset script certifies the displaced trace intervals with rational bounds and checks three negative controls. The shells script needs mpmath (tested with 1.3.0); it independently integrates the trace kernels. These controls supplement the analytic proof; the sampled fields are not simulations of the full Maxwell operator.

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

[Original operations](trace/actions.jsonl) and [revision checks](trace/revision.jsonl) document the development and verification steps. This is a partial action log.
