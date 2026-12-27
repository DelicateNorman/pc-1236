# Work log for PC-1236

26 December 2026, UTC. Times are approximate. This is a short work log.

- 12:32–12:34. Rechecked the problem, public contributions and the cited review. Considered a mirror ambiguity for local decay spectra in three dimensions. Chose marked dimers with signed cross polarization. A calculation with a finite cluster alone would leave bulk boundary effects unresolved.
- 12:34–12:36. Introduced a finite spectral filter via convolutions supported in source cavities. Reduced the infinite-frequency counterpart to the projection onto the complement of the static modes. Derived the first dielectric term and a uniform all-orders error estimate. Selected parameters by testing both distance classes against a common noise bound.
- 12:36–12:40. Wrote the point-source spectral justification and the independent bounds for the remote cells, convolution tail and nonlinear remainder. Derived the local and cross decisions and the quantitative test for opposite biases.
- 12:40–12:43. Restricted simultaneous multi-cell samples to a common mirror plane, since a general reflection of a spatially labeled array could move some sampled sites. Reviewed earlier work on CDOS and static sum rules. Checked all scalar margins by rational arithmetic, then evaluated the tensor product directly at 4,120 points. Used Gram–Schmidt on transformed subspaces to test the projection bound in 4,050 finite examples. Independently recomputed the binary error by recursion. Changed ten parameters or proposed decisions and verified rejection.

The statistics apply to axis-resolved local measurements at registered positions and to signed cross measurements. They need high absolute accuracy. Other local measurements, such as rotated dipoles that access off-diagonal components, can have different information.

## Revision · 26 December 2026 UTC

- 22:55–22:57. Re-read the problem and [review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/9096#issuecomment-8105452966). Confirmed that the old off-diagonal local signal is larger than its total error. Reflection in a plane alone does not give the requested all-direction comparison.
- 22:57–22:59. Replaced that family by unequal-radius dimers with independent transverse marks, repeated with period four. Point inversion about one probe acts by a scalar on each dipole; the other probe maps to its periodic copy. The cross channel tests whether one pair is near both sites or two pairs are near separate sites. Recomputed the normalization, spectral tail, axial and transverse sums, and one-sided trace errors.
- 22:59–23:01. Verified new bounds by rational arithmetic, independently checked 2,056 new direct dipole samples, 3,700 samples of the old rotated channel, 100 transverse shells with integral remainders, and 10 perturbed claims. Replayed the original checks and rebuilt the proof. See [selected excerpts](trace/revision.jsonl).

The revised claim is for this specified stationary family, registered positions, and independent specimens. The final section of the proof states the scope; the original experiment remains only as a comparison in Section 6.

## Second revision · 27 December 2026 UTC

- 01:20–01:21. Checked the [second request](https://github.com/OpenRSI-Foundation/physics-commons/issues/9096#issuecomment-8108505149), the public problem, the current claim options and the original calculations. Restricted the claim to a partial result. At fixed height the x-reflection leaves the two local traces and the y–y cross element unchanged. This is weaker than the full local tensor invariance under the point inversion exchanging heights.
- 01:21–01:22. Used sphere inversion to integrate the leading static trace over balls. Enclosed the trace for each mark at z = 1.01 using seven periods, both spatial tails, all scattering orders, truncation and readout error. Checked against independent cap integrals, and rejected the midpoint, excessive uncertainty and failed support condition as separation certificates. [Selected checks](trace/offset.jsonl).

The distinction comes from a height class and a very particular sampling protocol. The shifted probe defeats the previous local lower bound outside that protocol.
