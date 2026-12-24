# Charged rotating black holes with a positive cosmological constant: existence and instability for small rotation in odd dimensions

**Arhan Canli** (Quantavane). Preprint, version 1.1, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## What was known
- Y. Brihaye and T. Delsate ([arXiv:gr-qc/0703146](https://arxiv.org/abs/gr-qc/0703146), [arXiv:0806.1583](https://arxiv.org/abs/0806.1583)) found charged rotating black holes with a positive cosmological constant numerically, in odd dimensions with equal angular momenta. The paper uses their ansatz.
- K. Tanabe ([arXiv:1605.08854](https://arxiv.org/abs/1605.08854)) found in the limit of large dimension that such black holes can be unstable, that the critical rotation goes to zero at the critical charge of the static black hole, and that the instability at large rotation is connected with the one of the static charged black holes.
- R. A. Konoplya and A. Zhidenko ([arXiv:0809.2822](https://arxiv.org/abs/0809.2822)) discovered the instability of the static charged black holes in D ≥ 7.
- G. W. Gibbons and S. A. Hartnoll ([arXiv:hep-th/0206202](https://arxiv.org/abs/hep-th/0206202)) found, for Λ = 0 and D ≤ 10, the instability of static black holes with horizons such as S^p × S^q, and left the case Λ > 0 open.

- D = 4 is not treated here. P. Hintz ([arXiv:1702.05239](https://arxiv.org/abs/1702.05239), Theorem 1.1) proved that every stationary solution close to a non-degenerate Reissner–Nordström–de Sitter solution in D = 4 is a slowly rotating Kerr–Newman–de Sitter solution. There is no such uniqueness statement here.

What is added here are proofs for each fixed dimension, for small rotation.

## Results
Einstein–Maxwell theory, Λ > 0, the region between the event horizon r_h and the cosmological horizon r_c.

**Theorem 1.** Let D ≥ 5 be odd. Near every non-extremal static charged black hole there is a family of rotating charged black holes with equal angular momenta and the same Λ, regular across both horizons.

**Theorem 2.** A growing mode of the static black hole persists: in a small disc around its rate, the slowly rotating black hole has the same number of physical growing modes, counted with multiplicity, in the same symmetry class.

**Theorem 3.** Let D ≥ 7 be odd and let the charge be above the critical charge of the static black holes. Then the rotating black holes of Theorem 1 have a growing mode if the rotation is small enough. The critical charge is taken from an [earlier preprint](https://github.com/arhancanli/quantavane-charged-black-hole-stability) (Theorem 12 there).

**Theorem 4.** Vacuum, Λ > 0, horizon S^p × S^q. The static black hole has at least two growing modes for every r_h/r_c, exactly two of the form considered if D ≥ 11. If p ≥ 3 is odd, there are rotating black holes near it, for every r_h/r_c if D ≥ 11, and outside isolated ratios if 7 ≤ D ≤ 10. For small rotation they have at least two growing modes.

## The idea
Between two horizons the growing modes are isolated solutions of an eigenvalue problem, and a small change of the black hole moves them only a little. The difficulty is that changes of coordinates and violations of the constraints appear as modes too. The number of physical modes is the number of all modes minus the numbers of modes of two other wave operators. All three numbers are stable, so their difference is stable.

## What is not shown
- How fast the rotation may be. No bound is computed, and we do not know whether there is one that is uniform near the critical or the extremal charge.
- Even dimensions, or different angular momenta. They are treated in a [second preprint](https://github.com/arhancanli/quantavane-rotating-black-holes-every-dimension).
- Stability of any rotating black hole, and whether the critical charge changes with rotation. In D = 4 and D = 5 the static charged black holes have no growing mode, and no growing mode is claimed with rotation.
- Anything beyond the linearised equations.

## Programs
See [`programs/README.md`](programs/README.md). The proofs do not use a computer; the programs check the equations and identities.

## Versions
1.1 (25 December 2026): credit to Hintz, arXiv:1702.05239, and pointer to the second preprint; theorems, proofs and programs unchanged. 1.0 (25 December 2026): first version.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content. Contact: arhan@quantavane.com

Text: CC BY 4.0 (`LICENSE`). Programs: MIT License (`LICENSE-CODE`).
