# Exact fixed-point search with a membership oracle at the critical radius

Zenodo: [doi:10.5281/zenodo.24708139](https://doi.org/10.5281/zenodo.24708139) (all versions).

Yitzchak Shmalo

We ask when an exact fixed point of a set-valued map can be found with finitely many yes/no questions. The maps act on a
neighborhood of a convex body D in R^n. Each value is a compact convex set containing a ball of radius r, and on any n
points these balls can be chosen with centers moving at most L times as fast as the points. No continuity is assumed.

We show that such maps have fixed points exactly when r is at least the largest inradius tau of a simplex in D. A
question asks whether a chosen point is fixed. At r = tau, one finite list of questions finds a fixed point of every map
if D is a simplex (at most 112,592 points for the 3-4-5 triangle with L = 1). If D is not a simplex, no finite number
of adaptive randomized questions suffices at r = tau, even for Hausdorff-Lipschitz maps, and at r = tau + eta at least
of order log(1/eta) questions are needed.

## Contents

- `main.tex`, [`main.pdf`](main.pdf): the paper.
- `code/check_345.py`: checks every constant of Example 5.2 (the triangle with vertices (0,0), (4,0), (0,3), L = 1) in
  exact rational arithmetic and prints the list size 112,592. It needs only the Python standard library:

      python code/check_345.py

  `code/check_345.out` is its output.

## Building the PDF

    tectonic main.tex

or `pdflatex main.tex` run twice.
