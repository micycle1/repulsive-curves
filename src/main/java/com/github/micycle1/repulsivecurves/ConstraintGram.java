package com.github.micycle1.repulsivecurves;

/** Factorisation of the constraint Gram matrix B B^t for a multigrid level. */
interface ConstraintGram {

	void solve(double[] b);

	static ConstraintGram factor(CurveNetwork c, ConstraintSet constraints, SparseRows b) {
		if (constraints.list.size() == 2 && constraints.list.get(0) instanceof Constraints.Barycenter
				&& constraints.list.get(1) instanceof Constraints.EdgeLengths && c.n == c.m && c.n >= 3) {
			LoopGram loop = new LoopGram(c.n);
			if (loop.factor(c, b)) {
				return loop;
			}
		}
		return new SparseCholesky(b, 2 * c.n);
	}
}
