package com.github.micycle1.repulsivecurves;

/**
 * Exact solver, using dense factorisations.
 * <p>
 * The original factorises the whole saddle point matrix, of size 3|V| plus the number of constraints. This factorises
 * the scalar n x n metric once for both coordinates, then the Schur complement of the constraints. The solution is the
 * same; the amount of work is far smaller.
 */
final class DenseSolver implements MetricSolver {

	private final int n;
	private final SparseRows b;
	private final DenseCholesky metric;
	private final DenseCholesky schur;
	/** Row r is A^-1 applied to row r of B, interleaved. */
	private final double[][] z;

	/** @param stiffness a cost per vertex to add to the metric; see {@link Potential#addStiffness} */
	DenseSolver(CurveNetwork c, ConstraintSet constraints, double alpha, double beta, double[] stiffness) {
		n = c.n;
		b = constraints.jacobian(c);
		double[][] a = SobolevMetric.gram(c, alpha, beta);

		// The metric vanishes on translations, so it needs a nudge to become definite. If the constraints already fix the
		// translation then adding a multiple of their own rows does not alter the solution.
		boolean anchored = false;
		if (!constraints.has(Constraints.Barycenter.class)) {
			double trace = 0;
			for (int i = 0; i < n; i++) {
				trace += a[i][i];
			}
			for (Constraint k : constraints.list) {
				if (k instanceof Constraints.Pins p) {
					for (int v : p.vertices) {
						a[v][v] += trace / n;
						anchored = true;
					}
				}
			}
		}
		if (!anchored) {
			double[] ap = new double[2 * n];
			for (int i = 0; i < n; i++) {
				for (int j = 0; j < n; j++) {
					ap[2 * i] += a[i][j] * c.xy[2 * j];
					ap[2 * i + 1] += a[i][j] * c.xy[2 * j + 1];
				}
			}
			double w = SobolevMetric.translationCost(c, ap) / (c.totalLength() * c.totalLength());
			for (int i = 0; i < n; i++) {
				DenseCholesky.axpy(a[i], c.mass, w * c.mass[i], 0, n);
			}
		}

		for (int i = 0; i < n; i++) {
			a[i][i] += stiffness[i];
		}
		metric = new DenseCholesky(a);
		z = new double[b.rows][];
		// Each row costs O(n^2) to solve directly, versus O(n^3) for the shared inverse.
		if (b.rows > Math.max(16, n / 32)) {
			double[][] inverse = metric.inverse();
			Parallel.range(b.rows, 4.0 * b.nonZeros() * n, r -> {
				double[] x = new double[n], y = new double[n];
				for (int k = b.start[r]; k < b.start[r + 1]; k++) {
					DenseCholesky.axpy((b.col[k] & 1) == 0 ? x : y, inverse[b.col[k] >> 1], b.val[k], 0, n);
				}
				z[r] = interleave(x, y);
			});
		} else {
			for (int r = 0; r < b.rows; r++) {
				double[] g = new double[2 * n];
				for (int k = b.start[r]; k < b.start[r + 1]; k++) {
					g[b.col[k]] += b.val[k];
				}
				z[r] = solveMetric(g);
			}
		}
		double[][] s = new double[b.rows][b.rows];
		Parallel.range(b.rows, (double) b.nonZeros() * b.rows, r -> {
			for (int q = r; q < b.rows; q++) {
				s[r][q] = b.dot(q, z[r]);
			}
		});
		schur = new DenseCholesky(s);
	}

	private static double[] interleave(double[] x, double[] y) {
		double[] r = new double[2 * x.length];
		for (int i = 0; i < x.length; i++) {
			r[2 * i] = x[i];
			r[2 * i + 1] = y[i];
		}
		return r;
	}

	private double[] solveMetric(double[] g) {
		double[] x = new double[n], y = new double[n];
		for (int i = 0; i < n; i++) {
			x[i] = g[2 * i];
			y[i] = g[2 * i + 1];
		}
		metric.solve(x);
		metric.solve(y);
		return interleave(x, y);
	}

	@Override
	public double[] gradient(double[] g) {
		double[] x = solveMetric(g);
		double[] l = b.times(x);
		schur.solve(l);
		for (int r = 0; r < b.rows; r++) {
			DenseCholesky.axpy(x, z[r], -l[r], 0, 2 * n);
		}
		return x;
	}

	@Override
	public double[] correction(double[] phi) {
		double[] l = phi.clone();
		schur.solve(l);
		double[] x = new double[2 * n];
		for (int r = 0; r < b.rows; r++) {
			DenseCholesky.axpy(x, z[r], l[r], 0, 2 * n);
		}
		return x;
	}
}
