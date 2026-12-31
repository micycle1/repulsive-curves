package com.github.micycle1.repulsivecurves;

import java.util.Arrays;

/**
 * Cholesky factorisation A = U^t U of a dense symmetric positive semi-definite matrix, blocked and multi-threaded.
 * Rows that turn out to depend on earlier ones are dropped (their unknown is set to zero), so that redundant
 * constraints are harmless.
 */
final class DenseCholesky {

	private static final int BLOCK = 32;
	private static final double DEPENDENT = 1e-13;

	final int n;
	private final double[][] u;
	private final boolean[] dropped;

	/** Factorises in place; only the upper triangle of {@code a} is read. */
	DenseCholesky(double[][] a) {
		n = a.length;
		u = a;
		dropped = new boolean[n];
		double[] diag = new double[n];
		for (int i = 0; i < n; i++) {
			diag[i] = a[i][i];
		}
		for (int k0 = 0; k0 < n; k0 += BLOCK) {
			final int from = k0, to = Math.min(n, k0 + BLOCK);
			for (int k = from; k < to; k++) {
				double[] rk = u[k];
				for (int j = from; j < k; j++) {
					axpy(rk, u[j], -u[j][k], k, n);
				}
				double d = rk[k];
				if (!(d > DEPENDENT * diag[k])) {
					if (Double.isNaN(d)) {
						throw new ArithmeticException("NaN in matrix factorisation");
					}
					dropped[k] = true;
					Arrays.fill(rk, k, n, 0);
					rk[k] = 1;
				} else {
					double inv = 1 / Math.sqrt(d);
					for (int j = k; j < n; j++) {
						rk[j] *= inv;
					}
				}
			}
			int rest = n - to;
			Parallel.chunks(rest, 8, (double) rest * rest * BLOCK, (lo, hi) -> {
				for (int i = to + lo; i < to + hi; i++) {
					double[] ri = u[i];
					int k = from;
					for (; k + 4 <= to; k += 4) {
						axpy4(ri, u[k], u[k + 1], u[k + 2], u[k + 3], -u[k][i], -u[k + 1][i], -u[k + 2][i], -u[k + 3][i], i,
								n);
					}
					for (; k < to; k++) {
						axpy(ri, u[k], -u[k][i], i, n);
					}
				}
			});
		}
	}

	/** Solves A x = b in place. */
	void solve(double[] b) {
		for (int k = 0; k < n; k++) {
			if (dropped[k]) {
				b[k] = 0;
				continue;
			}
			b[k] /= u[k][k];
			axpy(b, u[k], -b[k], k + 1, n);
		}
		for (int k = n - 1; k >= 0; k--) {
			if (dropped[k]) {
				b[k] = 0;
				continue;
			}
			double[] rk = u[k];
			double s = b[k];
			for (int j = k + 1; j < n; j++) {
				s -= rk[j] * b[j];
			}
			b[k] = s / rk[k];
		}
	}

	/** The full symmetric inverse. */
	double[][] inverse() {
		double[][] x = new double[n][n];
		// Column blocks are independent. By symmetry, only the lower triangle is needed.
		Parallel.chunks(n, BLOCK, (double) n * n * n, (c0, c1) -> {
			for (int k = c0; k < n; k++) { // U^t Y = I
				double[] xk = x[k];
				int end = Math.min(k + 1, c1);
				if (k < c1) {
					xk[k] = 1;
				}
				int j = c0;
				for (; j + 4 <= k; j += 4) {
					axpy4(xk, x[j], x[j + 1], x[j + 2], x[j + 3], -u[j][k], -u[j + 1][k], -u[j + 2][k], -u[j + 3][k], c0, end);
				}
				for (; j < k; j++) {
					axpy(xk, x[j], -u[j][k], c0, end);
				}
				scale(xk, dropped[k] ? 0 : 1 / u[k][k], c0, end);
			}
			for (int k = n - 1; k >= c0; k--) { // U X = Y
				double[] xk = x[k], uk = u[k];
				int end = Math.min(k + 1, c1);
				int j = k + 1;
				for (; j + 4 <= n; j += 4) {
					axpy4(xk, x[j], x[j + 1], x[j + 2], x[j + 3], -uk[j], -uk[j + 1], -uk[j + 2], -uk[j + 3], c0, end);
				}
				for (; j < n; j++) {
					axpy(xk, x[j], -uk[j], c0, end);
				}
				scale(xk, dropped[k] ? 0 : 1 / uk[k], c0, end);
			}
		});
		for (int i = 0; i < n; i++) {
			for (int j = i + 1; j < n; j++) {
				x[i][j] = x[j][i];
			}
		}
		return x;
	}

	static void axpy(double[] y, double[] x, double a, int from, int to) {
		for (int j = from; j < to; j++) {
			y[j] += a * x[j];
		}
	}

	private static void axpy4(double[] y, double[] x0, double[] x1, double[] x2, double[] x3, double a0, double a1,
			double a2, double a3, int from, int to) {
		for (int j = from; j < to; j++) {
			y[j] += a0 * x0[j] + a1 * x1[j] + a2 * x2[j] + a3 * x3[j];
		}
	}

	private static void scale(double[] x, double a, int from, int to) {
		for (int j = from; j < to; j++) {
			x[j] *= a;
		}
	}
}
