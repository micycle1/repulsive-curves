package com.github.micycle1.repulsivecurves;

/**
 * LDL^t for the default constraints on a single loop. In chain order the edge block is cyclic tridiagonal.
 * Set aside the closing edge and the two barycentre rows as a three-column border. Eliminating each edge
 * then changes only the next row and the symmetric 3 x 3 corner.
 */
final class LoopGram implements ConstraintGram {

	private final int[] row;
	private final double[] pivot, next, closing, x, y;
	private double xx, xy, yy;

	LoopGram(int n) {
		row = new int[n];
		pivot = new double[n];
		next = new double[n];
		closing = new double[n];
		x = new double[n];
		y = new double[n];
	}

	/** Decline disconnected, non-loop or nearly dependent systems so the general solver can handle them. */
	boolean factor(CurveNetwork c, SparseRows jacobian) {
		int last = row.length - 1;
		// The two barycentre rows couple both coordinates through the edge lengths.
		double[][] border = new double[2][2 * c.n];
		for (int r = 0; r < 2; r++) {
			for (int j = jacobian.start[r]; j < jacobian.start[r + 1]; j++) {
				border[r][jacobian.col[j]] = jacobian.val[j];
			}
		}
		xx = jacobian.dot(0, border[0]);
		xy = jacobian.dot(0, border[1]);
		yy = jacobian.dot(1, border[1]);
		int e = 0;
		for (int i = 0; i <= last; i++) {
			int b = c.edge[2 * e + 1];
			if (c.degree(b) != 2 || (i > 0 && e == 0)) {
				return false;
			}
			row[i] = e + 2;
			double tx = c.etx[e], ty = c.ety[e];
			pivot[i] = 2 * (tx * tx + ty * ty);
			x[i] = jacobian.dot(row[i], border[0]);
			y[i] = jacobian.dot(row[i], border[1]);

			int k = c.adjStart[b];
			e = c.adjEdge[k] == e ? c.adjEdge[k + 1] : c.adjEdge[k];
			double coupling = -(tx * c.etx[e] + ty * c.ety[e]);
			if (i == last) {
				closing[0] = coupling;
			} else if (i == last - 1) {
				closing[i] = coupling;
			} else {
				next[i] = coupling;
			}
		}
		if (e != 0) {
			return false;
		}

		double minPivot = 1e-10 * Math.max(xx, yy);
		for (int i = 0; i <= last; i++) {
			if (!(pivot[i] > 1e-10)) {
				return false;
			}
			double a = next[i], b = closing[i], u = x[i], v = y[i];
			next[i] /= pivot[i];
			closing[i] /= pivot[i];
			x[i] /= pivot[i];
			y[i] /= pivot[i];
			if (i < last - 1) {
				pivot[i + 1] -= a * next[i];
				closing[i + 1] -= a * closing[i];
				x[i + 1] -= a * x[i];
				y[i + 1] -= a * y[i];
			}
			if (i < last) {
				pivot[last] -= b * closing[i];
				x[last] -= b * x[i];
				y[last] -= b * y[i];
			}
			xx -= u * x[i];
			xy -= u * y[i];
			yy -= v * y[i];
		}
		if (!(xx > minPivot)) {
			return false;
		}
		yy -= xy * xy / xx;
		xy /= xx;
		return yy > minPivot;
	}

	@Override
	public void solve(double[] b) {
		int last = row.length - 1;
		double u = b[0], v = b[1], end = b[row[last]];
		for (int i = 0; i < last; i++) {
			double t = b[row[i]];
			if (i < last - 1) {
				b[row[i + 1]] -= next[i] * t;
			}
			end -= closing[i] * t;
			u -= x[i] * t;
			v -= y[i] * t;
		}
		u -= x[last] * end;
		v -= y[last] * end;
		b[1] = (v - xy * u) / yy;
		b[0] = u / xx - xy * b[1];
		end = end / pivot[last] - x[last] * b[0] - y[last] * b[1];
		b[row[last]] = end;
		for (int i = last - 1; i >= 0; i--) {
			b[row[i]] = b[row[i]] / pivot[i] - next[i] * b[row[i + 1]] - closing[i] * end
					- x[i] * b[0] - y[i] * b[1];
		}
	}
}
