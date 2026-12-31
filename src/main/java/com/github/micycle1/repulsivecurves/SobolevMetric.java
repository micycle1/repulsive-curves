package com.github.micycle1.repulsivecurves;

/**
 * The fractional Sobolev (Sobolev-Slobodeckij) inner product, as a dense matrix over vertices. Its order matches that of
 * the energy's differential, which is why descending along it makes progress at a rate independent of resolution.
 * <p>
 * It acts on each coordinate separately and identically, so in the plane one n x n matrix serves for a system with 2n
 * unknowns.
 */
final class SobolevMetric {

	private SobolevMetric() {
	}

	/** Exponent of the distance in the high-order term: 2 sigma + 1, where sigma = s - 1 and s = (beta - 1) / alpha. */
	static double exponent(double alpha, double beta) {
		return 2 * ((beta - 1) / alpha - 1) + 1;
	}

	/** The Gram matrix: high-order plus low-order term, summed over all ordered pairs of non-adjacent edges. */
	static double[][] gram(CurveNetwork c, double alpha, double beta) {
		c.updateGeometry();
		final int n = c.n, m = c.m;
		final Power power = new Power(exponent(alpha, beta));
		// Couplings between edges: high for the difference of derivatives, low for the difference of midpoint values.
		final double[][] high = new double[m][m], low = new double[m][m];
		final double[] mx = new double[m], my = new double[m];
		for (int e = 0; e < m; e++) {
			int a = c.edge[2 * e], b = c.edge[2 * e + 1];
			mx[e] = 0.5 * (c.xy[2 * a] + c.xy[2 * b]);
			my[e] = 0.5 * (c.xy[2 * a + 1] + c.xy[2 * b + 1]);
		}
		final double work = 30.0 * m * m;
		Parallel.chunks(m, 4, work, (from, to) -> {
			for (int s = from; s < to; s++) {
				for (int t = s + 1; t < m; t++) {
					if (c.sameOrAdjacent(s, t)) {
						continue;
					}
					double dx = mx[s] - mx[t], dy = my[s] - my[t], r2 = dx * dx + dy * dy;
					double cs = c.etx[s] * dy - c.ety[s] * dx, ct = c.etx[t] * dy - c.ety[t] * dx;
					// The factor of two accounts for the pairs (s, t) and (t, s).
					double w = 2 * c.len[s] * c.len[t] / power.ofSquare(r2);
					high[s][t] = w;
					low[s][t] = w * 0.5 * (cs * cs + ct * ct) / (r2 * r2);
				}
			}
		});
		Parallel.chunks(m, 32, 2.0 * m * m, (from, to) -> {
			for (int s = from; s < to; s++) {
				for (int t = 0; t < s; t++) {
					high[s][t] = high[t][s];
					low[s][t] = low[t][s];
				}
			}
		});

		final double[][] a = new double[n][n];
		Parallel.range(n, work, u -> {
			double[] row = a[u];
			for (int k = c.adjStart[u]; k < c.adjStart[u + 1]; k++) {
				int s = c.adjEdge[k];
				double[] hs = high[s], ls = low[s];
				double du = (c.edge[2 * s] == u ? -1 : 1) / c.len[s]; // derivative along s of the hat function at u
				double sumHigh = 0, sumLow = 0;
				for (int t = 0; t < m; t++) {
					double h = du * hs[t] * (c.etx[s] * c.etx[t] + c.ety[s] * c.ety[t]) / c.len[t];
					double l = 0.25 * ls[t];
					row[c.edge[2 * t]] += h - l;
					row[c.edge[2 * t + 1]] -= h + l;
					sumHigh += hs[t];
					sumLow += l;
				}
				double h = du * sumHigh / c.len[s];
				row[c.edge[2 * s]] += sumLow - h;
				row[c.edge[2 * s + 1]] += sumLow + h;
			}
		});
		return a;
	}

	/**
	 * How strongly to penalise translating the whole curve, if no constraint prevents it. The metric proper assigns
	 * translation zero cost, which leaves the step undefined under obstacles. This makes it cost as much as scaling the
	 * curve by a comparable distance.
	 *
	 * @param metricTimesPositions the metric applied to the interleaved positions
	 */
	static double translationCost(CurveNetwork c, double[] metricTimesPositions) {
		c.updateGeometry();
		double[] o = c.barycenter();
		double cost = 0, square = 0;
		for (int v = 0; v < c.n; v++) {
			double x = c.xy[2 * v] - o[0], y = c.xy[2 * v + 1] - o[1];
			cost += x * metricTimesPositions[2 * v] + y * metricTimesPositions[2 * v + 1];
			square += c.mass[v] * (x * x + y * y);
		}
		double w = cost * c.totalLength() / square;
		return w > 0 ? w : 1;
	}
}
