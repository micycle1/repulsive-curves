package com.github.micycle1.repulsivecurves;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;

/**
 * Sparse factorisation of B B^t for a constraint Jacobian B, eliminating rows in greedy minimum-degree order. For edge
 * lengths along a curve B B^t is tridiagonal, and the order leaves dense rows such as the barycentre until last.
 * Dependent rows are dropped, as in {@link DenseCholesky}.
 */
final class SparseCholesky implements ConstraintGram {

	private final int n;
	private final int[] order;
	private final int[][] below; // for each eliminated row, the rows it still couples to
	private final double[][] factor; // and the multipliers
	private final double[] pivot; // 0 if dropped

	SparseCholesky(SparseRows b, int columns) {
		n = b.rows;
		order = new int[n];
		below = new int[n][];
		factor = new double[n][];
		pivot = new double[n];

		List<Map<Integer, Double>> a = new ArrayList<>(n);
		double[] diag = new double[n];
		for (int i = 0; i < n; i++) {
			a.add(new HashMap<>());
		}
		int[] count = new int[columns + 1];
		for (int k = 0; k < b.nonZeros(); k++) {
			count[b.col[k] + 1]++;
		}
		for (int c = 0; c < columns; c++) {
			count[c + 1] += count[c];
		}
		int[] rowOf = new int[b.nonZeros()];
		double[] valOf = new double[b.nonZeros()];
		int[] fill = count.clone();
		for (int r = 0; r < n; r++) {
			for (int k = b.start[r]; k < b.start[r + 1]; k++) {
				int p = fill[b.col[k]]++;
				rowOf[p] = r;
				valOf[p] = b.val[k];
			}
		}
		for (int c = 0; c < columns; c++) {
			for (int p = count[c]; p < count[c + 1]; p++) {
				for (int q = count[c]; q < count[c + 1]; q++) {
					if (rowOf[p] == rowOf[q]) {
						diag[rowOf[p]] += valOf[p] * valOf[q];
					} else {
						a.get(rowOf[p]).merge(rowOf[q], valOf[p] * valOf[q], Double::sum);
					}
				}
			}
		}

		double[] original = diag.clone();
		PriorityQueue<long[]> queue = new PriorityQueue<>((p, q) -> Long.compare(p[0], q[0]));
		for (int i = 0; i < n; i++) {
			queue.add(new long[] { a.get(i).size(), i });
		}
		boolean[] done = new boolean[n];
		for (int step = 0; step < n;) {
			long[] next = queue.poll();
			int i = (int) next[1];
			Map<Integer, Double> row = a.get(i);
			if (done[i] || row.size() != next[0]) {
				continue; // stale entry
			}
			done[i] = true;
			order[step++] = i;
			boolean keep = diag[i] > 1e-13 * original[i];
			pivot[i] = keep ? diag[i] : 0;
			int size = row.size(), k = 0;
			below[i] = new int[size];
			factor[i] = new double[size];
			double[] value = new double[size];
			for (Map.Entry<Integer, Double> e : row.entrySet()) {
				below[i][k] = e.getKey();
				value[k] = e.getValue();
				factor[i][k] = keep ? e.getValue() / diag[i] : 0;
				k++;
			}
			for (int p = 0; p < size; p++) {
				int r = below[i][p];
				Map<Integer, Double> other = a.get(r);
				other.remove(i);
				if (keep) {
					diag[r] -= factor[i][p] * value[p];
					for (int q = 0; q < size; q++) {
						if (q != p) {
							other.merge(below[i][q], -factor[i][p] * value[q], Double::sum);
						}
					}
				}
				queue.add(new long[] { other.size(), r });
			}
			a.set(i, null);
		}
	}

	/** Solves (B B^t) x = b in place. */
	@Override
	public void solve(double[] b) {
		for (int s = 0; s < n; s++) {
			int i = order[s];
			for (int k = 0; k < below[i].length; k++) {
				b[below[i][k]] -= factor[i][k] * b[i];
			}
		}
		for (int s = n - 1; s >= 0; s--) {
			int i = order[s];
			double v = pivot[i] == 0 ? 0 : b[i] / pivot[i];
			if (pivot[i] != 0) {
				for (int k = 0; k < below[i].length; k++) {
					v -= factor[i][k] * b[below[i][k]];
				}
			}
			b[i] = v;
		}
	}
}
