package com.github.micycle1.repulsivecurves;

import java.util.Arrays;

/**
 * The Sobolev metric as a fast matrix-vector product, for curves too large for a dense matrix. A block cluster tree
 * pairs up nodes of a bounding volume hierarchy: well-separated pairs interact through a single number, the rest edge by
 * edge.
 */
final class HierarchicalMetric {

	/**
	 * Largest ratio of a node's diagonal to its distance from another node, for the two to count as well separated. The
	 * original uses 1. At that setting the approximation error slows the flow down by more than the speed gained.
	 */
	private static final double SEPARATION = 0.25;
	/** Per edge: the derivative along the edge (a 2-vector) and the midpoint value, for each of x and y. */
	private static final int CH = 6;

	private final CurveNetwork c;
	private final BodyTree tree;
	private final Power power;
	private final double[] ones; // the kernel applied to the constant one
	// Reused by successive products on this level. Each pass overwrites every entry.
	private final double[] up, down, v, kv;
	/** Optional extra cost of translation; see {@link SobolevMetric#translationCost}. */
	private double translationCost;

	// Admissible node pairs, grouped by first node, with the kernel's high- and low-order values.
	private int[] farStart, farNode;
	private double[] farHigh, farLow;
	// Remaining edge pairs, grouped by first edge. Values include the second edge's length.
	private int[] nearStart, nearEdge;
	private double[] nearHigh, nearLow;

	HierarchicalMetric(CurveNetwork c, double alpha, double beta) {
		this.c = c;
		tree = BodyTree.ofEdges(c);
		power = new Power(SobolevMetric.exponent(alpha, beta));
		findPairs();
		up = new double[CH * tree.nodeCount];
		down = new double[up.length];
		v = new double[CH * c.m];
		kv = new double[v.length];
		ones = new double[v.length];
		Arrays.fill(v, 1);
		kernelProduct(ones);
	}

	void penaliseTranslation() {
		double[] ap = new double[2 * c.n];
		apply(c.xy, ap);
		translationCost = SobolevMetric.translationCost(c, ap);
	}

	private void findPairs() {
		IntList pairs = new IntList(), far = new IntList(), near = new IntList();
		pairs.add(0, 0);
		while (pairs.size > 0) {
			int j = pairs.a[--pairs.size], i = pairs.a[--pairs.size];
			int si = tree.size(i), sj = tree.size(j);
			if (si == 1 && sj == 1) {
				near.add(i, j);
			} else if (admissible(i, j)) {
				far.add(i, j);
			} else if (si == 1 || sj == 1 || si + sj <= 8) {
				near.add(i, j);
			} else {
				pairs.add(tree.left[i], tree.left[j]);
				// On the diagonal the two cross blocks are transposes. Visit just one of them.
				if (i != j) {
					pairs.add(tree.left[i], tree.right[j]);
				}
				pairs.add(tree.right[i], tree.left[j]);
				pairs.add(tree.right[i], tree.right[j]);
			}
		}

		buildFar(far);
		buildNear(near);
	}

	private void buildFar(IntList far) {
		farStart = new int[tree.nodeCount + 1];
		for (int k = 0; k < far.size; k++) {
			farStart[far.a[k] + 1]++;
		}
		for (int k = 0; k < tree.nodeCount; k++) {
			farStart[k + 1] += farStart[k];
		}
		farNode = new int[far.size];
		farHigh = new double[far.size];
		farLow = new double[far.size];
		int[] fill = farStart.clone();
		// Replace each node pair with its two output slots. Each parallel task owns both slots.
		for (int k = 0; k < far.size; k += 2) {
			int i = far.a[k], j = far.a[k + 1];
			int a = fill[i]++, b = fill[j]++;
			farNode[a] = j;
			farNode[b] = i;
			far.a[k] = a;
			far.a[k + 1] = b;
		}
		Parallel.range(far.size / 2, 50.0 * far.size, pair -> {
			int a = far.a[2 * pair], b = far.a[2 * pair + 1];
			int i = farNode[b], j = farNode[a];
			farHigh[a] = farHigh[b] = kernel(i, j);
			farLow[a] = farLow[b] = farHigh[a] * lowOverHigh(i, j);
		});
	}

	private void buildNear(IntList near) {
		int m = c.m;
		nearStart = new int[m + 1];
		for (int k = 0; k < near.size; k += 2) {
			int i = near.a[k], j = near.a[k + 1];
			for (int p = tree.first[i]; p < tree.last[i]; p++) {
				nearStart[tree.perm[p] + 1] += i == j ? tree.size(i) - 1 : tree.size(j);
			}
			if (i != j) {
				for (int q = tree.first[j]; q < tree.last[j]; q++) {
					nearStart[tree.perm[q] + 1] += tree.size(i);
				}
			}
		}
		for (int e = 0; e < m; e++) {
			nearStart[e + 1] += nearStart[e];
		}
		nearEdge = new int[nearStart[m]];
		nearHigh = new double[nearStart[m]];
		nearLow = new double[nearStart[m]];
		int[] fill = nearStart.clone(), slots = new int[nearEdge.length];
		int count = 0;
		for (int k = 0; k < near.size; k += 2) {
			int i = near.a[k], j = near.a[k + 1];
			for (int p = tree.first[i]; p < tree.last[i]; p++) {
				int s = tree.perm[p];
				for (int q = i == j ? p + 1 : tree.first[j]; q < tree.last[j]; q++) {
					int t = tree.perm[q], a = fill[s]++, b = fill[t]++;
					nearEdge[a] = t;
					nearEdge[b] = s;
					slots[count++] = a;
					slots[count++] = b;
				}
			}
		}
		Parallel.range(count / 2, 50.0 * count, pair -> {
			int a = slots[2 * pair], b = slots[2 * pair + 1];
			int s = nearEdge[b], t = nearEdge[a];
			if (!c.sameOrAdjacent(s, t)) {
				double dx = tree.x[s] - tree.x[t], dy = tree.y[s] - tree.y[t], r2 = dx * dx + dy * dy;
				double cs = c.etx[s] * dy - c.ety[s] * dx, ct = c.etx[t] * dy - c.ety[t] * dx;
				// The kernel is symmetric, but each direction carries the other edge's length.
				double denominator = power.ofSquare(r2), cross = cs * cs + ct * ct;
				nearHigh[a] = c.len[t] / denominator;
				nearHigh[b] = c.len[s] / denominator;
				nearLow[a] = nearHigh[a] * 0.5 * cross / (r2 * r2);
				nearLow[b] = nearHigh[b] * 0.5 * cross / (r2 * r2);
			}
		});
	}

	private boolean admissible(int i, int j) {
		if (i == j) {
			return false;
		}
		double d = Math.hypot(tree.cx[i] - tree.cx[j], tree.cy[i] - tree.cy[j]);
		double di = tree.diagonal(i), dj = tree.diagonal(j);
		return d > di / 2 && d > dj / 2 && di < SEPARATION * (d - dj / 2) && dj < SEPARATION * (d - di / 2);
	}

	private double kernel(int i, int j) {
		double dx = tree.cx[i] - tree.cx[j], dy = tree.cy[i] - tree.cy[j];
		return 1 / power.ofSquare(dx * dx + dy * dy);
	}

	/** (|T_i x d|^2 + |T_j x d|^2) / 2|d|^4, averaged over the tangents of both nodes. */
	private double lowOverHigh(int i, int j) {
		double dx = tree.cx[i] - tree.cx[j], dy = tree.cy[i] - tree.cy[j], r2 = dx * dx + dy * dy;
		double xx = tree.sxx[i] + tree.sxx[j], xy = tree.sxy[i] + tree.sxy[j], yy = tree.syy[i] + tree.syy[j];
		return 0.5 * (xx * dy * dy - 2 * xy * dx * dy + yy * dx * dx) / (r2 * r2);
	}

	/** For each edge s, the sum over t of kernel(s, t) len(t) v(t), by a pass up the tree, across, and down again. */
	private void kernelProduct(double[] out) {
		int nodes = tree.nodeCount;
		// Unroll the six channels on the serial passes up and down the tree.
		for (int k = nodes - 1; k >= 0; k--) {
			if (tree.left[k] < 0) {
				int e = tree.perm[tree.first[k]];
				int i = CH * k, j = CH * e;
				double len = c.len[e];
				up[i] = len * v[j];
				up[i + 1] = len * v[j + 1];
				up[i + 2] = len * v[j + 2];
				up[i + 3] = len * v[j + 3];
				up[i + 4] = len * v[j + 4];
				up[i + 5] = len * v[j + 5];
			} else {
				int i = CH * k, l = CH * tree.left[k], r = CH * tree.right[k];
				up[i] = up[l] + up[r];
				up[i + 1] = up[l + 1] + up[r + 1];
				up[i + 2] = up[l + 2] + up[r + 2];
				up[i + 3] = up[l + 3] + up[r + 3];
				up[i + 4] = up[l + 4] + up[r + 4];
				up[i + 5] = up[l + 5] + up[r + 5];
			}
		}
		// Far and near sums have disjoint outputs. Compute both before propagating the far sums to the leaves.
		// On coarse levels the cost of launching parallel tasks outweighs these short sums.
		double work = 12.0 * (farNode.length + nearEdge.length);
		Parallel.chunks(nodes + c.m, 64, work < 300_000 ? 0 : work, (from, to) -> {
			for (int i = from; i < Math.min(nodes, to); i++) {
				accumulate(farStart[i], farStart[i + 1], farNode, farHigh, farLow, up, down, CH * i);
			}
			for (int s = Math.max(0, from - nodes); s < to - nodes; s++) {
				accumulate(nearStart[s], nearStart[s + 1], nearEdge, nearHigh, nearLow, v, out, CH * s);
			}
		});
		for (int k = 0; k < nodes; k++) {
			if (tree.left[k] < 0) {
				int o = CH * tree.perm[tree.first[k]];
				add(out, o, down, CH * k);
			} else {
				add(down, CH * tree.left[k], down, CH * k);
				add(down, CH * tree.right[k], down, CH * k);
			}
		}
	}

	private static void add(double[] to, int i, double[] from, int j) {
		to[i] += from[j];
		to[i + 1] += from[j + 1];
		to[i + 2] += from[j + 2];
		to[i + 3] += from[j + 3];
		to[i + 4] += from[j + 4];
		to[i + 5] += from[j + 5];
	}

	private static void accumulate(int from, int to, int[] index, double[] high, double[] low, double[] in, double[] out,
			int o) {
		double a = 0, b = 0, p = 0, d = 0, e = 0, q = 0;
		for (int k = from; k < to; k++) {
			int i = CH * index[k];
			double h = high[k], l = low[k];
			a += h * in[i];
			b += h * in[i + 1];
			p += l * in[i + 2];
			d += h * in[i + 3];
			e += h * in[i + 4];
			q += l * in[i + 5];
		}
		out[o] = a;
		out[o + 1] = b;
		out[o + 2] = p;
		out[o + 3] = d;
		out[o + 4] = e;
		out[o + 5] = q;
	}

	/** Applies the metric to an interleaved vector. */
	void apply(double[] in, double[] out) {
		int m = c.m;
		for (int e = 0; e < m; e++) {
			for (int axis = 0; axis < 2; axis++) {
				double a = in[2 * c.edge[2 * e] + axis], b = in[2 * c.edge[2 * e + 1] + axis];
				double d = (b - a) / c.len[e];
				int k = CH * e + 3 * axis;
				v[k] = d * c.etx[e];
				v[k + 1] = d * c.ety[e];
				v[k + 2] = 0.5 * (a + b);
			}
		}
		kernelProduct(kv);
		Arrays.fill(out, 0);
		for (int e = 0; e < m; e++) {
			double w = 2 * c.len[e];
			for (int axis = 0; axis < 2; axis++) {
				int k = CH * e + 3 * axis;
				double hx = w * (ones[k] * v[k] - kv[k]);
				double hy = w * (ones[k + 1] * v[k + 1] - kv[k + 1]);
				double low = 0.5 * w * (ones[k + 2] * v[k + 2] - kv[k + 2]);
				double high = (hx * c.etx[e] + hy * c.ety[e]) / c.len[e];
				out[2 * c.edge[2 * e] + axis] += low - high;
				out[2 * c.edge[2 * e + 1] + axis] += low + high;
			}
		}
		if (translationCost != 0) {
			double sx = 0, sy = 0, total = c.totalLength();
			for (int i = 0; i < c.n; i++) {
				sx += c.mass[i] * in[2 * i];
				sy += c.mass[i] * in[2 * i + 1];
			}
			double w = translationCost / (total * total);
			for (int i = 0; i < c.n; i++) {
				out[2 * i] += w * c.mass[i] * sx;
				out[2 * i + 1] += w * c.mass[i] * sy;
			}
		}
	}

	private static final class IntList {
		int[] a = new int[256];
		int size;

		void add(int p, int q) {
			if (size + 2 > a.length) {
				a = Arrays.copyOf(a, 2 * a.length);
			}
			a[size++] = p;
			a[size++] = q;
		}
	}
}
