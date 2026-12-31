package com.github.micycle1.repulsivecurves;

import java.util.Arrays;

/**
 * Bounding volume hierarchy over tangent-points (position + tangent + mass), stored in right-first preorder.
 * Each subtree occupies 2 * size - 1 consecutive slots, so a traversal can skip it without a stack.
 * <p>
 * The original splits on six axes (position and tangent in 3D); in the plane there are four. Each node also stores the
 * second moment of its tangents instead of their average. A strand and its neighbour running the other way have
 * tangents that cancel when averaged, although the kernels do not care about the sign; the moment is sign-blind.
 */
final class BodyTree {

	final int n;
	/** Input bodies; the caller may overwrite these and then call {@link #refresh()}. */
	final double[] x, y, tx, ty, bodyMass;
	/** Bodies without a well-defined tangent (junctions); null if there are none. */
	private final boolean[] noTangent;
	/** Half-extents of the bodies' bounding boxes; null for points. */
	private final double[] hx, hy;

	int nodeCount;
	/** Bodies of node k are perm[first[k] .. last[k]). */
	final int[] perm, first, last;
	/** Child nodes, or -1 for a leaf. */
	final int[] left, right;
	/** Centre of mass, total mass, and the mass of those bodies that have a tangent. */
	final double[] cx, cy, mass, tangentMass;
	/** Mean of T T^t over the node. */
	final double[] sxx, sxy, syy;
	final double[] minX, minY, maxX, maxY;
	private final double[] keys, diagonal2;

	BodyTree(double[] x, double[] y, double[] tx, double[] ty, double[] mass, boolean[] noTangent, double[] hx,
			double[] hy, boolean splitTangents, int firstAxis) {
		this.n = x.length;
		this.x = x;
		this.y = y;
		this.tx = tx;
		this.ty = ty;
		this.bodyMass = mass;
		this.noTangent = noTangent;
		this.hx = hx;
		this.hy = hy;
		int size = Math.max(1, 2 * n - 1);
		perm = new int[n];
		for (int i = 0; i < n; i++) {
			perm[i] = i;
		}
		first = new int[size];
		last = new int[size];
		left = new int[size];
		right = new int[size];
		cx = new double[size];
		cy = new double[size];
		this.mass = new double[size];
		tangentMass = new double[size];
		sxx = new double[size];
		sxy = new double[size];
		syy = new double[size];
		minX = new double[size];
		minY = new double[size];
		maxX = new double[size];
		maxY = new double[size];
		keys = new double[n];
		diagonal2 = new double[size];
		if (n > 0) {
			build(0, n, firstAxis, splitTangents ? 4 : 2);
			refresh();
		}
	}

	/** Tree over the vertices of a curve network, whose masses are dual lengths. */
	static BodyTree ofVertices(CurveNetwork c) {
		c.updateGeometry();
		double[] x = new double[c.n], y = new double[c.n];
		boolean[] junction = new boolean[c.n];
		for (int v = 0; v < c.n; v++) {
			x[v] = c.xy[2 * v];
			y[v] = c.xy[2 * v + 1];
			junction[v] = c.degree(v) > 2;
		}
		return new BodyTree(x, y, c.vtx.clone(), c.vty.clone(), c.mass.clone(), junction, null, null, true, 2);
	}

	/** Tree over the edges of a curve network, represented by their midpoints. */
	static BodyTree ofEdges(CurveNetwork c) {
		c.updateGeometry();
		double[] x = new double[c.m], y = new double[c.m];
		for (int e = 0; e < c.m; e++) {
			int a = c.edge[2 * e], b = c.edge[2 * e + 1];
			x[e] = 0.5 * (c.xy[2 * a] + c.xy[2 * b]);
			y[e] = 0.5 * (c.xy[2 * a + 1] + c.xy[2 * b + 1]);
		}
		return new BodyTree(x, y, c.etx.clone(), c.ety.clone(), c.len.clone(), null, null, null, true, 0);
	}

	/** Moves the bodies of a vertex tree to the curve's current positions, keeping the tree's structure. */
	void updateVertices(CurveNetwork c) {
		c.updateGeometry();
		for (int v = 0; v < n; v++) {
			x[v] = c.xy[2 * v];
			y[v] = c.xy[2 * v + 1];
		}
		System.arraycopy(c.vtx, 0, tx, 0, n);
		System.arraycopy(c.vty, 0, ty, 0, n);
		System.arraycopy(c.mass, 0, bodyMass, 0, n);
		refresh();
	}

	private double[] axis(int a) {
		return a == 0 ? x : a == 1 ? y : a == 2 ? tx : ty;
	}

	private int build(int lo, int hi, int axis, int axes) {
		int node = nodeCount++;
		first[node] = lo;
		last[node] = hi;
		left[node] = right[node] = -1;
		if (hi - lo <= 1) {
			return node;
		}
		int mid = -1;
		for (int k = 0; k < axes && mid < 0; k++) {
			mid = split(lo, hi, axis(axis));
			axis = (axis + 1) % axes;
		}
		if (mid < 0) { // all bodies coincide
			mid = (lo + hi) >>> 1;
		}
		right[node] = build(mid, hi, axis, axes);
		left[node] = build(lo, mid, axis, axes);
		return node;
	}

	/** Splits where the sum of squared extents of the two halves is smallest; -1 if the bodies have no extent. */
	private int split(int lo, int hi, double[] coord) {
		for (int i = lo; i < hi; i++) {
			keys[i] = coord[perm[i]];
		}
		Arrays.sort(keys, lo, hi);
		double a = keys[lo], b = keys[hi - 1], best = Double.POSITIVE_INFINITY, plane = 0;
		for (int i = lo; i < hi - 1; i++) {
			if (keys[i] < keys[i + 1]) {
				double w1 = keys[i] - a, w2 = b - keys[i + 1];
				double s = w1 * w1 + w2 * w2;
				if (s < best) {
					best = s;
					plane = keys[i];
				}
			}
		}
		if (best == Double.POSITIVE_INFINITY) {
			return -1;
		}
		int i = lo, j = hi - 1;
		while (i <= j) {
			if (coord[perm[i]] <= plane) {
				i++;
			} else {
				int t = perm[i];
				perm[i] = perm[j];
				perm[j--] = t;
			}
		}
		return i;
	}

	/** Recomputes node aggregates from the bodies, bottom-up. */
	void refresh() {
		for (int k = nodeCount - 1; k >= 0; k--) {
			if (left[k] < 0) {
				int b = perm[first[k]];
				boolean has = noTangent == null || !noTangent[b];
				cx[k] = x[b];
				cy[k] = y[b];
				mass[k] = bodyMass[b];
				tangentMass[k] = has ? bodyMass[b] : 0;
				sxx[k] = has ? tx[b] * tx[b] : 0;
				sxy[k] = has ? tx[b] * ty[b] : 0;
				syy[k] = has ? ty[b] * ty[b] : 0;
				double ex = hx == null ? 0 : hx[b], ey = hy == null ? 0 : hy[b];
				minX[k] = x[b] - ex;
				maxX[k] = x[b] + ex;
				minY[k] = y[b] - ey;
				maxY[k] = y[b] + ey;
			} else {
				int l = left[k], r = right[k];
				double ml = mass[l], mr = mass[r], mt = ml + mr;
				mass[k] = mt;
				cx[k] = (ml * cx[l] + mr * cx[r]) / mt;
				cy[k] = (ml * cy[l] + mr * cy[r]) / mt;
				double tl = tangentMass[l], tr = tangentMass[r], tt = tl + tr;
				tangentMass[k] = tt;
				double inv = tt > 0 ? 1 / tt : 0;
				sxx[k] = (tl * sxx[l] + tr * sxx[r]) * inv;
				sxy[k] = (tl * sxy[l] + tr * sxy[r]) * inv;
				syy[k] = (tl * syy[l] + tr * syy[r]) * inv;
				minX[k] = Math.min(minX[l], minX[r]);
				minY[k] = Math.min(minY[l], minY[r]);
				maxX[k] = Math.max(maxX[l], maxX[r]);
				maxY[k] = Math.max(maxY[l], maxY[r]);
			}
			double dx = maxX[k] - minX[k], dy = maxY[k] - minY[k];
			diagonal2[k] = dx * dx + dy * dy;
		}
	}

	int size(int node) {
		return last[node] - first[node];
	}

	double diagonalSquared(int node) {
		return diagonal2[node];
	}

	double diagonal(int node) {
		return Math.sqrt(diagonalSquared(node));
	}
}
