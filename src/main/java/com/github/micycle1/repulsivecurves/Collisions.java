package com.github.micycle1.repulsivecurves;

import java.util.Arrays;

/**
 * Continuous collision detection for line segments whose endpoints move in straight lines. In the plane, curves can
 * only pass through each other if a vertex passes through an edge, so it is enough to test those pairs.
 */
final class Collisions {

	private Collisions() {
	}

	/**
	 * The first time t in (0, 1] at which moving a curve from one set of positions to another makes it touch itself, or
	 * infinity if it does not.
	 */
	static double firstContact(double[] from, double[] to, int[] edges) {
		return new Query(from, to, from, to, edges, true).first;
	}

	/** As above, for contact between a moving curve and fixed segments. */
	static double firstContact(double[] from, double[] to, int[] edges, double[] fixed, int[] fixedEdges) {
		double t = new Query(from, to, fixed, fixed, fixedEdges, false).first;
		return Math.min(t, new Query(fixed, fixed, from, to, edges, false).first);
	}

	/** Whether a curve crosses or touches itself as it is. */
	static boolean touches(CurveNetwork c) {
		int m = c.m;
		Integer[] order = new Integer[m];
		double[] lo = new double[m], hi = new double[m];
		for (int e = 0; e < m; e++) {
			order[e] = e;
			double a = c.xy[2 * c.edge[2 * e]], b = c.xy[2 * c.edge[2 * e + 1]];
			lo[e] = Math.min(a, b);
			hi[e] = Math.max(a, b);
		}
		Arrays.sort(order, (p, q) -> Double.compare(lo[p], lo[q]));
		for (int i = 0; i < m; i++) {
			for (int j = i + 1; j < m && lo[order[j]] <= hi[order[i]]; j++) {
				if (!c.sameOrAdjacent(order[i], order[j]) && intersect(c, order[i], order[j])) {
					return true;
				}
			}
		}
		return false;
	}

	private static boolean intersect(CurveNetwork c, int e, int f) {
		double[] p = c.xy;
		int a = 2 * c.edge[2 * e], b = 2 * c.edge[2 * e + 1], u = 2 * c.edge[2 * f], v = 2 * c.edge[2 * f + 1];
		if (Math.max(p[a + 1], p[b + 1]) < Math.min(p[u + 1], p[v + 1])
				|| Math.max(p[u + 1], p[v + 1]) < Math.min(p[a + 1], p[b + 1])) {
			return false;
		}
		return side(p, a, b, u) * side(p, a, b, v) <= 0 && side(p, u, v, a) * side(p, u, v, b) <= 0;
	}

	private static double side(double[] p, int a, int b, int q) {
		return Math.signum((p[b] - p[a]) * (p[q + 1] - p[a + 1]) - (p[b + 1] - p[a + 1]) * (p[q] - p[a]));
	}

	/** Tests the vertices of one set of segments against the edges of another, using a uniform grid over the edges. */
	private static final class Query {
		private double first = Double.POSITIVE_INFINITY;

		Query(double[] p0, double[] p1, double[] q0, double[] q1, int[] edges, boolean self) {
			int n = p0.length / 2, m = edges.length / 2;
			double loX = Double.POSITIVE_INFINITY, loY = loX, hiX = -loX, hiY = -loX;
			for (int v = 0; v < n; v++) {
				loX = Math.min(loX, Math.min(p0[2 * v], p1[2 * v]));
				hiX = Math.max(hiX, Math.max(p0[2 * v], p1[2 * v]));
				loY = Math.min(loY, Math.min(p0[2 * v + 1], p1[2 * v + 1]));
				hiY = Math.max(hiY, Math.max(p0[2 * v + 1], p1[2 * v + 1]));
			}
			double w = Math.max(hiX - loX, 1e-300), h = Math.max(hiY - loY, 1e-300);
			double cell = Math.max(Math.sqrt(w * h / m), Math.max(w, h) / 1024);
			int nx = (int) (w / cell) + 1, ny = (int) (h / cell) + 1;

			// Swept bounding box of each edge, in cells.
			int[] box = new int[4 * m];
			int[] start = new int[nx * ny + 1];
			for (int e = 0; e < m; e++) {
				int a = 2 * edges[2 * e], b = 2 * edges[2 * e + 1];
				double x0 = Math.min(Math.min(q0[a], q1[a]), Math.min(q0[b], q1[b]));
				double x1 = Math.max(Math.max(q0[a], q1[a]), Math.max(q0[b], q1[b]));
				double y0 = Math.min(Math.min(q0[a + 1], q1[a + 1]), Math.min(q0[b + 1], q1[b + 1]));
				double y1 = Math.max(Math.max(q0[a + 1], q1[a + 1]), Math.max(q0[b + 1], q1[b + 1]));
				if (x1 < loX || x0 > hiX || y1 < loY || y0 > hiY) {
					box[4 * e] = 0;
					box[4 * e + 1] = -1; // empty
					continue;
				}
				box[4 * e] = clamp((x0 - loX) / cell, nx);
				box[4 * e + 1] = clamp((x1 - loX) / cell, nx);
				box[4 * e + 2] = clamp((y0 - loY) / cell, ny);
				box[4 * e + 3] = clamp((y1 - loY) / cell, ny);
				for (int i = box[4 * e]; i <= box[4 * e + 1]; i++) {
					for (int j = box[4 * e + 2]; j <= box[4 * e + 3]; j++) {
						start[j * nx + i + 1]++;
					}
				}
			}
			for (int k = 0; k < nx * ny; k++) {
				start[k + 1] += start[k];
			}
			int[] items = new int[start[nx * ny]];
			int[] fill = Arrays.copyOf(start, nx * ny);
			for (int e = 0; e < m; e++) {
				for (int i = box[4 * e]; i <= box[4 * e + 1]; i++) {
					for (int j = box[4 * e + 2]; j <= box[4 * e + 3]; j++) {
						items[fill[j * nx + i]++] = e;
					}
				}
			}

			for (int v = 0; v < n; v++) {
				int k = 2 * v;
				int i0 = clamp((Math.min(p0[k], p1[k]) - loX) / cell, nx);
				int i1 = clamp((Math.max(p0[k], p1[k]) - loX) / cell, nx);
				int j0 = clamp((Math.min(p0[k + 1], p1[k + 1]) - loY) / cell, ny);
				int j1 = clamp((Math.max(p0[k + 1], p1[k + 1]) - loY) / cell, ny);
				for (int j = j0; j <= j1; j++) {
					for (int i = i0; i <= i1; i++) {
						for (int s = start[j * nx + i]; s < start[j * nx + i + 1]; s++) {
							int a = edges[2 * items[s]], b = edges[2 * items[s] + 1];
							if (!self || (a != v && b != v)) {
								test(p0, p1, k, q0, q1, 2 * a, 2 * b);
							}
						}
					}
				}
			}
		}

		private static int clamp(double v, int n) {
			return Math.max(0, Math.min(n - 1, (int) v));
		}

		private void test(double[] p0, double[] p1, int p, double[] q0, double[] q1, int a, int b) {
			// Positions of the vertex and of b relative to a, and their velocities.
			double px = p0[p] - q0[a], py = p0[p + 1] - q0[a + 1], ex = q0[b] - q0[a], ey = q0[b + 1] - q0[a + 1];
			double dpx = p1[p] - q1[a] - px, dpy = p1[p + 1] - q1[a + 1] - py;
			double dex = q1[b] - q1[a] - ex, dey = q1[b + 1] - q1[a + 1] - ey;
			// They are collinear when A t^2 + B t + C = 0.
			double A = dex * dpy - dey * dpx;
			double B = ex * dpy - ey * dpx + dex * py - dey * px;
			double C = ex * py - ey * px;
			// Moving along a common line, they are collinear throughout and there is no root to find. Contact is then the vertex
			// reaching an end of the edge. The tolerance is for lines that are not axis-aligned, where rounding leaves a residue.
			double e2 = Math.max(ex * ex + ey * ey, (ex + dex) * (ex + dex) + (ey + dey) * (ey + dey));
			double p2 = Math.max(px * px + py * py, (px + dpx) * (px + dpx) + (py + dpy) * (py + dpy));
			if (Math.max(Math.abs(A), Math.max(Math.abs(B), Math.abs(C))) <= 1e-12 * Math.sqrt(e2 * p2)) {
				double u = px * ex + py * ey, du = dpx * ex + dpy * ey, l2 = ex * ex + ey * ey, dl2 = dex * ex + dey * ey;
				accept(-u / du, px, py, dpx, dpy, ex, ey, dex, dey);
				accept((l2 - u) / (du - dl2), px, py, dpx, dpy, ex, ey, dex, dey);
			}
			double t0, t1;
			double disc = B * B - 4 * A * C;
			if (disc < 0) {
				return;
			}
			double q = -0.5 * (B + Math.copySign(Math.sqrt(disc), B));
			t0 = A != 0 ? q / A : Double.NaN;
			t1 = q != 0 ? C / q : Double.NaN;
			if (t1 < t0 || Double.isNaN(t0)) {
				double t = t0;
				t0 = t1;
				t1 = t;
			}
			if (!accept(t0, px, py, dpx, dpy, ex, ey, dex, dey)) {
				accept(t1, px, py, dpx, dpy, ex, ey, dex, dey);
			}
		}

		private boolean accept(double t, double px, double py, double dpx, double dpy, double ex, double ey, double dex,
				double dey) {
			if (!(t > 0 && t <= 1) || t >= first) {
				return false;
			}
			double x = px + t * dpx, y = py + t * dpy, u = ex + t * dex, w = ey + t * dey;
			double s = x * u + y * w, l2 = u * u + w * w;
			if (s < -1e-9 * l2 || s > (1 + 1e-9) * l2) {
				return false;
			}
			first = t;
			return true;
		}
	}
}
