package com.github.micycle1.repulsivecurves;

/** The built-in soft penalties. For obstacles, see {@link Obstacles}. */
public final class Potentials {

	private Potentials() {
	}

	/** Penalises (or, with negative weight, rewards) length: w/2 L^2. */
	public static Potential totalLength(double weight) {
		return new Potential() {
			@Override
			public double value(CurveNetwork c) {
				double l = c.totalLength();
				return 0.5 * weight * l * l;
			}

			@Override
			public void addGradient(CurveNetwork c, double[] g) {
				addLengthGradient(c, weight * c.totalLength(), g);
			}
		};
	}

	/** Penalises unequal lengths of adjacent edges: w/2 sum (l2 - l1)^2. */
	public static Potential lengthDifference(double weight) {
		return new Potential() {
			@Override
			public double value(CurveNetwork c) {
				c.updateGeometry();
				double s = 0;
				for (int v = 0; v < c.n; v++) {
					if (c.degree(v) == 2) {
						double d = c.len[c.adjEdge[c.adjStart[v]]] - c.len[c.adjEdge[c.adjStart[v] + 1]];
						s += d * d;
					}
				}
				return 0.5 * weight * s;
			}

			@Override
			public void addGradient(CurveNetwork c, double[] g) {
				c.updateGeometry();
				for (int v = 0; v < c.n; v++) {
					if (c.degree(v) == 2) {
						int e1 = c.adjEdge[c.adjStart[v]], e2 = c.adjEdge[c.adjStart[v] + 1];
						double d = weight * (c.len[e1] - c.len[e2]);
						addEdge(c, e1, d * c.etx[e1], d * c.ety[e1], g);
						addEdge(c, e2, -d * c.etx[e2], -d * c.ety[e2], g);
					}
				}
			}
		};
	}

	/** Penalises corners: w/2 sum (1 - cos phi)^2 over the turning angles phi. */
	public static Potential bending(double weight) {
		return new Potential() {
			@Override
			public double value(CurveNetwork c) {
				c.updateGeometry();
				double s = 0;
				for (int v = 0; v < c.n; v++) {
					if (c.degree(v) == 2) {
						int e1 = c.adjEdge[c.adjStart[v]], e2 = c.adjEdge[c.adjStart[v] + 1];
						double k = 1 - (c.etx[e1] * c.etx[e2] + c.ety[e1] * c.ety[e2]);
						s += k * k;
					}
				}
				return 0.5 * weight * s;
			}

			@Override
			public void addGradient(CurveNetwork c, double[] g) {
				c.updateGeometry();
				for (int v = 0; v < c.n; v++) {
					if (c.degree(v) == 2) {
						int e1 = c.adjEdge[c.adjStart[v]], e2 = c.adjEdge[c.adjStart[v] + 1];
						double cos = c.etx[e1] * c.etx[e2] + c.ety[e1] * c.ety[e2];
						double sin = c.etx[e1] * c.ety[e2] - c.ety[e1] * c.etx[e2];
						double dPhi = weight * (1 - cos) * sin; // phi is the angle of e2 minus the angle of e1
						addEdgeAngle(c, e2, dPhi, g);
						addEdgeAngle(c, e1, -dPhi, g);
					}
				}
			}
		};
	}

	/** A planar vector field. */
	public interface VectorField {

		/** Writes the field at (x, y) to out[0..1]. */
		void sample(double x, double y, double[] out);
	}

	/** Aligns the curve with a vector field X, in either direction: w times the integral of |X x T|^2. */
	public static Potential alignWith(VectorField field, double weight) {
		return new Potential() {
			@Override
			public double value(CurveNetwork c) {
				c.updateGeometry();
				double[] f = new double[2];
				double s = 0;
				for (int e = 0; e < c.m; e++) {
					field.sample(midX(c, e), midY(c, e), f);
					double k = f[0] * c.ety[e] - f[1] * c.etx[e];
					s += c.len[e] * k * k;
				}
				return weight * s;
			}

			@Override
			public void addGradient(CurveNetwork c, double[] g) {
				c.updateGeometry();
				double[] f = new double[2], lo = new double[2], hi = new double[2];
				for (int e = 0; e < c.m; e++) {
					double x = midX(c, e), y = midY(c, e), tx = c.etx[e], ty = c.ety[e];
					field.sample(x, y, f);
					double k = f[0] * ty - f[1] * tx;
					addEdge(c, e, weight * k * k * tx, weight * k * k * ty, g);
					double a = 2 * weight * c.len[e] * k;
					addEdgeAngle(c, e, a * (f[0] * tx + f[1] * ty), g);
					double h = 1e-4 * c.len[e];
					for (int axis = 0; axis < 2; axis++) {
						field.sample(x + (axis == 0 ? h : 0), y + (axis == 1 ? h : 0), hi);
						field.sample(x - (axis == 0 ? h : 0), y - (axis == 1 ? h : 0), lo);
						double dk = ((hi[0] - lo[0]) * ty - (hi[1] - lo[1]) * tx) / (2 * h);
						g[2 * c.edge[2 * e] + axis] += 0.5 * a * dk;
						g[2 * c.edge[2 * e + 1] + axis] += 0.5 * a * dk;
					}
				}
			}
		};
	}

	private static double midX(CurveNetwork c, int e) {
		return 0.5 * (c.xy[2 * c.edge[2 * e]] + c.xy[2 * c.edge[2 * e + 1]]);
	}

	private static double midY(CurveNetwork c, int e) {
		return 0.5 * (c.xy[2 * c.edge[2 * e] + 1] + c.xy[2 * c.edge[2 * e + 1] + 1]);
	}

	/** Adds a derivative with respect to an edge vector. */
	private static void addEdge(CurveNetwork c, int e, double gx, double gy, double[] g) {
		int a = c.edge[2 * e], b = c.edge[2 * e + 1];
		g[2 * a] -= gx;
		g[2 * a + 1] -= gy;
		g[2 * b] += gx;
		g[2 * b + 1] += gy;
	}

	/** Adds a derivative with respect to an edge's direction angle. */
	private static void addEdgeAngle(CurveNetwork c, int e, double d, double[] g) {
		addEdge(c, e, -d * c.ety[e] / c.len[e], d * c.etx[e] / c.len[e], g);
	}

	static void addLengthGradient(CurveNetwork c, double scale, double[] g) {
		c.updateGeometry();
		for (int e = 0; e < c.m; e++) {
			addEdge(c, e, scale * c.etx[e], scale * c.ety[e], g);
		}
	}
}
