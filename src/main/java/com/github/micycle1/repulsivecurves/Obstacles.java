package com.github.micycle1.repulsivecurves;

/**
 * Fixed things that repel the curve. Each defines a field f that blows up at the obstacle, and contributes the energy
 * {@code weight * sum_v f(p_v) m_v}, that is, f integrated along the curve. The exponent of the field is normally
 * {@code beta - alpha}, which puts it on a par with the curve's repulsion of itself.
 */
public final class Obstacles {

	private Obstacles() {
	}

	/** An infinite line through (px, py) with normal (nx, ny); f = 1 / distance^exponent. */
	public static Potential line(double px, double py, double nx, double ny, double exponent, double weight) {
		double l = Math.hypot(nx, ny), ux = nx / l, uy = ny / l;
		Power power = new Power(exponent);
		return new Field(weight) {
			@Override
			double field(double x, double y, double[] g) {
				double d = (x - px) * ux + (y - py) * uy;
				double f = 1 / power.ofSquare(d * d);
				g[0] = -exponent * f / d * ux;
				g[1] = -exponent * f / d * uy;
				g[2] = exponent * (exponent + 1) * f / (d * d);
				return f;
			}

			@Override
			public double firstContact(CurveNetwork c, double[] from, double[] to) {
				double t = Double.POSITIVE_INFINITY;
				for (int v = 0; v < c.n; v++) {
					double a = (from[2 * v] - px) * ux + (from[2 * v + 1] - py) * uy;
					double b = (to[2 * v] - px) * ux + (to[2 * v + 1] - py) * uy;
					if (a * b <= 0 && a != b) {
						t = Math.min(t, a / (a - b));
					}
				}
				return t;
			}
		};
	}

	/** A circle, which may contain the curve or be avoided by it; f = 1 / distance^exponent. */
	public static Potential circle(double cx, double cy, double radius, double exponent, double weight) {
		Power power = new Power(exponent);
		return new Field(weight) {
			@Override
			double field(double x, double y, double[] g) {
				double dx = x - cx, dy = y - cy, r = Math.sqrt(dx * dx + dy * dy);
				g[0] = g[1] = 0;
				double d = r - radius;
				double f = 1 / power.ofSquare(d * d);
				g[2] = exponent * (exponent + 1) * f / (d * d);
				if (r > 1e-9 * radius) {
					g[0] = -exponent * f / d * dx / r;
					g[1] = -exponent * f / d * dy / r;
				}
				return f;
			}

			@Override
			public double firstContact(CurveNetwork c, double[] from, double[] to) {
				double t = Double.POSITIVE_INFINITY;
				for (int v = 0; v < c.n; v++) {
					double x = from[2 * v] - cx, y = from[2 * v + 1] - cy;
					double dx = to[2 * v] - from[2 * v], dy = to[2 * v + 1] - from[2 * v + 1];
					double a = dx * dx + dy * dy, b = x * dx + y * dy, k = x * x + y * y - radius * radius;
					double disc = b * b - a * k;
					if (a > 0 && disc >= 0) {
						double s = Math.sqrt(disc);
						double t0 = (-b - s) / a, t1 = (-b + s) / a;
						if (t0 > 0) {
							t = Math.min(t, t0);
						} else if (t1 > 0) {
							t = Math.min(t, t1);
						}
					}
				}
				for (int e = 0; e < c.m; e++) {
					t = Math.min(t, edgeContact(from, to, 2 * c.edge[2 * e], 2 * c.edge[2 * e + 1]));
				}
				return t;
			}

			/**
			 * When the inside of an edge reaches the circle from outside, which it can do while both its ends stay clear. The
			 * tangent facing the nearest point of the edge separates the two until an end of the edge crosses it, so it is safe
			 * to advance to that moment and look again.
			 */
			private double edgeContact(double[] from, double[] to, int a, int b) {
				double t = 0;
				for (int i = 0; i < 100; i++) {
					double ax = from[a] + t * (to[a] - from[a]) - cx, ay = from[a + 1] + t * (to[a + 1] - from[a + 1]) - cy;
					double bx = from[b] + t * (to[b] - from[b]) - cx, by = from[b + 1] + t * (to[b + 1] - from[b + 1]) - cy;
					double ex = bx - ax, ey = by - ay, l2 = ex * ex + ey * ey;
					double s = l2 > 0 ? Math.max(0, Math.min(1, -(ax * ex + ay * ey) / l2)) : 0;
					double x = ax + s * ex, y = ay + s * ey, d = Math.sqrt(x * x + y * y);
					if (d <= radius && i == 0) {
						return Double.POSITIVE_INFINITY; // the curve is inside the circle, where only its vertices can reach it
					}
					if (d <= (1 + 1e-9) * radius && i > 0) {
						return t;
					}
					double nx = x / d, ny = y / d;
					double da = (from[a] - to[a]) * nx + (from[a + 1] - to[a + 1]) * ny;
					double db = (from[b] - to[b]) * nx + (from[b + 1] - to[b + 1]) * ny;
					double dt = Math.min(da > 0 ? Math.max(0, ax * nx + ay * ny - radius) / da : Double.POSITIVE_INFINITY,
							db > 0 ? Math.max(0, bx * nx + by * ny - radius) / db : Double.POSITIVE_INFINITY);
					t += dt;
					if (t > 1) {
						return Double.POSITIVE_INFINITY;
					}
				}
				return t;
			}
		};
	}

	/**
	 * Line segments, for instance the boundary of a polygon; f(p) is the integral of 1 / |p - q|^exponent over all points
	 * q on the segments.
	 *
	 * @param segments x0,y0,x1,y1 for each segment
	 */
	public static Potential segments(double[] segments, double exponent, double weight) {
		return new SegmentObstacle(segments, exponent, weight);
	}

	/** Integrates a point field along the curve. */
	abstract static class Field implements Potential {
		private final double weight;

		Field(double weight) {
			this.weight = weight;
		}

		/** Returns the field at a point, and writes its gradient to g[0..1] and a bound on its curvature to g[2]. */
		abstract double field(double x, double y, double[] g);

		@Override
		public double value(CurveNetwork c) {
			return evaluate(c, null, null);
		}

		@Override
		public void addGradient(CurveNetwork c, double[] gradient) {
			evaluate(c, gradient, null);
		}

		@Override
		public void addStiffness(CurveNetwork c, double[] stiffness) {
			evaluate(c, null, stiffness);
		}

		private double evaluate(CurveNetwork c, double[] gradient, double[] stiffness) {
			c.updateGeometry();
			double[] f = new double[c.n];
			Parallel.range(c.n, 500.0 * c.n, v -> {
				double[] g = new double[3];
				f[v] = field(c.xy[2 * v], c.xy[2 * v + 1], g);
				if (gradient != null) { // each vertex writes only its own entry here
					gradient[2 * v] += weight * c.mass[v] * g[0];
					gradient[2 * v + 1] += weight * c.mass[v] * g[1];
				}
				if (stiffness != null) {
					stiffness[v] += weight * c.mass[v] * g[2];
				}
			});
			double sum = 0;
			for (int v = 0; v < c.n; v++) {
				sum += c.mass[v] * f[v];
			}
			if (gradient != null) {
				for (int e = 0; e < c.m; e++) {
					int a = c.edge[2 * e], b = c.edge[2 * e + 1];
					double d = 0.5 * weight * (f[a] + f[b]);
					gradient[2 * a] -= d * c.etx[e];
					gradient[2 * a + 1] -= d * c.ety[e];
					gradient[2 * b] += d * c.etx[e];
					gradient[2 * b + 1] += d * c.ety[e];
				}
			}
			return weight * sum;
		}
	}

	/**
	 * The counterpart of the original's mesh obstacle. That one sums over mesh vertices, which is fine for a dense
	 * triangle mesh but would leave holes in the long edges of a polygon. This integrates along the edges instead,
	 * splitting each until its pieces are shorter than their distance to the curve, so there is nothing to slip through.
	 * Distant groups of edges are lumped together, as in Barnes-Hut.
	 */
	static final class SegmentObstacle extends Field {
		private static final double THETA2 = 0.25 * 0.25;
		private static final int MAX_DEPTH = 40;
		private final double[] s;
		private final int[] ends;
		private final double exponent;
		private final Power power;
		private final BodyTree tree;

		SegmentObstacle(double[] segments, double exponent, double weight) {
			super(weight);
			if (segments.length == 0 || segments.length % 4 != 0) {
				throw new IllegalArgumentException("Expected x0,y0,x1,y1 for each segment");
			}
			s = segments.clone();
			this.exponent = exponent;
			power = new Power(exponent);
			int n = s.length / 4;
			ends = new int[2 * n];
			double[] x = new double[n], y = new double[n], hx = new double[n], hy = new double[n], len = new double[n];
			for (int i = 0; i < n; i++) {
				ends[2 * i] = 2 * i;
				ends[2 * i + 1] = 2 * i + 1;
				x[i] = 0.5 * (s[4 * i] + s[4 * i + 2]);
				y[i] = 0.5 * (s[4 * i + 1] + s[4 * i + 3]);
				hx[i] = 0.5 * Math.abs(s[4 * i + 2] - s[4 * i]);
				hy[i] = 0.5 * Math.abs(s[4 * i + 3] - s[4 * i + 1]);
				len[i] = 2 * Math.hypot(hx[i], hy[i]);
			}
			tree = new BodyTree(x, y, new double[n], new double[n], len, null, hx, hy, false, 0);
		}

		@Override
		double field(double x, double y, double[] g) {
			g[0] = g[1] = g[2] = 0;
			return visit(0, x, y, g);
		}

		private double visit(int node, double x, double y, double[] g) {
			double dx = x - tree.cx[node], dy = y - tree.cy[node], r2 = dx * dx + dy * dy;
			if (tree.diagonalSquared(node) < THETA2 * r2) {
				return point(dx, dy, tree.mass[node], g);
			}
			if (tree.left[node] < 0) {
				int i = 4 * tree.perm[tree.first[node]];
				return segment(x - s[i], y - s[i + 1], x - s[i + 2], y - s[i + 3], MAX_DEPTH, g);
			}
			return visit(tree.left[node], x, y, g) + visit(tree.right[node], x, y, g);
		}

		private double point(double dx, double dy, double mass, double[] g) {
			double r2 = dx * dx + dy * dy;
			double f = mass / power.ofSquare(r2);
			g[0] -= exponent * f / r2 * dx;
			g[1] -= exponent * f / r2 * dy;
			g[2] += exponent * (exponent + 1) * f / r2;
			return f;
		}

		/** Integral over a segment whose ends are at displacements a and b from the point. */
		private double segment(double ax, double ay, double bx, double by, int depth, double[] g) {
			double ex = bx - ax, ey = by - ay, l2 = ex * ex + ey * ey;
			double t = l2 > 0 ? Math.max(0, Math.min(1, -(ax * ex + ay * ey) / l2)) : 0;
			double nx = ax + t * ex, ny = ay + t * ey;
			double mx = 0.5 * (ax + bx), my = 0.5 * (ay + by);
			if (depth == 0 || l2 <= nx * nx + ny * ny) { // three-point Gauss-Legendre
				double l = Math.sqrt(l2), q = 0.3872983346207417;
				return point(mx, my, l * 8 / 18, g) + point(mx - q * ex, my - q * ey, l * 5 / 18, g)
						+ point(mx + q * ex, my + q * ey, l * 5 / 18, g);
			}
			return segment(ax, ay, mx, my, depth - 1, g) + segment(mx, my, bx, by, depth - 1, g);
		}

		@Override
		public double firstContact(CurveNetwork c, double[] from, double[] to) {
			return Collisions.firstContact(from, to, c.edge, s, ends);
		}
	}
}
