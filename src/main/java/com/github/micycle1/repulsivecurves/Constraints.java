package com.github.micycle1.repulsivecurves;

import java.util.Arrays;

/** The built-in constraints. */
public final class Constraints {

	private Constraints() {
	}

	/** Fixes the length-weighted centre of mass. */
	public static Constraint barycenter() {
		return new Barycenter();
	}

	/** Fixes the length of every edge. */
	public static Constraint edgeLengths() {
		return new EdgeLengths();
	}

	/** Fixes the total length, but lets edges stretch and shrink. */
	public static Constraint totalLength() {
		return new TotalLength();
	}

	/** Fixes the positions of the given vertices. */
	public static Constraint pin(int... vertices) {
		return new Pins(vertices);
	}

	/** Fixes the tangent directions at the given vertices, which must not be junctions. */
	public static Constraint pinTangents(int... vertices) {
		return new TangentPins(vertices);
	}

	/** Makes the given vertices slide along an implicit curve. */
	public static Constraint slideAlong(ImplicitCurve curve, int... vertices) {
		return new Slide(curve, vertices);
	}

	static final class Barycenter implements Constraint {
		@Override
		public int rows(CurveNetwork c) {
			return 2;
		}

		@Override
		public void values(CurveNetwork c, double[] out, int row) {
			System.arraycopy(c.barycenter(), 0, out, row, 2);
		}

		@Override
		public void jacobian(CurveNetwork c, Jacobian out) {
			double[] center = c.barycenter();
			double total = c.totalLength();
			for (int axis = 0; axis < 2; axis++) {
				out.row();
				for (int v = 0; v < c.n; v++) {
					double dx = axis == 0 ? c.mass[v] : 0, dy = axis == 1 ? c.mass[v] : 0;
					// Differentiating each length and the denominator gives (midpoint - center) dLength.
					for (int k = c.adjStart[v]; k < c.adjStart[v + 1]; k++) {
						int e = c.adjEdge[k], a = c.edge[2 * e], b = c.edge[2 * e + 1];
						double mid = 0.5 * (c.xy[2 * a + axis] + c.xy[2 * b + axis]);
						double w = v == a ? center[axis] - mid : mid - center[axis];
						dx += w * c.etx[e];
						dy += w * c.ety[e];
					}
					out.add(v, dx / total, dy / total);
				}
			}
		}
	}

	static final class EdgeLengths implements Constraint {
		@Override
		public int rows(CurveNetwork c) {
			return c.m;
		}

		@Override
		public void values(CurveNetwork c, double[] out, int row) {
			c.updateGeometry();
			System.arraycopy(c.len, 0, out, row, c.m);
		}

		@Override
		public void jacobian(CurveNetwork c, Jacobian out) {
			c.updateGeometry();
			for (int e = 0; e < c.m; e++) {
				out.row();
				out.add(c.edge[2 * e], -c.etx[e], -c.ety[e]);
				out.add(c.edge[2 * e + 1], c.etx[e], c.ety[e]);
			}
		}
	}

	static final class TotalLength implements Constraint {
		@Override
		public int rows(CurveNetwork c) {
			return 1;
		}

		@Override
		public void values(CurveNetwork c, double[] out, int row) {
			out[row] = c.totalLength();
		}

		@Override
		public void jacobian(CurveNetwork c, Jacobian out) {
			double[] g = new double[2 * c.n];
			Potentials.addLengthGradient(c, 1, g);
			out.row();
			for (int v = 0; v < c.n; v++) {
				out.add(v, g[2 * v], g[2 * v + 1]);
			}
		}
	}

	/** Base for constraints on a chosen set of vertices. */
	private abstract static class OnVertices implements Constraint {
		final int[] vertices;

		OnVertices(int[] vertices) {
			this.vertices = Arrays.stream(vertices).distinct().toArray();
		}

		@Override
		public int[] vertices() {
			return vertices.clone();
		}

		static int[] renumbered(int[] vertices, int[] newIndex) {
			return Arrays.stream(vertices).map(v -> newIndex[v]).filter(v -> v >= 0).toArray();
		}
	}

	static final class Pins extends OnVertices {
		Pins(int[] vertices) {
			super(vertices);
		}

		@Override
		public int rows(CurveNetwork c) {
			return 2 * vertices.length;
		}

		@Override
		public void values(CurveNetwork c, double[] out, int row) {
			for (int v : vertices) {
				out[row++] = c.xy[2 * v];
				out[row++] = c.xy[2 * v + 1];
			}
		}

		@Override
		public void jacobian(CurveNetwork c, Jacobian out) {
			for (int v : vertices) {
				out.row();
				out.add(v, 1, 0);
				out.row();
				out.add(v, 0, 1);
			}
		}

		@Override
		public Constraint renumber(int[] newIndex) {
			return new Pins(renumbered(vertices, newIndex));
		}
	}

	/**
	 * In 3D this takes three equations for the two degrees of freedom of a unit tangent, which makes the saddle point
	 * system singular. In 2D it takes one, on the angle.
	 */
	static final class TangentPins extends OnVertices {
		TangentPins(int[] vertices) {
			super(vertices);
		}

		@Override
		public int rows(CurveNetwork c) {
			return vertices.length;
		}

		@Override
		public void values(CurveNetwork c, double[] out, int row) {
			c.updateGeometry();
			for (int v : vertices) {
				if (c.degree(v) > 2) {
					throw new IllegalArgumentException("Vertex " + v + " is a junction and has no tangent");
				}
				out[row++] = Math.atan2(c.vty[v], c.vtx[v]);
			}
		}

		@Override
		public double residual(double target, double value) {
			return Math.IEEEremainder(target - value, 2 * Math.PI);
		}

		@Override
		public void jacobian(CurveNetwork c, Jacobian out) {
			c.updateGeometry();
			for (int v : vertices) {
				out.row();
				for (int k = c.adjStart[v]; k < c.adjStart[v + 1]; k++) {
					int e = c.adjEdge[k];
					double w = 1.0 / (c.degree(v) * c.len[e]);
					out.add(c.edge[2 * e], w * c.ety[e], -w * c.etx[e]);
					out.add(c.edge[2 * e + 1], -w * c.ety[e], w * c.etx[e]);
				}
			}
		}

		@Override
		public Constraint renumber(int[] newIndex) {
			return new TangentPins(renumbered(vertices, newIndex));
		}
	}

	static final class Slide extends OnVertices {
		private final ImplicitCurve curve;

		Slide(ImplicitCurve curve, int[] vertices) {
			super(vertices);
			this.curve = curve;
		}

		@Override
		public int rows(CurveNetwork c) {
			return vertices.length;
		}

		@Override
		public void values(CurveNetwork c, double[] out, int row) {
			for (int v : vertices) {
				out[row++] = curve.signedDistance(c.x(v), c.y(v));
			}
		}

		@Override
		public double target(double captured) {
			return 0;
		}

		@Override
		public void jacobian(CurveNetwork c, Jacobian out) {
			double[] g = new double[2];
			for (int v : vertices) {
				curve.gradient(c.x(v), c.y(v), g);
				out.row();
				out.add(v, g[0], g[1]);
			}
		}

		@Override
		public int[] vertices() {
			return new int[0]; // sliding vertices may be coarsened away
		}

		@Override
		public Constraint renumber(int[] newIndex) {
			return new Slide(curve, renumbered(vertices, newIndex));
		}
	}
}
