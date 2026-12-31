package com.github.micycle1.repulsivecurves;

/** A curve given as the zero set of a signed distance, for vertices to slide along. */
public interface ImplicitCurve {

	double signedDistance(double x, double y);

	/** Writes the gradient of the distance to out[0..1]. By default, central differences. */
	default void gradient(double x, double y, double[] out) {
		double h = 1e-6 * (1 + Math.abs(x) + Math.abs(y));
		out[0] = (signedDistance(x + h, y) - signedDistance(x - h, y)) / (2 * h);
		out[1] = (signedDistance(x, y + h) - signedDistance(x, y - h)) / (2 * h);
	}

	static ImplicitCurve circle(double cx, double cy, double radius) {
		return new ImplicitCurve() {
			@Override
			public double signedDistance(double x, double y) {
				return Math.hypot(x - cx, y - cy) - radius;
			}

			@Override
			public void gradient(double x, double y, double[] out) {
				double d = Math.hypot(x - cx, y - cy);
				out[0] = d > 0 ? (x - cx) / d : 1;
				out[1] = d > 0 ? (y - cy) / d : 0;
			}
		};
	}

	/** The infinite line through (px, py) with normal (nx, ny). */
	static ImplicitCurve line(double px, double py, double nx, double ny) {
		double l = Math.hypot(nx, ny), ux = nx / l, uy = ny / l;
		return new ImplicitCurve() {
			@Override
			public double signedDistance(double x, double y) {
				return (x - px) * ux + (y - py) * uy;
			}

			@Override
			public void gradient(double x, double y, double[] out) {
				out[0] = ux;
				out[1] = uy;
			}
		};
	}

	/** The union of disjoint curves: a vertex slides along whichever is nearest. */
	static ImplicitCurve union(ImplicitCurve... curves) {
		ImplicitCurve[] all = curves.clone();
		return new ImplicitCurve() {
			private ImplicitCurve nearest(double x, double y) {
				ImplicitCurve best = all[0];
				double d = Double.POSITIVE_INFINITY;
				for (ImplicitCurve c : all) {
					double dc = Math.abs(c.signedDistance(x, y));
					if (dc < d) {
						d = dc;
						best = c;
					}
				}
				return best;
			}

			@Override
			public double signedDistance(double x, double y) {
				return nearest(x, y).signedDistance(x, y);
			}

			@Override
			public void gradient(double x, double y, double[] out) {
				nearest(x, y).gradient(x, y, out);
			}
		};
	}
}
