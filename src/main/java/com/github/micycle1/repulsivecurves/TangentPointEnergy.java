package com.github.micycle1.repulsivecurves;

/**
 * The discrete tangent-point energy
 * 
 * <pre>
 * E = sum_{i != j} |T_i x (p_i - p_j)|^alpha / |p_i - p_j|^beta * m_i * m_j
 * </pre>
 * 
 * over all ordered pairs of vertices, where T is the vertex tangent and m the dual length.
 * <p>
 * This is where the plane pays off. In 3D the numerator is the length of a displacement projected onto the normal
 * plane; here it is a scalar cross product. In 3D differentiating the tangent takes a 3x3 Jacobian per vertex pair;
 * here a tangent is just an angle, and the angle at a vertex is the mean of its two edge angles. So each pair only
 * contributes derivatives with respect to a position, an angle and a mass, and one final pass over the edges turns
 * angle and mass derivatives into positions. The result is the same gradient.
 */
public final class TangentPointEnergy {

	/** Below this, a displacement counts as parallel to the tangent. Same cutoff as the original. */
	private static final double PARALLEL_EPS2 = 1e-20;
	private static final ThreadLocal<int[]> STACK = ThreadLocal.withInitial(() -> new int[64]);

	final double alpha, beta;
	private final Power powAlpha, powBeta;

	/** The energy is well-behaved for alpha + 1 < beta < 2 alpha + 1. Good choices are (3, 6) and (2, 4.5). */
	public TangentPointEnergy(double alpha, double beta) {
		// The metric has order 2s with s = (beta - 1) / alpha, and is only meaningful for 1 < s < 2.
		double s = (beta - 1) / alpha;
		if (!(alpha >= 1) || !(s > 1 && s < 2)) {
			throw new IllegalArgumentException(
					"Need alpha >= 1 and 1 < (beta - 1) / alpha < 2, got alpha=" + alpha + ", beta=" + beta);
		}
		this.alpha = alpha;
		this.beta = beta;
		powAlpha = new Power(alpha);
		powBeta = new Power(beta);
	}

	/** Exact energy, by direct summation over all pairs. */
	public double value(CurveNetwork c) {
		return evaluate(c, null, 0, null);
	}

	/** Adds the exact gradient to {@code gradient} (interleaved, one 2-vector per vertex) and returns the energy. */
	public double addGradient(CurveNetwork c, double[] gradient) {
		return evaluate(c, null, 0, gradient);
	}

	/**
	 * Evaluates the energy and, if gradient is non-null, adds its gradient. Uses Barnes-Hut if given a vertex tree: a
	 * node acts as one body when its diagonal is less than theta times its distance.
	 */
	double evaluate(CurveNetwork c, BodyTree tree, double theta, double[] gradient) {
		c.updateGeometry();
		final int n = c.n;
		final double[] energy = new double[n];
		final double[] dPos = gradient == null ? null : new double[2 * n];
		final double[] dAngle = gradient == null ? null : new double[n];
		final double[] dMass = gradient == null ? null : new double[n];

		double work = tree == null ? 20.0 * n * n : 2000.0 * n;
		Accumulator[] pairs = tree == null && gradient != null ? exactGradient(c, work) : null;
		Parallel.range(n, work, i -> {
			Accumulator a;
			if (pairs != null) {
				a = pairs[i];
			} else if (tree == null) {
				a = new Accumulator(c, i, false);
				for (int j = 0; j < n; j++) {
					if (j != i) {
						a.addVertex(j);
					}
				}
			} else {
				a = new Accumulator(c, i, gradient != null);
				a.traverse(tree, theta * theta);
			}
			double mi = c.mass[i];
			energy[i] = mi * a.energy;
			if (dPos != null) {
				dPos[2 * i] = mi * a.gx;
				dPos[2 * i + 1] = mi * a.gy;
				dAngle[i] = mi * a.gAngle;
				dMass[i] = a.gMass;
			}
		});

		double sum = 0;
		for (double e : energy) {
			sum += e;
		}
		if (gradient != null) {
			for (int k = 0; k < 2 * n; k++) {
				gradient[k] += dPos[k];
			}
			for (int e = 0; e < c.m; e++) {
				int a = c.edge[2 * e], b = c.edge[2 * e + 1];
				// Vertex mass is half the sum of its edge lengths; vertex angle is the mean of its edge angles.
				double dLen = 0.5 * (dMass[a] + dMass[b]);
				double dAng = (dAngle[a] / c.degree(a) + dAngle[b] / c.degree(b)) / c.len[e];
				double tx = c.etx[e], ty = c.ety[e];
				double gx = dLen * tx - dAng * ty, gy = dLen * ty + dAng * tx;
				gradient[2 * b] += gx;
				gradient[2 * b + 1] += gy;
				gradient[2 * a] -= gx;
				gradient[2 * a + 1] -= gy;
			}
		}
		return sum;
	}

	/** Visit each unordered pair once. Interleave rows to balance the triangular loop across private sums. */
	private Accumulator[] exactGradient(CurveNetwork c, double work) {
		int parts = Math.min(Runtime.getRuntime().availableProcessors(), Math.min(16, 1 + c.n / 128));
		Accumulator[][] sums = new Accumulator[parts][c.n];
		Parallel.range(parts, work, part -> {
			Accumulator[] row = sums[part];
			for (int i = 0; i < c.n; i++) {
				row[i] = new Accumulator(c, i, true);
			}
			for (int i = part; i < c.n; i += parts) {
				for (int j = i + 1; j < c.n; j++) {
					row[i].addPair(row[j]);
				}
			}
		});
		for (int part = 1; part < parts; part++) {
			for (int i = 0; i < c.n; i++) {
				Accumulator a = sums[0][i], b = sums[part][i];
				a.energy += b.energy;
				a.gx += b.gx;
				a.gy += b.gy;
				a.gAngle += b.gAngle;
				a.gMass += b.gMass;
			}
		}
		return sums[0];
	}

	/**
	 * Collects everything that depends on vertex i: the kernel K(i, j) with i's tangent, and, for gradients only, the
	 * derivative with respect to p_i and m_i of the reversed kernel K(j, i). Excludes the common factor m_i.
	 */
	private final class Accumulator {
		final CurveNetwork c;
		final int i;
		final double px, py, tx, ty;
		final boolean smooth; // junctions have no tangent, hence only act as targets
		final boolean gradient;
		double energy, gx, gy, gAngle, gMass;

		Accumulator(CurveNetwork c, int i, boolean gradient) {
			this.c = c;
			this.i = i;
			this.gradient = gradient;
			px = c.xy[2 * i];
			py = c.xy[2 * i + 1];
			tx = c.vtx[i];
			ty = c.vty[i];
			smooth = c.degree(i) <= 2;
		}

		void traverse(BodyTree t, double theta2) {
			int[] stack = STACK.get();
			int top = 0;
			stack[top++] = 0;
			while (top > 0) {
				int k = stack[--top];
				if (t.left[k] < 0) {
					int j = t.perm[t.first[k]];
					if (j != i) {
						addVertex(j);
					}
					continue;
				}
				double dx = px - t.cx[k], dy = py - t.cy[k];
				double r2 = dx * dx + dy * dy;
				if (t.diagonalSquared(k) < theta2 * r2) {
					double denominator = powBeta.ofSquare(r2);
					addForward(dx, dy, r2, denominator, t.mass[k], null);
					if (gradient && t.tangentMass[k] > 0) {
						addReverse(dx, dy, r2, denominator, t.tangentMass[k], t.sxx[k], t.sxy[k], t.syy[k]);
					}
				} else {
					if (top + 2 > stack.length) {
						stack = java.util.Arrays.copyOf(stack, 2 * stack.length);
						STACK.set(stack);
					}
					stack[top++] = t.left[k];
					stack[top++] = t.right[k];
				}
			}
		}

		void addPair(Accumulator other) {
			double dx = px - other.px, dy = py - other.py;
			double r2 = dx * dx + dy * dy, denominator = powBeta.ofSquare(r2);
			addForward(dx, dy, r2, denominator, c.mass[other.i], other);
			other.addForward(-dx, -dy, r2, denominator, c.mass[i], this);
		}

		void addVertex(int j) {
			double dx = px - c.xy[2 * j], dy = py - c.xy[2 * j + 1];
			double r2 = dx * dx + dy * dy;
			double mj = c.mass[j];
			double denominator = powBeta.ofSquare(r2);
			addForward(dx, dy, r2, denominator, mj, null);
			if (gradient && c.degree(j) <= 2) {
				double ux = c.vtx[j], uy = c.vty[j];
				// For a single tangent, use the cross product directly to avoid cancellation in q.
				double cross = ux * dy - uy * dx;
				addPosition(dx, dy, r2, ux, uy, cross, mj * powAlpha.ofSquare(cross * cross) / denominator, false);
			}
		}

		/** K(i, j) = |T_i x d|^alpha / |d|^beta with d = p_i - p_j. */
		private void addForward(double dx, double dy, double r2, double denominator, double mj, Accumulator other) {
			if (!smooth) {
				return;
			}
			double cross = tx * dy - ty * dx;
			double numerator = powAlpha.ofSquare(cross * cross);
			double k = mj * numerator / denominator;
			energy += k;
			if (gradient) {
				addPosition(dx, dy, r2, tx, ty, cross, k, true);
				if (other != null) {
					// The target sees the opposite displacement and no derivative of its own tangent.
					other.addPosition(-dx, -dy, r2, tx, ty, -cross, c.mass[i] * numerator / denominator, false);
				}
			}
		}

		private void addPosition(double dx, double dy, double r2, double ux, double uy, double cross, double k,
				boolean forward) {
			gMass += k;
			double b = -beta * k / r2;
			gx += b * dx;
			gy += b * dy;
			if (cross * cross > PARALLEL_EPS2) {
				double a = alpha * k / cross;
				gx -= a * uy;
				gy += a * ux;
				if (forward) {
					gAngle -= a * (tx * dx + ty * dy);
				}
			}
		}

		/** K(j, i) = q(d)^(alpha/2) / |d|^beta, where q is the mean of (T_j x d)^2 over the body j. */
		private void addReverse(double dx, double dy, double r2, double denominator, double mj, double sxx, double sxy,
				double syy) {
			double qx = syy * dx - sxy * dy, qy = sxx * dy - sxy * dx;
			double q = qx * dx + qy * dy;
			if (q <= 0) {
				return;
			}
			double k = mj * powAlpha.ofSquare(q) / denominator;
			gMass += k;
			double b = -beta * k / r2;
			gx += b * dx;
			gy += b * dy;
			if (q > PARALLEL_EPS2) {
				double a = alpha * k / q;
				gx += a * qx;
				gy += a * qy;
			}
		}
	}
}
