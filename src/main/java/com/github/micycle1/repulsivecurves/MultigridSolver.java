package com.github.micycle1.repulsivecurves;

import java.util.ArrayList;
import java.util.List;

/**
 * Iterative solver for large curves: conjugate gradients, preconditioned by multigrid V-cycles over a hierarchy of
 * coarsened curves. Constraints are enforced by projecting onto their null space at every level.
 */
final class MultigridSolver implements MetricSolver {

	private static final int MAX_ITERATIONS = 20;
	private static final int SMOOTHING = 4;

	private final List<Level> levels = new ArrayList<>();
	private final DenseSolver coarsest;
	private final double tolerance;

	MultigridSolver(CurveNetwork c, ConstraintSet constraints, double alpha, double beta, double tolerance,
			double[] stiffness) {
		this.tolerance = tolerance;
		int target = Math.max(1, (int) (Math.log(c.n) / Math.log(2)) - 4);
		Level level = new Level(c, constraints, alpha, beta, stiffness);
		levels.add(level);
		while (levels.size() < target) {
			int[] keep = level.constraints.list.stream().flatMapToInt(k -> java.util.Arrays.stream(k.vertices())).toArray();
			Coarsening down = new Coarsening(level.curve, keep);
			if (down.coarse.n > 0.8 * level.curve.n) {
				break;
			}
			List<Constraint> mapped = new ArrayList<>();
			for (Constraint k : level.constraints.list) {
				mapped.add(k.renumber(down.newIndex));
			}
			level.down = down;
			level = new Level(down.coarse, new ConstraintSet(mapped), alpha, beta,
					down.restrictWeights(level.stiffness));
			levels.add(level);
		}
		coarsest = new DenseSolver(level.curve, level.constraints, alpha, beta, level.stiffness);
	}

	@Override
	public double[] gradient(double[] g) {
		return solve(levels.get(0).project(g));
	}

	@Override
	public double[] correction(double[] phi) {
		// Start from any solution of B x = phi, then remove the part of it that costs energy without need.
		Level top = levels.get(0);
		double[] y = phi.clone();
		top.gram.solve(y);
		double[] x = new double[2 * top.curve.n];
		top.b.addTransposeTimes(y, 1, x);
		double[] v = solve(top.project(top.applyMetric(x)));
		for (int i = 0; i < x.length; i++) {
			x[i] -= v[i];
		}
		return x;
	}

	/**
	 * Solves P A P x = b for b in the constraints' null space, by conjugate gradients preconditioned with V-cycles.
	 * <p>
	 * The original runs plain V-cycles until the largest entry of the residual is small. That says little about the error
	 * in the metric's own norm, which can still be 45% at that point, and which is what the line search feels.
	 */
	private double[] solve(double[] b) {
		double[] x = new double[b.length];
		double[] r = b.clone();
		double[] z = cycle(0, r, x);
		double[] p = z.clone();
		double rz = dot(r, z), stop = tolerance * tolerance * rz;
		Level top = levels.get(0);
		for (int i = 0; i < MAX_ITERATIONS && rz > stop && rz > 0; i++) {
			double[] ap = top.apply(p);
			double a = rz / dot(p, ap);
			double[] previous = r.clone();
			for (int k = 0; k < x.length; k++) {
				x[k] += a * p[k];
				r[k] -= a * ap[k];
			}
			z = cycle(0, r, new double[r.length]);
			// The smoother makes the preconditioner slightly nonlinear, hence the flexible update.
			double next = dot(r, z), beta = (next - dot(previous, z)) / rz;
			rz = next;
			for (int k = 0; k < x.length; k++) {
				p[k] = z[k] + beta * p[k];
			}
		}
		return x;
	}

	private double[] cycle(int l, double[] b, double[] x) {
		if (l == levels.size() - 1) {
			return l == 0 ? smooth(levels.get(0), b, x, SMOOTHING) : coarsest.gradient(b);
		}
		Level here = levels.get(l), below = levels.get(l + 1);
		x = smooth(here, b, x, SMOOTHING);
		double[] r = below.project(here.down.restrict(residual(here, b, x)));
		double[] coarse = cycle(l + 1, r, new double[r.length]);
		double[] dx = here.project(here.down.prolong(coarse));
		for (int i = 0; i < x.length; i++) {
			x[i] += dx[i];
		}
		return smooth(here, b, x, SMOOTHING);
	}

	/** Conjugate gradients from an initial guess. */
	private static double[] smooth(Level level, double[] b, double[] x, int iterations) {
		x = x.clone();
		double[] r = residual(level, b, x);
		double[] p = r.clone();
		double rr = dot(r, r), stop = 1e-30 * dot(b, b);
		for (int i = 0; i < iterations && rr > stop; i++) {
			double[] ap = level.apply(p);
			double pap = dot(p, ap);
			if (!(pap > 0)) {
				break;
			}
			double a = rr / pap;
			for (int k = 0; k < x.length; k++) {
				x[k] += a * p[k];
				r[k] -= a * ap[k];
			}
			double next = dot(r, r), beta = next / rr;
			rr = next;
			for (int k = 0; k < x.length; k++) {
				p[k] = r[k] + beta * p[k];
			}
		}
		return x;
	}

	private static double[] residual(Level level, double[] b, double[] x) {
		double[] r = level.apply(x);
		for (int i = 0; i < r.length; i++) {
			r[i] = b[i] - r[i];
		}
		return r;
	}

	static double dot(double[] a, double[] b) {
		double s = 0;
		for (int i = 0; i < a.length; i++) {
			s += a[i] * b[i];
		}
		return s;
	}

	private static final class Level {
		final CurveNetwork curve;
		final ConstraintSet constraints;
		final HierarchicalMetric metric;
		final SparseRows b;
		final SparseCholesky gram;
		final double[] stiffness;
		Coarsening down;

		Level(CurveNetwork curve, ConstraintSet constraints, double alpha, double beta, double[] stiffness) {
			this.curve = curve;
			this.constraints = constraints;
			this.stiffness = stiffness;
			metric = new HierarchicalMetric(curve, alpha, beta);
			if (!constraints.fixesTranslation()) {
				metric.penaliseTranslation();
			}
			b = constraints.jacobian(curve);
			gram = new SparseCholesky(b, 2 * curve.n);
		}

		/** Orthogonal projection onto the null space of the constraints: x - B^t (B B^t)^-1 B x. */
		double[] project(double[] x) {
			double[] y = b.times(x);
			gram.solve(y);
			double[] r = x.clone();
			b.addTransposeTimes(y, -1, r);
			return r;
		}

		double[] applyMetric(double[] x) {
			double[] r = new double[x.length];
			metric.apply(x, r);
			for (int i = 0; i < r.length; i++) {
				r[i] += stiffness[i >> 1] * x[i];
			}
			return r;
		}

		/** The metric restricted to the null space of the constraints. */
		double[] apply(double[] x) {
			return project(applyMetric(project(x)));
		}
	}
}
