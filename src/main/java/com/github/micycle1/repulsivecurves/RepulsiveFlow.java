package com.github.micycle1.repulsivecurves;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * Evolves a curve to reduce its tangent-point energy, by projected gradient descent in a fractional Sobolev metric.
 * <p>
 * This class works in whatever units it is given, and like the original it has absolute tolerances that suit curves
 * about one unit in size. For geometry in pixels or metres use
 * {@link com.github.micycle1.repulsivecurves.jts.RepulsiveCurves}, which rescales.
 *
 * <pre>{@code
 * RepulsiveFlow flow = new RepulsiveFlow(CurveNetwork.loop(xy), 3, 6);
 * flow.add(Constraints.barycenter()).add(Constraints.edgeLengths()).growTo(3);
 * while (flow.growing()) { flow.step(); draw(flow.curve()); }
 * }</pre>
 */
public final class RepulsiveFlow {

	/** How to solve for the Sobolev gradient. */
	public enum Solver {
		/** Dense up to a thousand vertices, multigrid beyond. */
		AUTO,
		/** Exact; cost grows with the cube of the number of vertices. */
		DENSE,
		/** Approximate, and near-linear. */
		MULTIGRID
	}

	/** What happened in a step. */
	public enum Status {
		/** The curve moved. */
		MOVED,
		/** No acceptable step was found. This can be temporary while the curve is growing. */
		STUCK,
		/** The gradient vanished: this is (nearly) a local minimum. */
		CONVERGED
	}

	/**
	 * @param energy     total energy after the step
	 * @param stepSize   multiple of the Sobolev gradient that was taken
	 * @param violation  largest remaining constraint violation
	 * @param subdivided whether the curve was refined afterwards, so that {@link #curve()} is now a different object
	 * @param slope      differential dotted with the projected gradient before the step, used for convergence
	 */
	public record Step(int iteration, Status status, double energy, double stepSize, double violation,
			boolean subdivided, double slope) {
		/** For callers constructing a report without gradient diagnostics. */
		public Step(int iteration, Status status, double energy, double stepSize, double violation, boolean subdivided) {
			this(iteration, status, energy, stepSize, violation, subdivided, Double.NaN);
		}

		public boolean moving() {
			return status == Status.MOVED;
		}
	}

	/** 0.01f in the original. */
	private static final double ARMIJO = 0.01f;
	private static final double DEFAULT_CONSTRAINT_TOLERANCE = 1e-4;
	private static final double MIN_STEP = 1e-15;
	private static final int AUTO_DENSE_LIMIT = 1000;

	private CurveNetwork curve;
	private final TangentPointEnergy energy;
	private final List<Constraint> constraintList = new ArrayList<>();
	private final List<Potential> potentials = new ArrayList<>();
	private ConstraintSet constraints; // created on the first step

	private Solver solver = Solver.AUTO;
	private double theta = 0.25;
	private boolean collisionDetection = true;
	private double multigridTolerance = 1e-2;
	private double tolerance = DEFAULT_CONSTRAINT_TOLERANCE;
	private double convergence = 1e-4;

	private double targetLength = Double.NaN;
	private double growthRate = 0.01;
	private double growthStep, maxGrowthStep;
	private int subdivisionsLeft;
	private double initialEdgeLength;

	private int iteration;
	private double lastStepSize;

	/** Good exponents are (3, 6) and, for a softer long-range repulsion, (2, 4.5). */
	public RepulsiveFlow(CurveNetwork curve, double alpha, double beta) {
		this.curve = curve;
		this.energy = new TangentPointEnergy(alpha, beta);
	}

	/** Adds a constraint. Without any, the first step adds a fixed barycentre and fixed edge lengths. */
	public RepulsiveFlow add(Constraint c) {
		if (constraints != null) {
			throw new IllegalStateException("Constraints cannot be added once the flow has started");
		}
		constraintList.add(c);
		return this;
	}

	public RepulsiveFlow add(Potential p) {
		potentials.add(p);
		return this;
	}

	public RepulsiveFlow solver(Solver s) {
		solver = s;
		return this;
	}

	/**
	 * Sets the accuracy of the Barnes-Hut approximation of the energy; 0 evaluates it exactly. The default is 0.25.
	 */
	public RepulsiveFlow barnesHut(double theta) {
		this.theta = theta;
		return this;
	}

	/**
	 * Whether to guarantee that the curve never passes through itself or a barrier. On by default. The original relies on
	 * the energy alone to prevent this, which a large enough step can jump over.
	 */
	public RepulsiveFlow collisionDetection(boolean on) {
		collisionDetection = on;
		return this;
	}

	/** Largest constraint violation to accept, and the threshold on the squared Sobolev norm (see {@link Step#slope()}). */
	public RepulsiveFlow tolerances(double constraint, double convergence) {
		this.tolerance = constraint;
		this.convergence = convergence;
		return this;
	}

	/**
	 * Gradually scales the curve's length by the given factor, which can be less than one. Needs either
	 * {@link Constraints#edgeLengths()} or {@link Constraints#totalLength()}.
	 */
	public RepulsiveFlow growTo(double scale) {
		if (!(scale > 0)) {
			throw new IllegalArgumentException("Length scale must be positive");
		}
		targetLength = scale * curve.totalLength();
		return this;
	}

	/** Length to add in each step while growing, relative to the current length. The default is 0.01. */
	public RepulsiveFlow growthRate(double rate) {
		growthRate = rate;
		return this;
	}

	/** Allows the curve to be refined up to this many times, whenever its edges have doubled in length. */
	public RepulsiveFlow subdivisions(int limit) {
		subdivisionsLeft = limit;
		return this;
	}

	/** The current curve. Subdivision replaces this object; otherwise its positions change in place. */
	public CurveNetwork curve() {
		return curve;
	}

	/** Whether the curve is still being lengthened or shortened. */
	public boolean growing() {
		return !Double.isNaN(targetLength);
	}

	/** Total energy of the current curve, including potentials. */
	public double energy() {
		return energy(tree());
	}

	private double energy(BodyTree tree) {
		double e = energy.evaluate(curve, tree, theta, null);
		for (Potential p : potentials) {
			e += p.value(curve);
		}
		return e;
	}

	private BodyTree tree() {
		return theta > 0 ? BodyTree.ofVertices(curve) : null;
	}

	/** Takes steps until the flow converges, gets stuck five times in a row, or reaches the limit. */
	public Step run(int maxSteps) {
		int stuck = 0;
		for (int i = 0; i < maxSteps; i++) {
			Advance result = advance();
			Status status = result.status;
			stuck = status == Status.STUCK ? stuck + 1 : 0;
			if (i + 1 == maxSteps || stuck >= 5 || (status == Status.CONVERGED && !growing())) {
				// Only the returned step needs a report. Measure it before subdivision changes the curve.
				double value = result.energy;
				if (Double.isNaN(value)) {
					value = energy();
				}
				return new Step(iteration, status, value, lastStepSize, violation(), maybeSubdivide(), result.slope);
			}
			maybeSubdivide();
		}
		return null;
	}

	/** Takes one step. */
	public Step step() {
		return run(1);
	}

	// NaN means the energy at the accepted positions still needs a fresh evaluation for reporting.
	private record Advance(Status status, double energy, double slope) {
	}

	private record Projection(double step, double energy) {
	}

	private Advance advance() {
		if (constraints == null) {
			start();
		}
		iteration++;
		double[] before = curve.positions();

		// Differential of the energy.
		BodyTree tree = tree();
		double[] differential = new double[2 * curve.n];
		double initialEnergy = energy.evaluate(curve, tree, theta, differential);
		for (Potential p : potentials) {
			initialEnergy += p.value(curve);
			p.addGradient(curve, differential);
		}

		double[] stiffness = new double[curve.n];
		for (Potential p : potentials) {
			p.addStiffness(curve, stiffness);
		}

		// Its Sobolev gradient, projected onto the constraints.
		boolean dense = solver == Solver.DENSE || (solver == Solver.AUTO && curve.n <= AUTO_DENSE_LIMIT);
		MetricSolver metric = dense ? new DenseSolver(curve, constraints, energy.alpha, energy.beta, stiffness)
				: new MultigridSolver(curve, constraints, energy.alpha, energy.beta, multigridTolerance, stiffness);
		double[] gradient = metric.gradient(differential);
		double slope = MultigridSolver.dot(differential, gradient);
		if (!Double.isFinite(initialEnergy) || !Double.isFinite(slope)) {
			throw new ArithmeticException("The energy is not finite; does the curve touch itself or an obstacle?");
		}

		// We subtract the gradient, so a negative inner product would move uphill.
		// Reject that direction but still allow a pure growth correction.
		double step = slope > 0 ? lineSearch(before, differential, gradient, slope, initialEnergy, tree) : 0;
		if (step == 0) {
			Arrays.fill(gradient, 0);
		}

		// Growing raises the energy, which is accepted. The original keeps pushing its target even if the curve cannot
		// follow; here the target waits, and the curve relaxes for a step at its present length to make room.
		boolean grown = false;
		Projection projected = null;
		if (growing()) {
			double[] targets = constraints.targets();
			if (advanceLength()) {
				projected = project(before, gradient, step, 3, metric, Double.POSITIVE_INFINITY, 0, tree);
				grown = projected != null;
				if (grown) {
					growthStep = Math.min(maxGrowthStep, 1.5 * growthStep);
				} else {
					constraints.setTargets(targets);
					growthStep = Math.max(0.5 * growthStep, 1e-3 * maxGrowthStep);
				}
			}
		}
		if (!grown && step > 0) {
			projected = project(before, gradient, step, 10, metric, initialEnergy, slope, tree);
		}
		if (projected == null) {
			curve.setPositions(before);
			// The parallel exact gradient sums pairs in a different order from the value-only evaluator.
			projected = new Projection(0, tree == null ? Double.NaN : initialEnergy);
		}
		step = projected.step;
		lastStepSize = step;
		return new Advance(stepStatus(slope, convergence, step, grown), projected.energy, slope);
	}

	private void start() {
		if (constraintList.isEmpty()) {
			constraintList.add(Constraints.barycenter());
			constraintList.add(Constraints.edgeLengths());
		}
		constraints = new ConstraintSet(constraintList);
		if (growing() && !constraints.has(Constraints.EdgeLengths.class) && !constraints.has(Constraints.TotalLength.class)) {
			throw new IllegalStateException("Growing a curve needs a constraint on its edge lengths or its total length");
		}
		if (collisionDetection && Collisions.touches(curve)) {
			throw new IllegalArgumentException("The curve crosses or touches itself. In the plane, repulsion cannot undo that");
		}
		initialEdgeLength = curve.totalLength() / curve.m;
		curveReplaced();
	}

	private void curveReplaced() {
		constraints.captureTargets(curve);
		maxGrowthStep = growthRate * curve.totalLength();
		growthStep = maxGrowthStep;
	}

	/** Moves length targets one increment towards the goal. Returns whether they are still moving. */
	private boolean advanceLength() {
		if (!growing()) {
			return false;
		}
		double missing = targetLength - curve.totalLength();
		if (Math.abs(missing) <= Math.max(tolerance, 1e-6 * targetLength)) {
			targetLength = Double.NaN;
			return false;
		}
		double add = Math.copySign(Math.min(Math.abs(missing), growthStep), missing);
		constraints.shiftTargets(curve, Constraints.EdgeLengths.class, add / curve.m);
		constraints.shiftTargets(curve, Constraints.TotalLength.class, add);
		return true;
	}

	static Status stepStatus(double slope, double convergence, double step, boolean grown) {
		if (slope >= 0 && slope < convergence) {
			return Status.CONVERGED;
		}
		return step > MIN_STEP || grown ? Status.MOVED : Status.STUCK;
	}

	private void moveTo(double[] from, double[] direction, double step) {
		for (int i = 0; i < from.length; i++) {
			curve.xy[i] = from[i] - step * direction[i];
		}
		curve.touch();
	}

	/** Backtracking line search along the Sobolev gradient. Returns 0, and leaves the curve alone, if it fails. */
	private double lineSearch(double[] from, double[] differential, double[] gradient, double slope, double initialEnergy,
			BodyTree tree) {
		double norm = Math.sqrt(MultigridSolver.dot(gradient, gradient));
		if (norm < 1e-10) {
			return 0;
		}
		double step = norm > 1 ? 1 / norm : 1 / Math.sqrt(norm);
		if (lastStepSize > 1e-5) {
			step = Math.min(1.5 * lastStepSize, 4 * step);
		}
		if (collisionDetection) { // Section 5.4 of the paper: start at 2/3 of the way to the first collision
			moveTo(from, gradient, step);
			double t = firstContact(from, curve.xy);
			if (t <= 1) {
				step *= 2.0 / 3 * t;
			}
		}
		// The original's sufficient decrease condition: the decrease per unit of motion is compared with the cosine of the
		// angle between the differential and the gradient, not with the slope itself.
		double cosine = slope / (norm * Math.sqrt(MultigridSolver.dot(differential, differential)));
		while (step > MIN_STEP) {
			moveTo(from, gradient, step);
			if (tree != null) {
				tree.updateVertices(curve);
			}
			if (initialEnergy - energy(tree) >= ARMIJO * step * norm * cosine) {
				return step;
			}
			step /= 2;
		}
		moveTo(from, gradient, 0);
		return 0;
	}

	/**
	 * Returns the curve to its constraints after a step, shortening it as needed. Returns null if no step is acceptable.
	 */
	private Projection project(double[] from, double[] gradient, double step, int attempts, MetricSolver metric,
			double initialEnergy, double slope, BodyTree tree) {
		for (int attempt = 0; attempt < attempts; attempt++) {
			moveTo(from, gradient, step);
			if (restoreConstraints(metric) && !collides(from, curve.xy)) {
				if (initialEnergy == Double.POSITIVE_INFINITY) {
					return new Projection(step, Double.NaN);
				}
				double value = currentEnergy(tree);
				// Correction can undo the decrease from the preliminary line search.
				if (initialEnergy - value >= ARMIJO * step * slope) {
					// A refitted Barnes-Hut tree can differ from a fresh tree at the accepted positions.
					return new Projection(step, tree == null ? value : Double.NaN);
				}
			}
			step /= 2;
		}
		return null;
	}

	private double currentEnergy(BodyTree tree) {
		if (tree != null) {
			tree.updateVertices(curve);
		}
		return energy(tree);
	}

	/** An error that is negligible for a coarse curve can exceed the edges of a fine one, so limit it relative to them. */
	private double allowed(double limit) {
		return Math.min(limit, 2e-3 * curve.totalLength() / curve.m);
	}

	private boolean restoreConstraints(MetricSolver metric) {
		double[] residual = constraints.residual(curve);
		for (int i = 0; i < 3; i++) {
			applyCorrection(metric.correction(residual));
			residual = constraints.residual(curve);
			if (violation(residual) < allowed(tolerance)) {
				return true;
			}
		}
		// Backtrack large errors as usual. Only polish an otherwise acceptable trial
		// when the caller requested tighter constraint accuracy.
		if (tolerance >= DEFAULT_CONSTRAINT_TOLERANCE || violation(residual) >= allowed(DEFAULT_CONSTRAINT_TOLERANCE)) {
			return false;
		}
		// One minimum Euclidean norm Newton correction with the current Jacobian.
		// This leaves the Sobolev solver intact for any subsequent backtracking.
		SparseRows b = constraints.jacobian(curve);
		ConstraintGram.factor(curve, constraints, b).solve(residual);
		double[] dx = new double[curve.xy.length];
		b.addTransposeTimes(residual, 1, dx);
		applyCorrection(dx);
		return violation() < allowed(tolerance);
	}

	private void applyCorrection(double[] dx) {
		for (int i = 0; i < dx.length; i++) {
			curve.xy[i] += dx[i];
		}
		curve.touch();
	}

	private double violation() {
		return violation(constraints.residual(curve));
	}

	private static double violation(double[] residual) {
		double v = 0;
		for (double r : residual) {
			v = Double.isNaN(r) ? Double.POSITIVE_INFINITY : Math.max(v, Math.abs(r));
		}
		return v;
	}

	private boolean collides(double[] from, double[] to) {
		return collisionDetection && firstContact(from, to) <= 1;
	}

	private double firstContact(double[] from, double[] to) {
		double t = Collisions.firstContact(from, to, curve.edge);
		for (Potential p : potentials) {
			t = Math.min(t, p.firstContact(curve, from, to));
		}
		return t;
	}

	private boolean maybeSubdivide() {
		if (subdivisionsLeft <= 0 || curve.totalLength() / curve.m <= 2 * initialEdgeLength) {
			return false;
		}
		subdivisionsLeft--;
		curve = curve.subdivide();
		curveReplaced();
		return true;
	}
}
