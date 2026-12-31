package com.github.micycle1.repulsivecurves;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

import org.junit.jupiter.api.Test;

/** Checks the fast, approximate algorithms against the slow, exact ones. */
class SolverTest {

	static CurveNetwork blob(int n) {
		double[] p = new double[2 * n];
		for (int i = 0; i < n; i++) {
			double t = 2 * Math.PI * i / n, r = 1 + .35 * Math.cos(3 * t) + .12 * Math.sin(5 * t);
			p[2 * i] = 1.3 * r * Math.cos(t);
			p[2 * i + 1] = r * Math.sin(t);
		}
		return CurveNetwork.loop(p);
	}

	private static double distance(double[] a, double[] b) {
		double e = 0, s = 0;
		for (int i = 0; i < a.length; i++) {
			e += (a[i] - b[i]) * (a[i] - b[i]);
			s += a[i] * a[i];
		}
		return Math.sqrt(e / s);
	}

	private static double[] multiply(double[][] a, double[] x) {
		double[] y = new double[x.length];
		for (int i = 0; i < a.length; i++) {
			for (int j = 0; j < a.length; j++) {
				y[2 * i] += a[i][j] * x[2 * j];
				y[2 * i + 1] += a[i][j] * x[2 * j + 1];
			}
		}
		return y;
	}

	@Test
	void barnesHutApproximatesEnergyAndGradient() {
		for (CurveNetwork c : new CurveNetwork[] { blob(500), GradientTest.graph() }) {
			TangentPointEnergy e = new TangentPointEnergy(3, 6);
			double[] exact = new double[2 * c.n], fast = new double[2 * c.n], opened = new double[2 * c.n];
			double value = e.addGradient(c, exact);
			assertEquals(1, e.evaluate(c, BodyTree.ofVertices(c), .25, fast) / value, .01);
			assertTrue(distance(exact, fast) < .02);
			assertEquals(1, e.evaluate(c, BodyTree.ofVertices(c), 0, opened) / value, 1e-12);
			assertTrue(distance(exact, opened) < 1e-12);
		}
	}

	@Test
	void vertexTreeKeepsRightFirstTraversalAndRefreshesBounds() {
		CurveNetwork c = blob(137);
		BodyTree tree = BodyTree.ofVertices(c);
		double[] xy = c.positions();
		for (int i = 0; i < xy.length; i += 2) {
			xy[i] *= 1.5;
		}
		c.setPositions(xy);
		tree.updateVertices(c);
		for (int k = 0; k < tree.nodeCount; k++) {
			if (tree.left[k] >= 0) {
				assertEquals(k + 1, tree.right[k]);
				assertEquals(k + 2 * tree.size(tree.right[k]), tree.left[k]);
			}
			double dx = tree.maxX[k] - tree.minX[k], dy = tree.maxY[k] - tree.minY[k];
			assertEquals(dx * dx + dy * dy, tree.diagonalSquared(k));
		}
	}

	@Test
	void multigridScratchDoesNotAliasInputsOrPreviousResults() {
		CurveNetwork c = blob(257);
		ConstraintSet set = new ConstraintSet(List.of(Constraints.barycenter(), Constraints.edgeLengths()));
		MetricSolver solver = new MultigridSolver(c, set, 3, 6, 1e-3, new double[c.n]);
		double[] g = new Random(1).doubles(2 * c.n, -1, 1).toArray();
		double[] phi = new Random(2).doubles(set.rows(c), -1e-3, 1e-3).toArray();
		double[] originalG = g.clone(), originalPhi = phi.clone();
		double[] gradient = solver.gradient(g), expected = gradient.clone();
		solver.correction(phi);
		assertArrayEquals(expected, solver.gradient(g));
		assertArrayEquals(expected, gradient);
		assertArrayEquals(originalG, g);
		assertArrayEquals(originalPhi, phi);
	}

	@Test
	void nearPairsUseTheOppositeEdgeLengthInEachDirection() {
		// Four edges fit in one diagonal block, so all non-adjacent interactions are exact.
		CurveNetwork c = CurveNetwork.loop(0, 0, 3, 0, 2, 1, 0, 2);
		double[] x = new Random(4).doubles(2 * c.n, -1, 1).toArray(), y = new double[x.length];
		new HierarchicalMetric(c, 3, 6).apply(x, y);
		assertTrue(distance(multiply(SobolevMetric.gram(c, 3, 6), x), y) < 1e-12);
	}

	@Test
	void hierarchicalMetricIsSymmetricAcrossBlocks() {
		for (CurveNetwork c : List.of(GradientTest.graph(), blob(513))) {
			HierarchicalMetric metric = new HierarchicalMetric(c, 2, 4.5);
			Random random = new Random(5);
			double[] x = random.doubles(2 * c.n, -1, 1).toArray(), y = random.doubles(2 * c.n, -1, 1).toArray();
			double[] ax = new double[x.length], ay = new double[x.length];
			metric.apply(x, ax);
			metric.apply(y, ay);
			double lhs = MultigridSolver.dot(x, ay), rhs = MultigridSolver.dot(y, ax);
			assertEquals(lhs, rhs, 1e-12 * Math.max(1, Math.abs(lhs)));
		}
	}

	@Test
	void hierarchicalMetricApproximatesDenseMetric() {
		CurveNetwork c = blob(500);
		double[][] a = SobolevMetric.gram(c, 3, 6);
		double[] x = new Random(1).doubles(2 * c.n, -1, 1).toArray(), y = new double[2 * c.n];
		HierarchicalMetric metric = new HierarchicalMetric(c, 3, 6);
		metric.apply(x, y);
		assertTrue(distance(multiply(a, x), y) < .03);
		// A second product must not see any of the previous tree sums.
		metric.apply(new double[x.length], y);
		for (double value : y) {
			assertEquals(0, value, 0);
		}
	}

	@Test
	void loopFactorSolvesBorderedSystemInOriginalRowOrder() {
		ConstraintSet set = new ConstraintSet(List.of(Constraints.barycenter(), Constraints.edgeLengths()));
		CurveNetwork shuffled = new CurveNetwork(blob(5).positions(), new int[] { 3, 4, 1, 0, 2, 3, 0, 4, 2, 1 });
		for (CurveNetwork c : List.of(blob(3), shuffled, blob(501), new Coarsening(blob(501), new int[0]).coarse)) {
			SparseRows b = set.jacobian(c);
			ConstraintGram gram = ConstraintGram.factor(c, set, b);
			assertTrue(gram instanceof LoopGram);
			for (int seed = 0; seed < 2; seed++) {
				double[] rhs = new Random(seed).doubles(b.rows, -1, 1).toArray();
				double[] solution = rhs.clone(), x = new double[2 * c.n];
				gram.solve(solution);
				b.addTransposeTimes(solution, 1, x);
				assertTrue(distance(rhs, b.times(x)) < 1e-10);
			}
		}
	}

	@Test
	void loopFactorFallsBackForSeparateLoopsAndNearlyDependentRows() {
		ConstraintSet set = new ConstraintSet(List.of(Constraints.barycenter(), Constraints.edgeLengths()));
		CurveNetwork two = new CurveNetwork(new double[] { 0, 0, 1, 0, 0, 1, 3, 0, 4, 0, 3, 1 },
				new int[] { 0, 1, 1, 2, 2, 0, 3, 4, 4, 5, 5, 3 });
		for (CurveNetwork c : List.of(two, CurveNetwork.loop(0, 0, 1, 1e-8, 2, 0, 1, -1e-8))) {
			assertTrue(ConstraintGram.factor(c, set, set.jacobian(c)) instanceof SparseCholesky);
		}
	}

	@Test
	void multigridSearchDirectionsStayFeasibleWithRedundantRows() {
		CurveNetwork c = blob(257);
		ConstraintSet set = new ConstraintSet(List.of(Constraints.barycenter(), Constraints.edgeLengths(), Constraints.totalLength()));
		SparseRows b = set.jacobian(c);
		MetricSolver solver = new MultigridSolver(c, set, 3, 6, 1e-5, new double[c.n]);
		double[] g = new Random(1).doubles(2 * c.n, -1, 1).toArray();
		double[] x = solver.gradient(g);
		for (double error : b.times(x)) {
			assertEquals(0, error, 1e-10);
		}
		double[] rhs = b.times(g);
		assertTrue(distance(rhs, b.times(solver.correction(rhs))) < 1e-9);
	}

	@Test
	void multigridAgreesWithDenseSolver() {
		CurveNetwork c = blob(500);
		double[] g = new double[2 * c.n];
		new TangentPointEnergy(3, 6).addGradient(c, g);
		for (List<Constraint> list : List.of(List.of(Constraints.barycenter(), Constraints.edgeLengths()),
				List.of(Constraints.totalLength()), List.of(Constraints.pin(3, 77, 200), Constraints.pinTangents(3)))) {
			ConstraintSet set = new ConstraintSet(list);
			set.captureTargets(c);
			double[] stiffness = new double[c.n];
			Obstacles.circle(0, 0, 2.2, 3, 1).addStiffness(c, stiffness);
			MetricSolver dense = new DenseSolver(c, set, 3, 6, stiffness);
			MetricSolver fast = new MultigridSolver(c, set, 3, 6, 1e-3, stiffness);
			assertEquals(0, distance(dense.gradient(g), fast.gradient(g)), .02);
			double[] phi = new Random(1).doubles(set.rows(c), -1e-3, 1e-3).toArray();
			assertEquals(0, distance(dense.correction(phi), fast.correction(phi)), .02);
			double[] reached = set.jacobian(c).times(fast.correction(phi));
			assertTrue(distance(phi, reached) < 1e-9);
		}
	}

	@Test
	void denseSolverSatisfiesTheSaddlePointSystem() {
		CurveNetwork c = blob(80);
		ConstraintSet set = new ConstraintSet(List.of(Constraints.barycenter(), Constraints.edgeLengths()));
		set.captureTargets(c);
		double[] g = new double[2 * c.n];
		new TangentPointEnergy(3, 6).addGradient(c, g);
		double[] x = new DenseSolver(c, set, 3, 6, new double[c.n]).gradient(g);
		SparseRows b = set.jacobian(c);
		for (double r : b.times(x)) {
			assertEquals(0, r, 1e-12);
		}
		// g - A x must be a combination of constraint rows, so projecting those out leaves nothing.
		double[] r = multiply(SobolevMetric.gram(c, 3, 6), x);
		for (int i = 0; i < r.length; i++) {
			r[i] = g[i] - r[i];
		}
		double[] y = b.times(r);
		new SparseCholesky(b, 2 * c.n).solve(y);
		b.addTransposeTimes(y, -1, r);
		for (double v : r) {
			assertEquals(0, v, 1e-8);
		}
	}

	/** Without the walls' stiffness in the metric this takes steps of 1e-6 and goes nowhere. */
	@Test
	void compressedLineBuckles() {
		for (RepulsiveFlow.Solver solver : RepulsiveFlow.Solver.values()) {
			int n = 100;
			double[] xy = new double[2 * n];
			for (int i = 0; i < n; i++) {
				double t = i / (n - 1.0);
				xy[2 * i] = .9 * (2 * t - 1);
				xy[2 * i + 1] = .02 * Math.sin(Math.PI * t);
			}
			RepulsiveFlow flow = new RepulsiveFlow(CurveNetwork.polyline(xy), 3, 6).solver(solver)
					.add(Constraints.edgeLengths()).add(Obstacles.circle(0, 0, 1, 3, 1));
			double before = flow.energy();
			flow.run(20);
			assertTrue(flow.energy() < .7 * before, solver + ": " + flow.energy() + " from " + before);
		}
	}

	@Test
	void redundantConstraintsAreHarmless() {
		CurveNetwork c = blob(40);
		RepulsiveFlow flow = new RepulsiveFlow(c, 3, 6).add(Constraints.edgeLengths()).add(Constraints.totalLength())
				.add(Constraints.pin(0, 1));
		double before = flow.energy();
		flow.run(10);
		assertTrue(flow.energy() < before / 2);
	}

	@Test
	void uphillDirectionDoesNotSignalConvergence() {
		assertEquals(RepulsiveFlow.Status.STUCK, RepulsiveFlow.stepStatus(-1, 1e-4, 0, false));
		assertEquals(RepulsiveFlow.Status.MOVED, RepulsiveFlow.stepStatus(-1, 1e-4, 0, true));
		assertEquals(RepulsiveFlow.Status.CONVERGED, RepulsiveFlow.stepStatus(0, 1e-4, 0, false));
	}

	@Test
	void collisionTimes() {
		int[] edges = { 0, 1, 2, 3 };
		double[] from = { 0, 0, 2, 0, 1, 1, 1, 3 }, down = { 0, 0, 2, 0, 1, -1, 1, 1 }, up = { 0, 0, 2, 0, 1, 2, 1, 4 };
		assertEquals(.5, Collisions.firstContact(from, down, edges), 1e-12);
		assertEquals(Double.POSITIVE_INFINITY, Collisions.firstContact(from, up, edges));
		assertEquals(.25, Collisions.firstContact(new double[] { 0, 0, 1, 0 }, new double[] { 0, 4, 1, 4 },
				new int[] { 0, 1 }, new double[] { .5, 1, .5, 9 }, new int[] { 0, 1 }), 1e-12);
		assertFalse(Collisions.touches(blob(100)));
		assertTrue(Collisions.touches(new CurveNetwork(new double[] { 0, 0, 1, 1, 0, 1, 1, 0 }, new int[] { 0, 1, 2, 3 })));
	}

	@Test
	void collinearSegmentsDoNotSlideThroughEachOther() {
		int[] edges = { 0, 1, 2, 3 };
		for (double angle : new double[] { 0, .3, 1, 2, Math.PI / 2 }) {
			double c = Math.cos(angle), s = Math.sin(angle);
			double[] x0 = { 0, 1, 2, 3 }, x1 = { 0, 1, .5, 1.5 }, away = { 0, 1, 4, 5 };
			double[] from = new double[8], to = new double[8], apart = new double[8];
			for (int i = 0; i < 4; i++) {
				from[2 * i] = c * x0[i];
				from[2 * i + 1] = s * x0[i];
				to[2 * i] = c * x1[i];
				to[2 * i + 1] = s * x1[i];
				apart[2 * i] = c * away[i];
				apart[2 * i + 1] = s * away[i];
			}
			assertEquals(2 / 3.0, Collisions.firstContact(from, to, edges), 1e-9);
			assertEquals(Double.POSITIVE_INFINITY, Collisions.firstContact(from, apart, edges));
		}
	}

	@Test
	void edgesDoNotSweepThroughCircles() {
		CurveNetwork c = new CurveNetwork(new double[] { -2, 1.5, 2, 1.5 }, new int[] { 0, 1 });
		Potential circle = Obstacles.circle(0, 0, 1, 3, 1);
		double[] from = c.positions();
		assertEquals(1 / 6.0, circle.firstContact(c, from, new double[] { -2, -1.5, 2, -1.5 }), 1e-8);
		assertEquals(Double.POSITIVE_INFINITY, circle.firstContact(c, from, new double[] { -2, 1.1, 2, 1.1 }));
		assertEquals(Double.POSITIVE_INFINITY, circle.firstContact(c, from, new double[] { 8, 1.5, 12, 1.5 }));
		// Swinging about one end: the edge is tangent when its angle is asin(1 / 2.5).
		CurveNetwork swing = new CurveNetwork(new double[] { -2.5, 0, 2.5, 5 }, new int[] { 0, 1 });
		double contact = 1 - Math.tan(Math.asin(1 / 2.5));
		assertEquals(contact, circle.firstContact(swing, swing.positions(), new double[] { -2.5, 0, 2.5, 0 }), 1e-8);
	}

	@Test
	void subdivisionKeepsShapeAndVertexNumbers() {
		CurveNetwork c = GradientTest.graph(), s = c.subdivide();
		assertEquals(c.n + c.m, s.n);
		assertEquals(c.totalLength(), s.totalLength(), 1e-12);
		for (int v = 0; v < c.n; v++) {
			assertEquals(c.x(v), s.x(v));
			assertEquals(c.degree(v), s.degree(v));
		}
	}

	@Test
	void projectedStepRetainsSufficientDecrease() throws IOException {
		CurveNetwork c = ReferenceTest.load("nested64", "be36").curve();
		RepulsiveFlow flow = new RepulsiveFlow(c, 3, 6).barnesHut(0);
		// At step 16 the full trial loses most of its decrease during constraint correction.
		flow.run(15);
		ConstraintSet constraints = new ConstraintSet(List.of(Constraints.barycenter(), Constraints.edgeLengths()));
		double[] differential = new double[2 * c.n];
		double before = new TangentPointEnergy(3, 6).addGradient(c, differential);
		double[] gradient = new DenseSolver(c, constraints, 3, 6, new double[c.n]).gradient(differential);
		double slope = MultigridSolver.dot(differential, gradient);

		RepulsiveFlow.Step step = flow.step();
		assertTrue(step.stepSize() > 0);
		assertTrue(before - step.energy() >= 0.01f * step.stepSize() * slope);
	}

	@Test
	void exactStepReusesAcceptedEnergy() {
		class Counter implements Potential {
			final List<double[]> evaluated = new ArrayList<>();

			@Override
			public double value(CurveNetwork c) {
				evaluated.add(c.positions());
				return 1;
			}

			@Override
			public void addGradient(CurveNetwork c, double[] gradient) {
			}
		}
		Counter counter = new Counter();
		RepulsiveFlow flow = new RepulsiveFlow(blob(60), 3, 6).barnesHut(0).add(counter);
		RepulsiveFlow.Step step = flow.step();
		assertTrue(step.moving());
		double[] accepted = flow.curve().positions();
		assertEquals(1, counter.evaluated.stream().filter(x -> Arrays.equals(x, accepted)).count());
		assertEquals(flow.energy(), step.energy());
	}

	@Test
	void earlyExitReportsEnergyOfRestoredCurve() {
		for (double theta : new double[] { 0, .25 }) {
			RepulsiveFlow flow = new RepulsiveFlow(blob(150), 3, 6).barnesHut(theta).add(new Potential() {
				@Override
				public double value(CurveNetwork c) {
					return 0;
				}

				@Override
				public void addGradient(CurveNetwork c, double[] gradient) {
				}

				@Override
				public double firstContact(CurveNetwork c, double[] from, double[] to) {
					return 0;
				}
			}).tolerances(1e-4, 0);
			RepulsiveFlow.Step last = flow.run(10);
			assertEquals(5, last.iteration());
			assertEquals(RepulsiveFlow.Status.STUCK, last.status());
			assertTrue(last.slope() > 0);
			assertEquals(flow.energy(), last.energy());
		}
	}

	@Test
	void batchedFlowReportsTheSameLastStep() {
		for (double theta : new double[] { 0, .25 }) {
			RepulsiveFlow batch = new RepulsiveFlow(blob(80), 3, 6).barnesHut(theta).growTo(1.2);
			RepulsiveFlow single = new RepulsiveFlow(blob(80), 3, 6).barnesHut(theta).growTo(1.2);
			RepulsiveFlow.Step last = batch.run(5);
			assertEquals(5, last.iteration());
			for (int i = 1; i < last.iteration(); i++) {
				single.step();
			}
			assertEquals(single.step(), last);
			assertArrayEquals(single.curve().positions(), batch.curve().positions());
			assertEquals(batch.energy(), last.energy());
		}
	}

	@Test
	void strictProjectionKeepsUpWithGrowth() throws IOException {
		for (RepulsiveFlow.Solver solver : List.of(RepulsiveFlow.Solver.DENSE, RepulsiveFlow.Solver.MULTIGRID)) {
			CurveNetwork c = ReferenceTest.load("open50", "be36").curve();
			double length = c.totalLength();
			RepulsiveFlow flow = new RepulsiveFlow(c, 3, 6).solver(solver).barnesHut(0)
					.tolerances(1e-9, 1e-4).growTo(2).growthRate(.08);
			for (int i = 0; i < 20 && flow.growing(); i++) {
				assertTrue(flow.step().violation() < 1e-9);
			}
			assertFalse(flow.growing());
			assertEquals(2, c.totalLength() / length, 3e-6);
		}
	}

	@Test
	void growsAndSubdivides() {
		RepulsiveFlow flow = new RepulsiveFlow(blob(60), 3, 6).add(Constraints.barycenter()).add(Constraints.edgeLengths())
				.growTo(2.5).growthRate(.03).subdivisions(1);
		CurveNetwork original = flow.curve();
		double length = original.totalLength();
		for (int i = 0; i < 300 && flow.growing(); i++) {
			flow.step();
		}
		assertFalse(flow.growing());
		assertEquals(2.5, flow.curve().totalLength() / length, 1e-2);
		assertNotEquals(original.vertexCount(), flow.curve().vertexCount());
	}
}
