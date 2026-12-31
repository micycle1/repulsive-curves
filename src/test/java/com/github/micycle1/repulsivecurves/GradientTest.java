package com.github.micycle1.repulsivecurves;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Random;
import java.util.function.ToDoubleFunction;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.function.Executable;

/** Checks every derivative against finite differences. */
class GradientTest {

	/** Two crossing-free arcs and a chord between junctions, plus a loose end: every kind of vertex. */
	static CurveNetwork graph() {
		double[] xy = { 0, 0, .5, .6, 1.1, .75, 1.6, .5, 2, 0, .5, -.05, 1, .1, 1.5, -.02, .6, -.7, 1.3, -.8, 2.5, .2, 3, -.1 };
		int[] e = { 0, 1, 1, 2, 2, 3, 3, 4, 0, 5, 5, 6, 6, 7, 7, 4, 0, 8, 8, 9, 9, 4, 4, 10, 10, 11 };
		return new CurveNetwork(xy, e);
	}

	static double[] numerical(CurveNetwork c, ToDoubleFunction<CurveNetwork> f) {
		double[] x = c.positions(), g = new double[x.length];
		double h = 1e-5;
		for (int i = 0; i < x.length; i++) {
			double[] y = x.clone();
			y[i] = x[i] + h;
			c.setPositions(y);
			double hi = f.applyAsDouble(c);
			y[i] = x[i] - h;
			c.setPositions(y);
			g[i] = (hi - f.applyAsDouble(c)) / (2 * h);
		}
		c.setPositions(x);
		return g;
	}

	private static void check(Potential p) {
		CurveNetwork c = graph();
		double[] g = new double[2 * c.n];
		p.addGradient(c, g);
		double err = ReferenceTest.relativeError(numerical(c, p::value), g);
		assertTrue(err < 1e-6, "relative error " + err);
	}

	@Test
	void energy() {
		for (double[] ab : new double[][] { { 3, 6 }, { 2, 4.5 }, { 2.3, 4.7 } }) {
			TangentPointEnergy e = new TangentPointEnergy(ab[0], ab[1]);
			check(new Potential() {
				@Override
				public double value(CurveNetwork c) {
					return e.value(c);
				}

				@Override
				public void addGradient(CurveNetwork c, double[] g) {
					assertEquals(e.value(c), e.addGradient(c, g), 1e-12);
				}
			});
		}
	}

	@Test
	void penalties() {
		check(Potentials.totalLength(2));
		check(Potentials.lengthDifference(3));
		check(Potentials.bending(4));
		check(Potentials.alignWith((x, y, out) -> {
			out[0] = Math.sin(y) + 1;
			out[1] = x * y;
		}, 5));
	}

	@Test
	void obstacles() {
		check(Obstacles.line(0, -2, .1, 1, 3, 2));
		check(Obstacles.circle(1, 0, 4, 3, 2));
		check(Obstacles.circle(4, 2, .5, 2.5, 2));
		// The quadrature jumps by about 1e-4 where it starts to split a segment, so keep vertices off round fractions of it.
		check(Obstacles.segments(new double[] { -1.0137, -2, 4.0291, -1.5, 4.0291, -1.5, 4, 2.0173 }, 3, 2));
	}

	@Test
	void segmentObstacleIsAnExactIntegral() {
		// The integral of (h^2 + s^2)^(-3/2) from a to b is s / (h^2 sqrt(h^2 + s^2)).
		var o = new Obstacles.SegmentObstacle(new double[] { -3, 0, 5, 0 }, 3, 1);
		for (double h : new double[] { 1e-4, .01, .3, 2, 20 }) {
			double exact = (5 / Math.hypot(h, 5) + 3 / Math.hypot(h, 3)) / (h * h);
			assertEquals(1, o.field(0, h, new double[3]) / exact, h < 10 ? 1e-3 : 2e-2);
		}
	}

	@Test
	void constraintJacobians() {
		CurveNetwork c = graph();
		Random random = new Random(1);
		ConstraintSet set = new ConstraintSet(java.util.List.of(Constraints.edgeLengths(), Constraints.totalLength(),
				Constraints.barycenter(), Constraints.pin(0, 11), Constraints.pinTangents(2, 11),
				Constraints.slideAlong(ImplicitCurve.circle(3, 3, 1), 3, 4),
				Constraints.slideAlong(ImplicitCurve.union(ImplicitCurve.line(0, 5, 1, 1), ImplicitCurve.circle(9, 9, 1)), 6)));
		set.captureTargets(c);
		double[] d = random.doubles(2 * c.n, -1, 1).toArray();
		double[] predicted = set.jacobian(c).times(d);
		double[] x = c.positions(), hi = new double[x.length], lo = new double[x.length];
		double h = 1e-6;
		for (int i = 0; i < x.length; i++) {
			hi[i] = x[i] + h * d[i];
			lo[i] = x[i] - h * d[i];
		}
		c.setPositions(hi);
		double[] a = set.residual(c);
		c.setPositions(lo);
		double[] b = set.residual(c);
		for (int r = 0; r < a.length; r++) {
			assertEquals(predicted[r], (b[r] - a[r]) / (2 * h), 1e-7, "row " + r);
		}
	}

	@Test
	void rejectsNonsense() {
		Executable[] bad = { () -> new TangentPointEnergy(3, 3), () -> new TangentPointEnergy(2, 6),
				() -> CurveNetwork.loop(0, 0, 0, 0, 1, 1), () -> CurveNetwork.loop(0, 0, 1, 1) };
		for (Executable e : bad) {
			org.junit.jupiter.api.Assertions.assertThrows(IllegalArgumentException.class, e);
		}
	}
}
