package com.github.micycle1.repulsivecurves;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.Map;
import java.util.Scanner;
import java.util.stream.IntStream;

import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

/**
 * Compares the port with the original C++, run on the same planar curves embedded at z = 0. See the README for how the
 * reference files were made.
 */
class ReferenceTest {

	record Reference(CurveNetwork curve, Map<String, double[]> values) {
	}

	static Reference load(String shape, String run) throws IOException {
		CurveNetwork curve;
		try (Scanner in = open(shape + ".in")) {
			int n = in.nextInt(), m = in.nextInt();
			double[] xy = IntStream.range(0, 2 * n).mapToDouble(i -> Double.parseDouble(in.next())).toArray();
			int[] edges = IntStream.range(0, 2 * m).map(i -> in.nextInt()).toArray();
			curve = new CurveNetwork(xy, edges);
		}
		Map<String, double[]> values = new HashMap<>();
		try (Scanner in = open(shape + "-" + run + ".txt")) {
			while (in.hasNext()) {
				String name = in.next();
				int size = 1;
				if (!name.toLowerCase().contains("energy") && !name.equals("maxAbsZ")) {
					size = in.nextInt() * in.nextInt();
				}
				double[] v = new double[size];
				for (int i = 0; i < size; i++) {
					v[i] = Double.parseDouble(in.next());
				}
				values.put(name, v);
			}
		}
		return new Reference(curve, values);
	}

	// The C++ trajectories use a frozen-mass derivative. Keep that approximation confined to the parity test.
	private static final class OriginalBarycenter implements Constraint {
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
			double length = c.totalLength();
			for (int axis = 0; axis < 2; axis++) {
				out.row();
				for (int v = 0; v < c.n; v++) {
					double w = c.mass[v] / length;
					out.add(v, axis == 0 ? w : 0, axis == 1 ? w : 0);
				}
			}
		}
	}

	@ParameterizedTest
	@CsvSource({ "blob60, be36, 3, 6", "blob60, bt245, 2, 4.5", "blob60, grow, 3, 6",
			"nested64, be36, 3, 6", "open50, be36, 3, 6", "theta47, be36, 3, 6" })
	void exactBarycenterRemainsFeasible(String shape, String run, double alpha, double beta) throws IOException {
		CurveNetwork c = load(shape, run).curve;
		double[] center = c.barycenter();
		RepulsiveFlow flow = new RepulsiveFlow(c, alpha, beta).solver(RepulsiveFlow.Solver.DENSE).barnesHut(0)
				.collisionDetection(false).add(Constraints.barycenter())
				.add(run.equals("bt245") ? Constraints.totalLength() : Constraints.edgeLengths());
		if (run.equals("grow")) {
			flow.growTo(1.5);
		}
		for (int i = 1; i <= 10; i++) {
			RepulsiveFlow.Step step = flow.step();
			assertTrue(step.violation() <= 1e-4);
			assertTrue(step.status() != RepulsiveFlow.Status.STUCK);
			assertEquals(center[0], c.barycenter()[0], 1e-4);
			assertEquals(center[1], c.barycenter()[1], 1e-4);
			if (System.getProperty("verbose") != null) {
				System.out.printf("exact %s-%s %d energy %.12g violation %.3g%n", shape, run, i, step.energy(), step.violation());
			}
		}
	}

	private static Scanner open(String name) {
		InputStream in = ReferenceTest.class.getResourceAsStream("/reference/" + name);
		return new Scanner(in, StandardCharsets.UTF_8);
	}

	static double relativeError(double[] expected, double[] actual) {
		assertEquals(expected.length, actual.length);
		double e = 0, s = 0;
		for (int i = 0; i < expected.length; i++) {
			e = Math.max(e, Math.abs(expected[i] - actual[i]));
			s = Math.max(s, Math.abs(expected[i]));
		}
		return e / s;
	}

	@ParameterizedTest
	@CsvSource({ "blob60, be36, 3, 6, be, 1", "blob60, bt245, 2, 4.5, bt, 1", "blob60, grow, 3, 6, be, 1.5",
			"nested64, be36, 3, 6, be, 1", "open50, be36, 3, 6, be, 1", "open50, pe36, 3, 6, pe, 1",
			"theta47, p36, 3, 6, p, 1", "theta47, be36, 3, 6, be, 1" })
	void matchesOriginal(String shape, String run, double alpha, double beta, String constraints, double scale)
			throws IOException {
		Reference ref = load(shape, run);
		CurveNetwork c = ref.curve;

		TangentPointEnergy energy = new TangentPointEnergy(alpha, beta);
		double[] g = new double[2 * c.n];
		assertEquals(1, energy.addGradient(c, g) / ref.values.get("energy")[0], 1e-12);
		assertTrue(relativeError(ref.values.get("gradient"), g) < 1e-11);

		double[][] a = SobolevMetric.gram(c, alpha, beta);
		double[] flat = IntStream.range(0, c.n * c.n).mapToDouble(i -> a[i / c.n][i % c.n]).toArray();
		assertTrue(relativeError(ref.values.get("gram"), flat) < 1e-12);

		RepulsiveFlow flow = new RepulsiveFlow(c, alpha, beta).solver(RepulsiveFlow.Solver.DENSE).barnesHut(0)
				.collisionDetection(false);
		for (char k : constraints.toCharArray()) {
			flow.add(switch (k) {
				case 'b' -> new OriginalBarycenter();
				case 'e' -> Constraints.edgeLengths();
				case 't' -> Constraints.totalLength();
				default -> Constraints.pin(IntStream.range(0, c.n).filter(v -> c.degree(v) != 2).toArray());
			});
		}
		if (scale != 1) {
			flow.growTo(scale);
		}
		for (int i = 1; i <= 10; i++) {
			RepulsiveFlow.Step s = flow.step();
			double[] expected = ref.values.get("step" + i);
			double err = expected == null ? Double.NaN : relativeError(expected, c.positions());
			if (System.getProperty("verbose") != null) {
				System.out.printf("%s-%s %d energy %.12g vs %.12g position error %.2g (%s)%n", shape, run, i, s.energy(),
						ref.values.get("stepEnergy" + i)[0], err, s.status());
			}
			if (expected != null) {
				assertTrue(err < 1e-10, "step " + i + ": position error " + err);
			}
			assertEquals(1, s.energy() / ref.values.get("stepEnergy" + i)[0], 1e-9);
		}
	}
}
