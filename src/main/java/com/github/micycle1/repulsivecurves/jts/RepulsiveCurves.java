package com.github.micycle1.repulsivecurves.jts;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.function.IntPredicate;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.util.AffineTransformation;

import com.github.micycle1.repulsivecurves.Constraint;
import com.github.micycle1.repulsivecurves.Constraints;
import com.github.micycle1.repulsivecurves.CurveNetwork;
import com.github.micycle1.repulsivecurves.ImplicitCurve;
import com.github.micycle1.repulsivecurves.Obstacles;
import com.github.micycle1.repulsivecurves.Potential;
import com.github.micycle1.repulsivecurves.Potentials;
import com.github.micycle1.repulsivecurves.RepulsiveFlow;

/**
 * Untangles, spreads out or packs JTS lines and polygons by making them repel themselves.
 *
 * <pre>{@code
 * RepulsiveCurves r = RepulsiveCurves.of(polygon)
 *     .inside(boundary)
 *     .fixEdgeLengths()
 *     .growTo(5)
 *     .build();
 * // then, once per frame:
 * r.step();
 * draw(r.geometry());
 * }</pre>
 *
 * Geometry goes in and comes out in its own coordinates, but is scaled to about unit size in between, so results do not
 * depend on whether you work in pixels or kilometres. Weights are relative to that unit size.
 */
public final class RepulsiveCurves {

	private final Geometry template;
	private final RepulsiveFlow flow;
	private final Frame frame;

	private RepulsiveCurves(Geometry template, RepulsiveFlow flow, Frame frame) {
		this.template = template;
		this.flow = flow;
		this.frame = frame;
	}

	/** Starts from any combination of lines and polygons. No two of them may cross, unless at a shared vertex. */
	public static Builder of(Geometry g) {
		return new Builder(g);
	}

	/** Takes one step. */
	public RepulsiveFlow.Step step() {
		return flow.step();
	}

	/** Takes steps until nothing moves any more, or the limit is reached. */
	public RepulsiveFlow.Step run(int maxSteps) {
		return flow.run(maxSteps);
	}

	/** Whether the curve is still changing length towards the goal set by {@link Builder#growTo}. */
	public boolean growing() {
		return flow.growing();
	}

	/** The current curves, with the same type and structure as the input. */
	public Geometry geometry() {
		return new JtsCurves.Rebuilder(flow.curve(), positions()).rebuild(template);
	}

	/** The current vertices, interleaved. Cheaper than {@link #geometry()}; see {@link #paths()} for their order. */
	public double[] positions() {
		return frame.toUser(flow.curve().positions());
	}

	/** Indices into {@link #positions()} along each line and ring. Changes when a step reports a subdivision. */
	public List<int[]> paths() {
		return flow.curve().paths();
	}

	/** The mapping between user coordinates and the unit-sized ones that the flow uses. */
	private record Frame(double cx, double cy, double scale) {

		double[] toUser(double[] xy) {
			double[] r = new double[xy.length];
			for (int i = 0; i < xy.length; i += 2) {
				r[i] = xy[i] / scale + cx;
				r[i + 1] = xy[i + 1] / scale + cy;
			}
			return r;
		}

		Geometry toUnit(Geometry g) {
			return AffineTransformation.translationInstance(-cx, -cy).scale(scale, scale).transform(g);
		}
	}

	/** Collects options. Lengths and coordinates are in the units of the input geometry. */
	public static final class Builder {

		private final Geometry input;
		private final JtsCurves.Paths paths;
		private final Frame frame;
		private double alpha = 3, beta = 6;
		private double spacing;
		private final List<Constraint> constraints = new ArrayList<>();
		private final List<Potential> potentials = new ArrayList<>();
		private final List<Geometry> domains = new ArrayList<>();
		private boolean lengthFixed;
		private final Set<Integer> pins = new HashSet<>(), tangents = new HashSet<>();
		private final List<Object[]> slides = new ArrayList<>(); // curve, vertices
		private final List<Object[]> obstacles = new ArrayList<>(); // geometry, weight
		private double growTo = Double.NaN, growthRate = Double.NaN;
		private int subdivisions;
		private double accuracy = 0.25;
		private RepulsiveFlow.Solver solver = RepulsiveFlow.Solver.AUTO;

		private Builder(Geometry g) {
			input = g.copy();
			paths = new JtsCurves.Paths(g);
			Envelope e = g.getEnvelopeInternal();
			Coordinate c = e.centre();
			frame = new Frame(c.x, c.y, 2 / Math.max(e.getWidth(), e.getHeight()));
			spacing = paths.length() / 256;
		}

		/**
		 * The exponents of the energy. The default (3, 6) is a good all-rounder. Lower ones such as (2, 4.5) feel more of
		 * the distant parts of the curve, higher ones such as (4, 8) concentrate on near misses.
		 */
		public Builder exponents(double alpha, double beta) {
			this.alpha = alpha;
			this.beta = beta;
			return this;
		}

		/**
		 * Resamples the input to vertices about this far apart. The flow only moves vertices and cannot see detail finer
		 * than this. The default gives about 256 vertices in all.
		 */
		public Builder resample(double spacing) {
			if (!(spacing > 0)) {
				throw new IllegalArgumentException("Spacing must be positive");
			}
			this.spacing = spacing;
			return this;
		}

		/** Uses the vertices of the input as they are. They should be close together and evenly spaced. */
		public Builder keepVertices() {
			spacing = 0;
			return this;
		}

		/** Keeps the centre of mass where it is. */
		public Builder fixBarycenter() {
			constraints.add(Constraints.barycenter());
			return this;
		}

		/** Keeps the curve from stretching anywhere, like a string. */
		public Builder fixEdgeLengths() {
			constraints.add(Constraints.edgeLengths());
			lengthFixed = true;
			return this;
		}

		/** Keeps the total length, but allows it to be redistributed. */
		public Builder fixTotalLength() {
			constraints.add(Constraints.totalLength());
			lengthFixed = true;
			return this;
		}

		/** Pins the input vertices nearest to the given points. */
		public Builder pin(Coordinate... points) {
			for (Coordinate c : points) {
				pins.add(paths.nearest(c));
			}
			return this;
		}

		/** Pins every vertex of the input, to draw a smooth curve through given points. */
		public Builder pinAll() {
			return pinWhere(v -> true);
		}

		/** Pins the ends of open lines. */
		public Builder pinEndpoints() {
			return pinWhere(v -> paths.degree(v) == 1);
		}

		/** Pins the vertices where three or more lines meet. */
		public Builder pinJunctions() {
			return pinWhere(v -> paths.degree(v) > 2);
		}

		private Builder pinWhere(IntPredicate p) {
			for (int v = 0; v < paths.count(); v++) {
				if (p.test(v)) {
					pins.add(v);
				}
			}
			return this;
		}

		/** Keeps the direction of the curve at the input vertices nearest to the given points. */
		public Builder pinTangents(Coordinate... points) {
			for (Coordinate c : points) {
				tangents.add(paths.nearest(c));
			}
			return this;
		}

		/** Lets the input vertices nearest to the given points slide along the lines of a geometry, but not leave them. */
		public Builder slideAlong(Geometry track, Coordinate... points) {
			slides.add(new Object[] { track, Arrays.stream(points).mapToInt(paths::nearest).toArray() });
			return this;
		}

		/** Keeps the curve inside a polygon, repelled by its boundary. */
		public Builder inside(Geometry domain) {
			return inside(domain, 1);
		}

		/** Keeps the curve inside a polygon. A larger weight keeps it further from the boundary. */
		public Builder inside(Geometry domain, double weight) {
			domains.add(domain);
			return avoid(domain, weight);
		}

		/** Makes the lines or polygon boundaries of a geometry repel the curve, on whichever side of them it is. */
		public Builder avoid(Geometry obstacle, double weight) {
			obstacles.add(new Object[] { obstacle, weight });
			return this;
		}

		/** Makes the curve shrink (or grow, if negative) as far as other forces allow. */
		public Builder penaliseLength(double weight) {
			potentials.add(Potentials.totalLength(weight));
			return this;
		}

		/** Makes neighbouring edges tend to equal lengths. Useful in combination with {@link #pin}. */
		public Builder equaliseEdges(double weight) {
			potentials.add(Potentials.lengthDifference(weight));
			return this;
		}

		/** Makes the curve run parallel to a vector field, given in the coordinates of the input. */
		public Builder alignWith(Potentials.VectorField field, double weight) {
			potentials.add(Potentials.alignWith((x, y, out) -> field.sample(x / frame.scale + frame.cx, y / frame.scale + frame.cy, out), weight));
			return this;
		}

		/** Adds a custom energy, which is evaluated in the coordinates of the input. */
		public Builder potential(Potential p) {
			potentials.add(new InUserFrame(p, frame));
			return this;
		}

		/** Gradually multiplies the length of the curve. Implies {@link #fixEdgeLengths} if no length is fixed yet. */
		public Builder growTo(double scale) {
			growTo = scale;
			return this;
		}

		/** The fraction of its length that the curve grows by in each step. The default is 0.01. */
		public Builder growthRate(double rate) {
			growthRate = rate;
			return this;
		}

		/** Refines the curve whenever growth has doubled the length of its edges, up to this many times. */
		public Builder subdivisions(int limit) {
			subdivisions = limit;
			return this;
		}

		public Builder solver(RepulsiveFlow.Solver s) {
			solver = s;
			return this;
		}

		/** See {@link RepulsiveFlow#barnesHut}. */
		public Builder barnesHut(double theta) {
			accuracy = theta;
			return this;
		}

		/**
		 * Without any constraint, the barycentre and all edge lengths are kept.
		 *
		 * @throws IllegalArgumentException if the curves cross each other or an obstacle after resampling
		 */
		public RepulsiveCurves build() {
			for (Geometry d : domains) {
				if (!d.covers(input)) {
					throw new IllegalArgumentException("The curves are not inside the domain");
				}
			}
			Set<Integer> keep = new HashSet<>(pins);
			keep.addAll(tangents);
			for (Object[] s : slides) {
				for (int v : (int[]) s[1]) {
					keep.add(v);
				}
			}
			int[] index = new int[paths.count()];
			CurveNetwork c = paths.network(spacing, keep, index);
			Geometry curves = JtsCurves.toLines(c, input.getFactory());
			double[] xy = c.positions();
			for (int i = 0; i < xy.length; i += 2) {
				xy[i] = (xy[i] - frame.cx) * frame.scale;
				xy[i + 1] = (xy[i + 1] - frame.cy) * frame.scale;
			}
			c.setPositions(xy);

			RepulsiveFlow flow = new RepulsiveFlow(c, alpha, beta).solver(solver).barnesHut(accuracy).subdivisions(subdivisions);
			List<Constraint> all = new ArrayList<>(constraints);
			if (!pins.isEmpty()) {
				all.add(Constraints.pin(mapped(pins.stream().mapToInt(Integer::intValue).toArray(), index)));
			}
			if (!tangents.isEmpty()) {
				all.add(Constraints.pinTangents(mapped(tangents.stream().mapToInt(Integer::intValue).toArray(), index)));
			}
			for (Object[] s : slides) {
				ImplicitCurve track = new Track(JtsCurves.segments(frame.toUnit((Geometry) s[0])));
				all.add(Constraints.slideAlong(track, mapped((int[]) s[1], index)));
			}
			if (!Double.isNaN(growTo)) {
				if (!lengthFixed) {
					all.add(Constraints.edgeLengths());
				}
				flow.growTo(growTo);
			}
			if (!Double.isNaN(growthRate)) {
				flow.growthRate(growthRate);
			}
			all.forEach(flow::add);
			for (Object[] o : obstacles) {
				Geometry walls = (Geometry) o[0];
				if (curves.intersects(JtsCurves.linework(walls))) {
					throw new IllegalArgumentException("The curves cross an obstacle");
				}
				flow.add(Obstacles.segments(JtsCurves.segments(frame.toUnit(walls)), beta - alpha, (Double) o[1]));
			}
			potentials.forEach(flow::add);
			return new RepulsiveCurves(input, flow, frame);
		}

		private static int[] mapped(int[] vertices, int[] index) {
			return Arrays.stream(vertices).map(v -> index[v]).toArray();
		}
	}

	/** Lets a potential written for user coordinates act on the unit-sized curve. */
	private static final class InUserFrame implements Potential {
		private final Potential p;
		private final Frame frame;
		private CurveNetwork user, source;

		InUserFrame(Potential p, Frame frame) {
			this.p = p;
			this.frame = frame;
		}

		private CurveNetwork user(CurveNetwork c) {
			double[] xy = frame.toUser(c.positions());
			if (source != c) {
				int[] edges = new int[2 * c.edgeCount()];
				for (int e = 0; e < c.edgeCount(); e++) {
					edges[2 * e] = c.edgeStart(e);
					edges[2 * e + 1] = c.edgeEnd(e);
				}
				user = new CurveNetwork(xy, edges);
				source = c;
			} else {
				user.setPositions(xy);
			}
			return user;
		}

		@Override
		public double value(CurveNetwork c) {
			return p.value(user(c));
		}

		@Override
		public void addGradient(CurveNetwork c, double[] gradient) {
			double[] g = new double[gradient.length];
			p.addGradient(user(c), g);
			for (int i = 0; i < g.length; i++) {
				gradient[i] += g[i] / frame.scale;
			}
		}

		@Override
		public void addStiffness(CurveNetwork c, double[] stiffness) {
			double[] s = new double[stiffness.length];
			p.addStiffness(user(c), s);
			for (int i = 0; i < s.length; i++) {
				stiffness[i] += s[i] / (frame.scale * frame.scale);
			}
		}

		@Override
		public double firstContact(CurveNetwork c, double[] from, double[] to) {
			return p.firstContact(user(c), frame.toUser(from), frame.toUser(to));
		}
	}

	/** Distance to the nearest of a set of line segments, signed by the side of it. */
	static final class Track implements ImplicitCurve {
		private final double[] s;

		Track(double[] segments) {
			s = segments;
		}

		@Override
		public double signedDistance(double x, double y) {
			return nearest(x, y, new double[2]);
		}

		@Override
		public void gradient(double x, double y, double[] out) {
			nearest(x, y, out);
		}

		private double nearest(double x, double y, double[] g) {
			double best = Double.POSITIVE_INFINITY, signed = 0;
			for (int i = 0; i < s.length; i += 4) {
				double ex = s[i + 2] - s[i], ey = s[i + 3] - s[i + 1], px = x - s[i], py = y - s[i + 1];
				double l2 = ex * ex + ey * ey, t = Math.max(0, Math.min(1, (px * ex + py * ey) / l2));
				double dx = px - t * ex, dy = py - t * ey, d = Math.sqrt(dx * dx + dy * dy);
				if (d < best) {
					best = d;
					double side = ex * py - ey * px >= 0 ? 1 : -1, l = Math.sqrt(l2);
					signed = side * d;
					boolean end = (t == 0 || t == 1) && d > 1e-9;
					g[0] = end ? side * dx / d : -ey / l;
					g[1] = end ? side * dy / d : ex / l;
				}
			}
			return signed;
		}
	}
}
