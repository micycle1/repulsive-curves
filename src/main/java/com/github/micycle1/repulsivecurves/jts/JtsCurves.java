package com.github.micycle1.repulsivecurves.jts;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateSequence;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.MultiLineString;
import org.locationtech.jts.geom.MultiPolygon;
import org.locationtech.jts.geom.Polygon;

import com.github.micycle1.repulsivecurves.CurveNetwork;

/**
 * Conversion between JTS geometry and curve networks.
 * <p>
 * Every LineString and polygon ring becomes one path. Lines that share a vertex are joined there, so a MultiLineString
 * can describe a graph, and polygons with a common boundary stay stuck together. Lines that cross without sharing a
 * vertex are not joined; node them first (for instance with {@code geometry.union()}) if they should be.
 */
public final class JtsCurves {

	private JtsCurves() {
	}

	/** Converts lines and polygon rings, keeping their vertices as they are. */
	public static CurveNetwork toNetwork(Geometry g) {
		return new Paths(g).network(0, Set.of(), null);
	}

	/**
	 * Converts lines and polygon rings, replacing their vertices by evenly spaced ones. Endpoints and junctions stay put,
	 * other corners are cut slightly.
	 */
	public static CurveNetwork toNetwork(Geometry g, double spacing) {
		if (!(spacing > 0)) {
			throw new IllegalArgumentException("Spacing must be positive");
		}
		return new Paths(g).network(spacing, Set.of(), null);
	}

	/**
	 * The curves in the same structure as the geometry they were made from: polygons with the same holes, lines in the
	 * same order. The network may have been moved and subdivided since.
	 */
	public static Geometry toGeometry(CurveNetwork c, Geometry template) {
		return new Rebuilder(c, c.positions()).rebuild(template);
	}

	/** The curves as a LineString (or LinearRing) per path, without reference to any original geometry. */
	public static Geometry toLines(CurveNetwork c, GeometryFactory factory) {
		Rebuilder r = new Rebuilder(c, c.positions());
		List<Geometry> lines = new ArrayList<>();
		for (int[] p : c.paths()) {
			Coordinate[] xy = r.next();
			lines.add(p[0] == p[p.length - 1] ? factory.createLinearRing(xy) : factory.createLineString(xy));
		}
		return factory.buildGeometry(lines);
	}

	/** All line segments of a geometry as x0,y0,x1,y1, for {@link com.github.micycle1.repulsivecurves.Obstacles#segments}. */
	public static double[] segments(Geometry g) {
		List<LineString> lines = lines(g);
		double[] s = new double[4 * lines.stream().mapToInt(LineString::getNumPoints).sum()];
		int k = 0;
		for (LineString l : lines) {
			CoordinateSequence q = l.getCoordinateSequence();
			for (int i = 0; i + 1 < q.size(); i++) {
				if (q.getX(i) != q.getX(i + 1) || q.getY(i) != q.getY(i + 1)) {
					s[k++] = q.getX(i);
					s[k++] = q.getY(i);
					s[k++] = q.getX(i + 1);
					s[k++] = q.getY(i + 1);
				}
			}
		}
		if (k == 0) {
			throw new IllegalArgumentException("Geometry has no line segments");
		}
		return Arrays.copyOf(s, k);
	}

	/** All lines and rings of a geometry, as lines. */
	static Geometry linework(Geometry g) {
		return g.getFactory().createMultiLineString(lines(g).toArray(new LineString[0]));
	}

	/** Non-empty lines and rings, in the order that {@link Rebuilder} visits them. */
	private static List<LineString> lines(Geometry g) {
		List<LineString> out = new ArrayList<>();
		collect(g, out);
		return out;
	}

	private static void collect(Geometry g, List<LineString> out) {
		if (g.isEmpty()) {
			return;
		}
		if (g instanceof LineString l) {
			out.add(l);
		} else if (g instanceof Polygon p) {
			collect(p.getExteriorRing(), out);
			for (int i = 0; i < p.getNumInteriorRing(); i++) {
				collect(p.getInteriorRingN(i), out);
			}
		} else if (g instanceof GeometryCollection) {
			for (int i = 0; i < g.getNumGeometries(); i++) {
				collect(g.getGeometryN(i), out);
			}
		}
	}

	/** The lines of a geometry as paths over shared, deduplicated vertices. */
	static final class Paths {
		private final List<Coordinate> vertices = new ArrayList<>();
		private final List<int[]> paths = new ArrayList<>();
		private final int[] degree;

		Paths(Geometry g) {
			Map<Coordinate, Integer> index = new HashMap<>();
			for (LineString l : lines(g)) {
				int[] path = new int[l.getNumPoints()];
				int k = 0;
				for (Coordinate c : l.getCoordinates()) {
					Integer v = index.get(c);
					if (v == null) {
						v = vertices.size();
						index.put(c, v);
						vertices.add(c);
					}
					if (k == 0 || path[k - 1] != v) {
						path[k++] = v;
					}
				}
				if (k < 2) {
					throw new IllegalArgumentException("Line has zero length: " + l);
				}
				paths.add(Arrays.copyOf(path, k));
			}
			if (paths.isEmpty()) {
				throw new IllegalArgumentException("Geometry has no lines or polygons");
			}
			degree = new int[vertices.size()];
			Set<Long> edges = new HashSet<>();
			for (int[] p : paths) {
				for (int i = 0; i + 1 < p.length; i++) {
					long a = Math.min(p[i], p[i + 1]), b = Math.max(p[i], p[i + 1]);
					if (edges.add(a << 32 | b)) {
						degree[p[i]]++;
						degree[p[i + 1]]++;
					}
				}
			}
		}

		int count() {
			return vertices.size();
		}

		int degree(int v) {
			return degree[v];
		}

		/** The vertex nearest to a point. */
		int nearest(Coordinate c) {
			int best = 0;
			for (int v = 1; v < vertices.size(); v++) {
				if (vertices.get(v).distance(c) < vertices.get(best).distance(c)) {
					best = v;
				}
			}
			return best;
		}

		double length() {
			double l = 0;
			for (int[] p : paths) {
				for (int i = 0; i + 1 < p.length; i++) {
					l += vertices.get(p[i]).distance(vertices.get(p[i + 1]));
				}
			}
			return l;
		}

		/**
		 * @param spacing  approximate distance between vertices, or 0 to use the original ones
		 * @param keep     original vertices that must survive resampling
		 * @param newIndex if not null, receives the index in the network of each surviving vertex, or -1
		 */
		CurveNetwork network(double spacing, Set<Integer> keep, int[] newIndex) {
			if (spacing == 0) {
				double[] xy = new double[2 * vertices.size()];
				for (int v = 0; v < vertices.size(); v++) {
					xy[2 * v] = vertices.get(v).x;
					xy[2 * v + 1] = vertices.get(v).y;
					if (newIndex != null) {
						newIndex[v] = v;
					}
				}
				return CurveNetwork.fromPaths(xy, paths);
			}
			int[] map = newIndex != null ? newIndex : new int[vertices.size()];
			Arrays.fill(map, -1);
			List<double[]> points = new ArrayList<>();
			Map<List<Integer>, int[]> spans = new HashMap<>(); // spans shared between paths are sampled once
			List<int[]> result = new ArrayList<>();
			for (int[] path : paths) {
				boolean closed = path[0] == path[path.length - 1];
				if (closed) { // start at a fixed vertex, if there is one
					for (int i = 0; i < path.length - 1; i++) {
						if (fixed(path[i], keep)) {
							path = rotate(path, i);
							break;
						}
					}
				}
				List<Integer> out = new ArrayList<>();
				int from = 0;
				for (int i = 1; i < path.length; i++) {
					if (i == path.length - 1 || fixed(path[i], keep)) {
						int[] s = sample(Arrays.copyOfRange(path, from, i + 1), spacing, map, points, spans);
						for (int k = out.isEmpty() ? 0 : 1; k < s.length; k++) {
							out.add(s[k]);
						}
						from = i;
					}
				}
				result.add(out.stream().mapToInt(Integer::intValue).toArray());
			}
			double[] xy = new double[2 * points.size()];
			for (int i = 0; i < points.size(); i++) {
				xy[2 * i] = points.get(i)[0];
				xy[2 * i + 1] = points.get(i)[1];
			}
			return CurveNetwork.fromPaths(xy, result);
		}

		private boolean fixed(int v, Set<Integer> keep) {
			return degree[v] != 2 || keep.contains(v);
		}

		private static int[] rotate(int[] closed, int start) {
			int n = closed.length - 1;
			int[] r = new int[n + 1];
			for (int i = 0; i <= n; i++) {
				r[i] = closed[(start + i) % n];
			}
			return r;
		}

		/** Evenly spaced points along a span, including both of its ends. */
		private int[] sample(int[] span, double spacing, int[] map, List<double[]> points, Map<List<Integer>, int[]> done) {
			List<Integer> key = Arrays.stream(span).boxed().toList();
			if (done.containsKey(key)) {
				return done.get(key);
			}
			double length = 0;
			for (int i = 0; i + 1 < span.length; i++) {
				length += vertices.get(span[i]).distance(vertices.get(span[i + 1]));
			}
			boolean loop = span[0] == span[span.length - 1];
			int count = (int) Math.max(loop ? 8 : 2, Math.round(length / spacing));
			int[] out = new int[count + 1];
			out[0] = end(span[0], map, points);
			out[count] = end(span[span.length - 1], map, points);
			int segment = 0;
			double before = 0;
			for (int k = 1; k < count; k++) {
				double at = length * k / count;
				Coordinate a = vertices.get(span[segment]), b = vertices.get(span[segment + 1]);
				while (before + a.distance(b) < at && segment + 2 < span.length) {
					before += a.distance(b);
					segment++;
					a = b;
					b = vertices.get(span[segment + 1]);
				}
				double t = Math.min(1, (at - before) / a.distance(b));
				out[k] = points.size();
				points.add(new double[] { a.x + t * (b.x - a.x), a.y + t * (b.y - a.y) });
			}
			int[] reversed = new int[count + 1];
			int[] reversedSpan = new int[span.length];
			for (int i = 0; i <= count; i++) {
				reversed[i] = out[count - i];
			}
			for (int i = 0; i < span.length; i++) {
				reversedSpan[i] = span[span.length - 1 - i];
			}
			done.put(key, out);
			done.putIfAbsent(Arrays.stream(reversedSpan).boxed().toList(), reversed);
			return out;
		}

		private int end(int v, int[] map, List<double[]> points) {
			if (map[v] < 0) {
				map[v] = points.size();
				points.add(new double[] { vertices.get(v).x, vertices.get(v).y });
			}
			return map[v];
		}
	}

	/** Pours the paths of a network back into the shape of a geometry. */
	static final class Rebuilder {
		private final List<int[]> paths;
		private final double[] xy;
		private int next;

		Rebuilder(CurveNetwork c, double[] xy) {
			this.paths = c.paths();
			this.xy = xy;
		}

		private Coordinate[] next() {
			int[] p = paths.get(next++);
			Coordinate[] c = new Coordinate[p.length];
			for (int i = 0; i < p.length; i++) {
				c[i] = new Coordinate(xy[2 * p[i]], xy[2 * p[i] + 1]);
			}
			return c;
		}

		Geometry rebuild(Geometry g) {
			GeometryFactory f = g.getFactory();
			Geometry r;
			if (g.isEmpty()) {
				r = g.copy();
			} else if (g instanceof LinearRing) {
				r = f.createLinearRing(next());
			} else if (g instanceof LineString) {
				r = f.createLineString(next());
			} else if (g instanceof Polygon p) {
				LinearRing shell = f.createLinearRing(next());
				List<LinearRing> holes = new ArrayList<>();
				for (int i = 0; i < p.getNumInteriorRing(); i++) {
					if (!p.getInteriorRingN(i).isEmpty()) {
						holes.add(f.createLinearRing(next()));
					}
				}
				r = f.createPolygon(shell, holes.toArray(new LinearRing[0]));
			} else if (g instanceof GeometryCollection) {
				Geometry[] parts = new Geometry[g.getNumGeometries()];
				for (int i = 0; i < parts.length; i++) {
					parts[i] = rebuild(g.getGeometryN(i));
				}
				if (g instanceof MultiPolygon) {
					r = f.createMultiPolygon(Arrays.copyOf(parts, parts.length, Polygon[].class));
				} else if (g instanceof MultiLineString) {
					r = f.createMultiLineString(Arrays.copyOf(parts, parts.length, LineString[].class));
				} else {
					r = f.createGeometryCollection(parts);
				}
			} else {
				r = g.copy(); // points
			}
			r.setUserData(g.getUserData());
			return r;
		}
	}
}
