package com.github.micycle1.repulsivecurves;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * A planar polygonal curve network: any mix of closed loops, open polylines and graphs with junctions.
 * <p>
 * Vertices are stored as interleaved coordinates {@code x0,y0,x1,y1,...}; edges as interleaved vertex indices.
 * Topology is immutable, positions are not. Edges are re-oriented on construction so that they run consistently along
 * each chain of degree-2 vertices, which the vertex tangents rely on.
 */
public final class CurveNetwork {

	final int n;
	final int m;
	/** Interleaved positions. Call {@link #touch()} after writing to it. */
	final double[] xy;
	/** Edge i runs from edge[2i] to edge[2i+1]. */
	final int[] edge;
	/** CSR adjacency: edges incident to v are adjEdge[adjStart[v] .. adjStart[v+1]). */
	final int[] adjStart, adjEdge;
	private final List<int[]> paths;

	// Derived quantities, refreshed by updateGeometry().
	private boolean dirty = true;
	/** Edge length and unit tangent. */
	final double[] len, etx, ety;
	/** Vertex unit tangent (the bisector of the incident edge tangents) and dual length. */
	final double[] vtx, vty, mass;
	private double totalLength;

	/**
	 * @param xy    interleaved vertex coordinates (copied)
	 * @param edges interleaved vertex index pairs (copied)
	 */
	public CurveNetwork(double[] xy, int[] edges) {
		this(xy, edges, null);
	}

	private CurveNetwork(double[] xy, int[] edges, List<int[]> paths) {
		if (xy.length % 2 != 0 || edges.length % 2 != 0) {
			throw new IllegalArgumentException("Coordinates and edges must come in pairs");
		}
		this.n = xy.length / 2;
		this.m = edges.length / 2;
		this.xy = xy.clone();
		this.edge = edges.clone();
		for (double c : xy) {
			if (!Double.isFinite(c)) {
				throw new IllegalArgumentException("Non-finite vertex coordinate");
			}
		}

		adjStart = new int[n + 1];
		for (int e = 0; e < m; e++) {
			int a = edge[2 * e], b = edge[2 * e + 1];
			if (a == b || (xy[2 * a] == xy[2 * b] && xy[2 * a + 1] == xy[2 * b + 1])) {
				throw new IllegalArgumentException("Edge " + e + " has zero length");
			}
			adjStart[a + 1]++;
			adjStart[b + 1]++;
		}
		for (int v = 0; v < n; v++) {
			if (adjStart[v + 1] == 0) {
				throw new IllegalArgumentException("Vertex " + v + " has no edges");
			}
			adjStart[v + 1] += adjStart[v];
		}
		adjEdge = new int[2 * m];
		int[] fill = Arrays.copyOf(adjStart, n);
		for (int e = 0; e < m; e++) {
			adjEdge[fill[edge[2 * e]]++] = e;
			adjEdge[fill[edge[2 * e + 1]]++] = e;
		}

		List<int[]> chains = orientChains();
		this.paths = paths != null ? paths : chains;

		len = new double[m];
		etx = new double[m];
		ety = new double[m];
		vtx = new double[n];
		vty = new double[n];
		mass = new double[n];
	}

	/** A single closed loop through the given points. The first point should not be repeated at the end. */
	public static CurveNetwork loop(double... xy) {
		int n = xy.length / 2;
		if (n < 3) {
			throw new IllegalArgumentException("A loop needs at least three vertices");
		}
		int[] e = new int[2 * n];
		for (int i = 0; i < n; i++) {
			e[2 * i] = i;
			e[2 * i + 1] = (i + 1) % n;
		}
		return new CurveNetwork(xy, e);
	}

	/** A single open polyline through the given points. */
	public static CurveNetwork polyline(double... xy) {
		int n = xy.length / 2;
		int[] e = new int[2 * Math.max(0, n - 1)];
		for (int i = 0; i < n - 1; i++) {
			e[2 * i] = i;
			e[2 * i + 1] = i + 1;
		}
		return new CurveNetwork(xy, e);
	}

	/**
	 * Builds a network from vertex paths. A path whose first and last index agree is closed. Edges shared by several
	 * paths are created once. {@link #paths()} will return these paths, refined by any subsequent subdivision.
	 */
	public static CurveNetwork fromPaths(double[] xy, List<int[]> paths) {
		int total = 0;
		for (int[] p : paths) {
			total += p.length;
		}
		int[] e = new int[2 * total];
		int k = 0;
		Map<Long, Integer> seen = new HashMap<>();
		for (int[] p : paths) {
			for (int i = 0; i + 1 < p.length; i++) {
				if (seen.putIfAbsent(key(p[i], p[i + 1]), k) == null) {
					e[2 * k] = p[i];
					e[2 * k + 1] = p[i + 1];
					k++;
				}
			}
		}
		List<int[]> copy = new ArrayList<>();
		for (int[] p : paths) {
			copy.add(p.clone());
		}
		return new CurveNetwork(xy, Arrays.copyOf(e, 2 * k), copy);
	}

	static long key(int a, int b) {
		return a < b ? ((long) a << 32) | b : ((long) b << 32) | a;
	}

	/** Orients edges consistently along every maximal degree-2 chain, and returns those chains as vertex paths. */
	private List<int[]> orientChains() {
		List<int[]> chains = new ArrayList<>();
		boolean[] done = new boolean[m];
		// Chains that end at endpoints or junctions first; whatever is left over is a closed loop.
		for (int pass = 0; pass < 2; pass++) {
			for (int v = 0; v < n; v++) {
				if (pass == 0 && degree(v) == 2) {
					continue;
				}
				for (int k = adjStart[v]; k < adjStart[v + 1]; k++) {
					if (!done[adjEdge[k]]) {
						// In a loop, keep the input's direction of travel.
						if (pass == 1 && edge[2 * adjEdge[k]] != v) {
							k = adjStart[v + 1] - 1;
						}
						chains.add(walk(v, adjEdge[k], done));
					}
				}
			}
		}
		return chains;
	}

	private int[] walk(int start, int e, boolean[] done) {
		int[] path = new int[16];
		int count = 0, v = start;
		path[count++] = v;
		while (!done[e]) {
			done[e] = true;
			int w = opposite(e, v);
			edge[2 * e] = v;
			edge[2 * e + 1] = w;
			if (count == path.length) {
				path = Arrays.copyOf(path, 2 * count);
			}
			path[count++] = w;
			v = w;
			if (degree(v) != 2) {
				break;
			}
			int a = adjStart[v];
			e = adjEdge[a] == e ? adjEdge[a + 1] : adjEdge[a];
		}
		return Arrays.copyOf(path, count);
	}

	public int vertexCount() {
		return n;
	}

	public int edgeCount() {
		return m;
	}

	public double x(int v) {
		return xy[2 * v];
	}

	public double y(int v) {
		return xy[2 * v + 1];
	}

	/** Number of edges meeting at a vertex: 1 at an endpoint, 2 along a curve, 3 or more at a junction. */
	public int degree(int v) {
		return adjStart[v + 1] - adjStart[v];
	}

	/** The first vertex of an edge; its direction runs from here to {@link #edgeEnd}. */
	public int edgeStart(int e) {
		return edge[2 * e];
	}

	public int edgeEnd(int e) {
		return edge[2 * e + 1];
	}

	/** A copy of the interleaved vertex coordinates. */
	public double[] positions() {
		return xy.clone();
	}

	public void setPositions(double[] newXy) {
		if (newXy.length != xy.length) {
			throw new IllegalArgumentException("Expected " + xy.length + " coordinates, got " + newXy.length);
		}
		System.arraycopy(newXy, 0, xy, 0, xy.length);
		touch();
	}

	public void setPosition(int v, double x, double y) {
		xy[2 * v] = x;
		xy[2 * v + 1] = y;
		touch();
	}

	/**
	 * The network as vertex paths, for drawing or export. Closed paths repeat their first vertex. These are the paths
	 * given to {@link #fromPaths}, or else one path per maximal chain between endpoints and junctions.
	 */
	public List<int[]> paths() {
		List<int[]> copy = new ArrayList<>();
		for (int[] p : paths) {
			copy.add(p.clone());
		}
		return copy;
	}

	public double edgeLength(int e) {
		updateGeometry();
		return len[e];
	}

	public double totalLength() {
		updateGeometry();
		return totalLength;
	}

	int opposite(int e, int v) {
		return edge[2 * e] == v ? edge[2 * e + 1] : edge[2 * e];
	}

	boolean sameOrAdjacent(int e, int f) {
		int a = edge[2 * e], b = edge[2 * e + 1], c = edge[2 * f], d = edge[2 * f + 1];
		return a == c || a == d || b == c || b == d;
	}

	/** Marks derived geometry as stale. */
	void touch() {
		dirty = true;
	}

	/** Refreshes lengths, tangents and dual lengths. Must be called before reading them from several threads. */
	void updateGeometry() {
		if (!dirty) {
			return;
		}
		totalLength = 0;
		Arrays.fill(mass, 0);
		for (int e = 0; e < m; e++) {
			int a = edge[2 * e], b = edge[2 * e + 1];
			double dx = xy[2 * b] - xy[2 * a], dy = xy[2 * b + 1] - xy[2 * a + 1];
			double l = Math.sqrt(dx * dx + dy * dy);
			len[e] = l;
			etx[e] = dx / l;
			ety[e] = dy / l;
			mass[a] += 0.5 * l;
			mass[b] += 0.5 * l;
			totalLength += l;
		}
		for (int v = 0; v < n; v++) {
			double tx = 0, ty = 0;
			for (int k = adjStart[v]; k < adjStart[v + 1]; k++) {
				tx += etx[adjEdge[k]];
				ty += ety[adjEdge[k]];
			}
			double l = Math.sqrt(tx * tx + ty * ty);
			if (l > 1e-12) {
				vtx[v] = tx / l;
				vty[v] = ty / l;
			} else { // the curve doubles back on itself: the bisector tends to the normal
				int e = adjEdge[adjStart[v]];
				vtx[v] = -ety[e];
				vty[v] = etx[e];
			}
		}
		dirty = false;
	}

	/** Length-weighted centre of mass, as {x, y}. */
	public double[] barycenter() {
		updateGeometry();
		double cx = 0, cy = 0;
		for (int v = 0; v < n; v++) {
			cx += mass[v] * xy[2 * v];
			cy += mass[v] * xy[2 * v + 1];
		}
		return new double[] { cx / totalLength, cy / totalLength };
	}

	/** Splits every edge at its midpoint. Vertex i keeps index i; the midpoint of edge e becomes vertex n + e. */
	public CurveNetwork subdivide() {
		double[] p = Arrays.copyOf(xy, 2 * (n + m));
		int[] e2 = new int[4 * m];
		Map<Long, Integer> index = new HashMap<>();
		for (int e = 0; e < m; e++) {
			int a = edge[2 * e], b = edge[2 * e + 1], mid = n + e;
			p[2 * mid] = 0.5 * (xy[2 * a] + xy[2 * b]);
			p[2 * mid + 1] = 0.5 * (xy[2 * a + 1] + xy[2 * b + 1]);
			e2[4 * e] = a;
			e2[4 * e + 1] = mid;
			e2[4 * e + 2] = mid;
			e2[4 * e + 3] = b;
			index.put(key(a, b), mid);
		}
		List<int[]> refined = new ArrayList<>();
		for (int[] q : paths) {
			int[] r = new int[2 * q.length - 1];
			for (int i = 0; i < q.length; i++) {
				r[2 * i] = q[i];
				if (i + 1 < q.length) {
					r[2 * i + 1] = index.get(key(q[i], q[i + 1]));
				}
			}
			refined.add(r);
		}
		return new CurveNetwork(p, e2, refined);
	}
}
