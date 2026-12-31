package com.github.micycle1.repulsivecurves;

import java.util.ArrayDeque;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;

/** A curve with roughly every other vertex removed, and the linear interpolation back to the original. */
final class Coarsening {

	/** Components are not reduced below this many vertices. */
	private static final int MIN_COMPONENT = 8;

	final CurveNetwork coarse;
	/** Each fine vertex is the mean of these two coarse ones, which coincide if it was kept. */
	private final int[] p, q;
	/** Coarse index of each fine vertex, or -1. */
	final int[] newIndex;

	Coarsening(CurveNetwork c, int[] mustKeep) {
		int n = c.n;
		boolean[] pinned = new boolean[n];
		for (int v : mustKeep) {
			pinned[v] = true;
		}
		boolean[] seen = new boolean[n], removed = new boolean[n];
		Set<Long> coarseEdges = new HashSet<>();
		for (int e = 0; e < c.m; e++) {
			coarseEdges.add(CurveNetwork.key(c.edge[2 * e], c.edge[2 * e + 1]));
		}
		for (int root = 0; root < n; root++) {
			if (seen[root]) {
				continue;
			}
			int[] component = component(c, root, seen);
			int remaining = component.length;
			for (int v : component) {
				if (remaining <= MIN_COMPONENT) {
					break;
				}
				if (c.degree(v) != 2 || pinned[v]) {
					continue;
				}
				int e = c.adjEdge[c.adjStart[v]], f = c.adjEdge[c.adjStart[v] + 1];
				int a = c.opposite(e, v), b = c.opposite(f, v);
				// Both neighbours must stay, and the edge that replaces v must be new.
				if (!removed[a] && !removed[b] && coarseEdges.add(CurveNetwork.key(a, b))) {
					removed[v] = true;
					remaining--;
				}
			}
		}

		newIndex = new int[n];
		int count = 0;
		for (int v = 0; v < n; v++) {
			newIndex[v] = removed[v] ? -1 : count++;
		}
		double[] xy = new double[2 * count];
		p = new int[n];
		q = new int[n];
		int[] edges = new int[2 * c.m];
		int k = 0;
		for (int v = 0; v < n; v++) {
			if (removed[v]) {
				p[v] = newIndex[c.opposite(c.adjEdge[c.adjStart[v]], v)];
				q[v] = newIndex[c.opposite(c.adjEdge[c.adjStart[v] + 1], v)];
				edges[k++] = p[v];
				edges[k++] = q[v];
			} else {
				p[v] = q[v] = newIndex[v];
				xy[2 * p[v]] = c.xy[2 * v];
				xy[2 * p[v] + 1] = c.xy[2 * v + 1];
			}
		}
		for (int e = 0; e < c.m; e++) {
			int a = c.edge[2 * e], b = c.edge[2 * e + 1];
			if (!removed[a] && !removed[b]) {
				edges[k++] = newIndex[a];
				edges[k++] = newIndex[b];
			}
		}
		coarse = new CurveNetwork(xy, Arrays.copyOf(edges, k));
	}

	private static int[] component(CurveNetwork c, int root, boolean[] seen) {
		int[] out = new int[c.n];
		int count = 0;
		// Depth first, so that vertices along a chain are visited in order and every other one can go.
		ArrayDeque<Integer> stack = new ArrayDeque<>();
		stack.push(root);
		while (!stack.isEmpty()) {
			int v = stack.pop();
			if (seen[v]) {
				continue;
			}
			seen[v] = true;
			out[count++] = v;
			for (int k = c.adjStart[v]; k < c.adjStart[v + 1]; k++) {
				int w = c.opposite(c.adjEdge[k], v);
				if (!seen[w]) {
					stack.push(w);
				}
			}
		}
		return Arrays.copyOf(out, count);
	}

	double[] prolong(double[] coarseVector) {
		double[] fine = new double[2 * p.length];
		for (int v = 0; v < p.length; v++) {
			fine[2 * v] = 0.5 * (coarseVector[2 * p[v]] + coarseVector[2 * q[v]]);
			fine[2 * v + 1] = 0.5 * (coarseVector[2 * p[v] + 1] + coarseVector[2 * q[v] + 1]);
		}
		return fine;
	}

	/** Distributes a weight per fine vertex over the coarse ones. */
	double[] restrictWeights(double[] fine) {
		double[] r = new double[coarse.n];
		for (int v = 0; v < p.length; v++) {
			r[p[v]] += 0.5 * fine[v];
			r[q[v]] += 0.5 * fine[v];
		}
		return r;
	}

	/** The transpose of {@link #prolong}. */
	double[] restrict(double[] fine) {
		double[] r = new double[2 * coarse.n];
		for (int v = 0; v < p.length; v++) {
			for (int axis = 0; axis < 2; axis++) {
				r[2 * p[v] + axis] += 0.5 * fine[2 * v + axis];
				r[2 * q[v] + axis] += 0.5 * fine[2 * v + axis];
			}
		}
		return r;
	}
}
