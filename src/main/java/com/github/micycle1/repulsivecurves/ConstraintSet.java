package com.github.micycle1.repulsivecurves;

import java.util.List;

/** Several constraints stacked into one system, with their targets. */
final class ConstraintSet {

	final List<Constraint> list;
	private double[] targets;

	ConstraintSet(List<Constraint> list) {
		this.list = List.copyOf(list);
	}

	int rows(CurveNetwork c) {
		int r = 0;
		for (Constraint k : list) {
			r += k.rows(c);
		}
		return r;
	}

	/** Makes the curve's current values the targets. */
	void captureTargets(CurveNetwork c) {
		double[] t = values(c);
		int row = 0;
		for (Constraint k : list) {
			for (int i = k.rows(c); i > 0; i--, row++) {
				t[row] = k.target(t[row]);
			}
		}
		targets = t;
	}

	double[] targets() {
		return targets.clone();
	}

	void setTargets(double[] t) {
		targets = t.clone();
	}

	/** Shifts the targets of every constraint of the given type. */
	void shiftTargets(CurveNetwork c, Class<? extends Constraint> type, double amount) {
		int row = 0;
		for (Constraint k : list) {
			int r = k.rows(c);
			if (type.isInstance(k)) {
				for (int i = 0; i < r; i++) {
					targets[row + i] += amount;
				}
			}
			row += r;
		}
	}

	boolean has(Class<? extends Constraint> type) {
		return list.stream().anyMatch(type::isInstance);
	}

	private double[] values(CurveNetwork c) {
		double[] v = new double[rows(c)];
		int row = 0;
		for (Constraint k : list) {
			k.values(c, v, row);
			row += k.rows(c);
		}
		return v;
	}

	/** Target minus value for each row. */
	double[] residual(CurveNetwork c) {
		double[] v = values(c);
		int row = 0;
		for (Constraint k : list) {
			for (int i = k.rows(c); i > 0; i--, row++) {
				v[row] = k.residual(targets[row], v[row]);
			}
		}
		return v;
	}

	/** The Jacobian with respect to interleaved coordinates. */
	SparseRows jacobian(CurveNetwork c) {
		SparseRows b = new SparseRows();
		Constraint.Jacobian sink = new Constraint.Jacobian() {
			@Override
			public void row() {
				b.beginRow();
			}

			@Override
			public void add(int v, double dx, double dy) {
				if (dx != 0) {
					b.add(2 * v, dx);
				}
				if (dy != 0) {
					b.add(2 * v + 1, dy);
				}
			}
		};
		for (Constraint k : list) {
			k.jacobian(c, sink);
		}
		if (b.rows != rows(c)) {
			throw new IllegalStateException("A constraint emitted a different number of rows than it declared");
		}
		return b;
	}

	/** Whether the constraints rule out translating the whole curve. */
	boolean fixesTranslation() {
		return list.stream()
				.anyMatch(k -> k instanceof Constraints.Barycenter || (k instanceof Constraints.Pins p && p.vertices.length > 0));
	}
}
