package com.github.micycle1.repulsivecurves;

/**
 * A hard constraint on a curve: a group of scalar equations {@code value(curve) = target}.
 * <p>
 * Targets are captured from the curve when the flow starts and after each subdivision, so an input always satisfies its
 * own constraints.
 */
public interface Constraint {

	/** Number of scalar equations. */
	int rows(CurveNetwork c);

	/** Writes the current values to {@code out[row...]}. */
	void values(CurveNetwork c, double[] out, int row);

	/** Emits the derivative of every row, in order. */
	void jacobian(CurveNetwork c, Jacobian out);

	/** Target minus value, for one row. Override this for values that wrap around. */
	default double residual(double target, double value) {
		return target - value;
	}

	/** Target that the constraint asks for, given its value on the captured curve. */
	default double target(double captured) {
		return captured;
	}

	/** Vertices that this constraint names individually, which must therefore survive coarsening. */
	default int[] vertices() {
		return new int[0];
	}

	/** This constraint for a renumbered curve. Entries of newIndex are -1 for vertices that no longer exist. */
	default Constraint renumber(int[] newIndex) {
		return this;
	}

	/** Receives derivative entries. */
	interface Jacobian {
		/** Starts the next row. */
		void row();

		/** Adds the derivative of the current row with respect to the position of a vertex. */
		void add(int vertex, double dx, double dy);
	}
}
