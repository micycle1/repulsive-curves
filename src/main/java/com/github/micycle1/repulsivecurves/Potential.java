package com.github.micycle1.repulsivecurves;

/** An energy added to the tangent-point energy: an obstacle, a penalty, or anything else with a gradient. */
public interface Potential {

	double value(CurveNetwork c);

	/** Adds the gradient of {@link #value} to {@code gradient}, interleaved as x0,y0,x1,y1,... */
	void addGradient(CurveNetwork c, double[] gradient);

	/**
	 * Adds an estimate of the second derivative of {@link #value} with respect to the position of each vertex, one number
	 * per vertex. It need not be accurate, and only affects speed. Without it, a steep but short-ranged potential forces
	 * the whole curve to take tiny steps.
	 */
	default void addStiffness(CurveNetwork c, double[] stiffness) {
	}

	/**
	 * The largest fraction t of the straight-line motion between two sets of positions for which the curve does not pass
	 * through this potential's barrier, if it has one. Any value of 1 or more leaves the step alone.
	 */
	default double firstContact(CurveNetwork c, double[] from, double[] to) {
		return Double.POSITIVE_INFINITY;
	}
}
