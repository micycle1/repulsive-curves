package com.github.micycle1.repulsivecurves;

/** Raises lengths to a fixed exponent given their <em>squares</em>, avoiding Math.pow for multiples of one half. */
final class Power {

	private final double half;
	private final int whole; // -1 if the fast path does not apply
	private final int quarters;

	Power(double exponent) {
		half = exponent / 2;
		double k = 2 * exponent;
		if (k == Math.rint(k) && k >= 0 && k <= 48) {
			whole = (int) k / 4;
			quarters = (int) k % 4;
		} else {
			whole = -1;
			quarters = 0;
		}
	}

	/** Returns {@code sqrt(squared)^exponent}. */
	double ofSquare(double squared) {
		// The default energy evaluates both powers for every interaction.
		if (half == 3) {
			return squared * squared * squared;
		}
		if (half == 1.5) {
			return squared * Math.sqrt(squared);
		}
		if (whole < 0) {
			if (half == 7.0 / 6) { // Sobolev metric for (alpha, beta) = (3, 6)
				return squared * Math.cbrt(Math.sqrt(squared));
			}
			return Math.pow(squared, half);
		}
		double r = 1;
		for (int i = 0; i < whole; i++) {
			r *= squared;
		}
		if (quarters != 0) {
			double s = Math.sqrt(squared);
			if ((quarters & 2) != 0) {
				r *= s;
			}
			if ((quarters & 1) != 0) {
				r *= Math.sqrt(s);
			}
		}
		return r;
	}
}
