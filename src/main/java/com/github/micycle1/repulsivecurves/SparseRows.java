package com.github.micycle1.repulsivecurves;

import java.util.Arrays;

/** A sparse matrix in compressed row form, built one row at a time. Here, always a constraint Jacobian. */
final class SparseRows {

	int rows;
	int[] start = new int[16];
	int[] col = new int[64];
	double[] val = new double[64];

	void beginRow() {
		if (rows + 2 > start.length) {
			start = Arrays.copyOf(start, 2 * start.length);
		}
		rows++;
		start[rows] = start[rows - 1];
	}

	/** Adds an entry to the row begun last. */
	void add(int column, double value) {
		int k = start[rows];
		if (k == col.length) {
			col = Arrays.copyOf(col, 2 * k);
			val = Arrays.copyOf(val, 2 * k);
		}
		col[k] = column;
		val[k] = value;
		start[rows]++;
	}

	int nonZeros() {
		return start[rows];
	}

	/** The product of one row with a vector. */
	double dot(int row, double[] x) {
		double s = 0;
		for (int k = start[row]; k < start[row + 1]; k++) {
			s += val[k] * x[col[k]];
		}
		return s;
	}

	double[] times(double[] x) {
		double[] y = new double[rows];
		times(x, y);
		return y;
	}

	void times(double[] x, double[] y) {
		for (int r = 0; r < rows; r++) {
			y[r] = dot(r, x);
		}
	}

	/** y += a * M^t x */
	void addTransposeTimes(double[] x, double a, double[] y) {
		for (int r = 0; r < rows; r++) {
			double s = a * x[r];
			for (int k = start[r]; k < start[r + 1]; k++) {
				y[col[k]] += val[k] * s;
			}
		}
	}
}
