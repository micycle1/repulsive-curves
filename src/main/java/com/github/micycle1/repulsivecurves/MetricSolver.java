package com.github.micycle1.repulsivecurves;

/** Solves for steps that are smallest in the Sobolev metric A, subject to linearised constraints B. */
interface MetricSolver {

	/** The constrained Sobolev gradient: x with A x + B^t l = g and B x = 0. */
	double[] gradient(double[] g);

	/** The smallest correction that changes the constraint values by phi: x with A x + B^t l = 0 and B x = phi. */
	double[] correction(double[] phi);
}
