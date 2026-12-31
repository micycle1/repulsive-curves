package com.github.micycle1.repulsivecurves;

import java.util.function.IntConsumer;
import java.util.stream.IntStream;

final class Parallel {

	private Parallel() {
	}

	/** Runs body(0..n-1), in parallel if the estimated total work (in rough flops) justifies it. */
	static void range(int n, double work, IntConsumer body) {
		if (work > 50_000 && n > 1) {
			IntStream.range(0, n).parallel().forEach(body);
		} else {
			for (int i = 0; i < n; i++) {
				body.accept(i);
			}
		}
	}

	/** Splits 0..n-1 into chunks for load balancing. */
	static void chunks(int n, int chunk, double work, RangeConsumer body) {
		int count = (n + chunk - 1) / chunk;
		range(count, work, c -> body.accept(c * chunk, Math.min(n, (c + 1) * chunk)));
	}

	interface RangeConsumer {
		void accept(int from, int to);
	}
}
