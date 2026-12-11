/*
 * GNU GPL v3 License
 *
 * Copyright 2026 GEOframe contributors
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
package org.geoframe.numerical.newtonalgorithm;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.List;

import org.geoframe.closureequation.equationstate.EquationState;
import org.junit.Test;

/**
 * A column of one cell (KMAX == 1): the row has neither neighbour. In 1.1.0 the
 * solver read x[KMAX-2] = x[-1] and failed.
 */
public class NestedNewtonThomasSingleCellTest {

	private static final SigmoidEquationState CLOSURE = new SigmoidEquationState(2.0e5, 3.0e7, 0.05, 273.15);

	/** U(x) + a x = b by bisection, to round-off. */
	private static double root(double a, double b) {
		double low = 200.0;
		double high = 350.0;
		for (int i = 0; i < 200; i++) {
			double middle = 0.5 * (low + high);
			if (CLOSURE.equationState(middle, 0.0, 0, 0) + a * middle - b > 0.0) {
				high = middle;
			} else {
				low = middle;
			}
		}
		return 0.5 * (low + high);
	}

	private static NestedNewtonThomas solver(int nested, double[] x, double a, double b, int length) {
		List<EquationState> closures = List.of(CLOSURE);
		NestedNewtonThomas solver = new NestedNewtonThomas(nested, 1e-6, 100, length, closures, 1.0);
		solver.setCellConvergence(64.0);
		double[] main = new double[length];
		double[] rhs = new double[length];
		main[0] = a;
		rhs[0] = b;
		solver.set(x, new double[length], main, new double[length], new double[length], rhs, 1, new int[length],
				new int[length]);
		return solver;
	}

	@Test
	public void solvesOneCell() {
		double a = 7.2e4; // exchange with a boundary over one hour
		for (double start : new double[] { 265.0, 273.1, 273.2, 280.0 }) {
			for (double target : new double[] { 268.0, 273.14, 273.16, 278.0 }) {
				double b = CLOSURE.equationState(start, 0.0, 0, 0) + a * target;
				double expected = root(a, b);
				for (int nested = 0; nested <= 1; nested++) {
					// arrays longer than KMAX, as the kernels allocate them
					for (int length = 1; length <= 3; length++) {
						double[] x = new double[length];
						x[0] = start;
						NestedNewtonThomas solver = solver(nested, x, a, b, length);
						solver.solver();
						String message = "start " + start + ", target " + target + ", nested " + nested + ", length "
								+ length;
						if (nested == 1) {
							assertTrue(message, solver.converged());
						}
						if (solver.converged()) {
							assertEquals(message, expected, x[0], 1e-9);
						}
					}
				}
			}
		}
	}

	@Test
	public void solvesOneCellWithABoundaryTerm() {
		double sigma = 5.670374419e-8;
		double[] x = { 270.0 };
		NestedNewtonThomas solver = solver(1, x, 0.0, CLOSURE.equationState(270.0, 0.0, 0, 0), 1);
		solver.setTopBoundaryTerm(new BoundaryTerm() {
			@Override
			public double value(double v) {
				return 3600.0 * (300.0 - sigma * v * v * v * v);
			}

			@Override
			public double derivative(double v) {
				return -3600.0 * 4.0 * sigma * v * v * v;
			}
		});
		solver.solver();
		assertTrue(solver.converged());
		double residual = CLOSURE.equationState(x[0], 0.0, 0, 0) - CLOSURE.equationState(270.0, 0.0, 0, 0)
				- 3600.0 * (300.0 - sigma * Math.pow(x[0], 4));
		assertEquals(0.0, residual, 1e-6);
	}
}
