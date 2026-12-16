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

import static org.junit.Assert.assertArrayEquals;

import org.junit.Test;

/**
 * With the default settings the solver gives, bit for bit, the solution of
 * numerical 1.1.0 ({@link NestedNewtonThomasReference}): on columns of 2 to 40
 * cells, with the nested and the plain Newton, with tolerances that are met and
 * with iteration caps that stop the solver before convergence.
 */
public class NestedNewtonThomasDefaultTest {

	private static final int[] CELLS = { 2, 3, 5, 12, 40 };
	private static final double[] TOLERANCES = { 1e-3, 1e-9 };
	private static final int[] CAPS = { 2, 50 };

	@Test
	public void defaultsReproduceTheReleasedSolver() {
		int compared = 0;
		for (int cells : CELLS) {
			for (long seed = 1; seed <= 20; seed++) {
				ColumnProblem problem = new ColumnProblem(cells, seed);
				for (int nested = 0; nested <= 1; nested++) {
					for (double tolerance : TOLERANCES) {
						for (int cap : CAPS) {
							double[] expected = reference(problem, nested, tolerance, cap);
							double[] actual = current(problem, nested, tolerance, cap);
							assertArrayEquals("cells " + cells + ", seed " + seed + ", nested " + nested
									+ ", tolerance " + tolerance + ", cap " + cap, expected, actual, 0.0);
							compared++;
						}
					}
				}
			}
		}
		org.junit.Assert.assertEquals(CELLS.length * 20 * 2 * TOLERANCES.length * CAPS.length, compared);
	}

	static double[] reference(ColumnProblem problem, int nested, double tolerance, int cap) {
		NestedNewtonThomasReference solver = new NestedNewtonThomasReference(nested, tolerance, cap,
				problem.cells, problem.closures, 1.0);
		solver.set(problem.x(), problem.y.clone(), problem.main.clone(), problem.upper.clone(),
				problem.lower.clone(), problem.rhs.clone(), problem.cells, problem.parameterId.clone(),
				problem.closureId.clone());
		return solver.solver().clone();
	}

	static double[] current(ColumnProblem problem, int nested, double tolerance, int cap) {
		NestedNewtonThomas solver = new NestedNewtonThomas(nested, tolerance, cap, problem.cells,
				problem.closures, 1.0);
		solver.set(problem.x(), problem.y.clone(), problem.main.clone(), problem.upper.clone(),
				problem.lower.clone(), problem.rhs.clone(), problem.cells, problem.parameterId.clone(),
				problem.closureId.clone());
		return solver.solver().clone();
	}
}
