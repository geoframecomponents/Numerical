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

import org.junit.Test;

/**
 * The nonlinear top boundary term ({@link NestedNewtonThomas#setTopBoundaryTerm})
 * is solved implicitly with the column.
 */
public class NestedNewtonThomasBoundaryTermTest {

	private static final double TIME_DELTA = 3600.0;

	/** Exchange with the air: g(x) = Δt h (xAir - x), linear. */
	private static BoundaryTerm exchange(double h, double air) {
		return new BoundaryTerm() {
			@Override
			public double value(double x) {
				return TIME_DELTA * h * (air - x);
			}

			@Override
			public double derivative(double x) {
				return -TIME_DELTA * h;
			}
		};
	}

	/** Longwave balance: g(x) = Δt σ (L_in/σ - x⁴), the fourth power of the surface temperature. */
	private static BoundaryTerm longwave(double incoming) {
		double sigma = 5.670374419e-8;
		return new BoundaryTerm() {
			@Override
			public double value(double x) {
				return TIME_DELTA * (incoming - sigma * x * x * x * x);
			}

			@Override
			public double derivative(double x) {
				return -TIME_DELTA * 4.0 * sigma * x * x * x;
			}
		};
	}

	private static NestedNewtonThomas solver(ColumnProblem problem, int nested, double[] x, double[] main,
			double[] rhs) {
		NestedNewtonThomas solver = new NestedNewtonThomas(nested, 1e-6, 100, problem.cells, problem.closures, 1.0);
		solver.setCellConvergence(64.0);
		solver.set(x, problem.y.clone(), main, problem.upper.clone(), problem.lower.clone(), rhs, problem.cells,
				problem.parameterId.clone(), problem.closureId.clone());
		return solver;
	}

	@Test
	public void aLinearTermGivesTheSolutionOfTheLinearRow() {
		double h = 10.0;
		double air = 265.0;
		for (long seed = 1; seed <= 10; seed++) {
			ColumnProblem problem = new ColumnProblem(8, seed);
			int top = problem.cells - 1;
			for (int nested = 0; nested <= 1; nested++) {
				double[] withTerm = problem.x();
				NestedNewtonThomas solver = solver(problem, nested, withTerm, problem.main.clone(),
						problem.rhs.clone());
				solver.setTopBoundaryTerm(exchange(h, air));
				solver.solver();
				assertTrue(solver.converged());

				double[] main = problem.main.clone();
				double[] rhs = problem.rhs.clone();
				main[top] += TIME_DELTA * h;
				rhs[top] += TIME_DELTA * h * air;
				double[] inRow = problem.x();
				solver(problem, nested, inRow, main, rhs).solver();
				for (int i = 0; i < problem.cells; i++) {
					assertEquals("seed " + seed + ", nested " + nested + ", cell " + i, inRow[i], withTerm[i],
							1e-9 * inRow[i]);
				}
			}
		}
	}

	@Test
	public void aNonlinearTermIsSolvedImplicitly() {
		for (long seed = 1; seed <= 10; seed++) {
			ColumnProblem problem = new ColumnProblem(8, seed);
			int top = problem.cells - 1;
			BoundaryTerm term = longwave(250.0);
			double[] x = problem.x();
			NestedNewtonThomas solver = solver(problem, 1, x, problem.main.clone(), problem.rhs.clone());
			solver.setTopBoundaryTerm(term);
			solver.solver();
			assertTrue("seed " + seed, solver.converged());
			// the top row holds with the term evaluated at the end of the step
			double state = problem.closures.get(problem.closureId[top]).equationState(x[top], 0.0, 0, top);
			double residual = state + problem.lower[top] * x[top - 1] + problem.main[top] * x[top]
					- problem.rhs[top] - term.value(x[top]);
			double scale = Math.abs(state) + Math.abs(problem.rhs[top]) + Math.abs(term.value(x[top]));
			assertEquals("seed " + seed, 0.0, residual, 1e-12 * scale);
		}
	}

	@Test
	public void withoutATermNothingChanges() {
		ColumnProblem problem = new ColumnProblem(8, 3);
		double[] plain = problem.x();
		solver(problem, 1, plain, problem.main.clone(), problem.rhs.clone()).solver();
		double[] cleared = problem.x();
		NestedNewtonThomas solver = solver(problem, 1, cleared, problem.main.clone(), problem.rhs.clone());
		solver.setTopBoundaryTerm(longwave(250.0));
		solver.setTopBoundaryTerm(null);
		solver.solver();
		org.junit.Assert.assertArrayEquals(plain, cleared, 0.0);
	}
}
