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
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

/**
 * The test per cell ({@link NestedNewtonThomas#setCellConvergence}) is met where
 * the norm test with the same tolerance is below round-off and is never met.
 */
public class NestedNewtonThomasCellConvergenceTest {

	/** Below the round-off of rows whose terms are about 1e7 to 1e10 (one ulp of 5e7 is 7e-9). */
	private static final double TOLERANCE = 1e-9;

	private static NestedNewtonThomas solver(ColumnProblem problem, double[] x, boolean perCell) {
		return solver(problem, x, perCell, 64.0);
	}

	private static NestedNewtonThomas solver(ColumnProblem problem, double[] x, boolean perCell, double safety) {
		NestedNewtonThomas solver = new NestedNewtonThomas(1, TOLERANCE, 50, problem.cells, problem.closures, 1.0);
		if (perCell) {
			solver.setCellConvergence(safety);
		}
		solver.set(x, problem.y.clone(), problem.main.clone(), problem.upper.clone(), problem.lower.clone(),
				problem.rhs.clone(), problem.cells, problem.parameterId.clone(), problem.closureId.clone());
		return solver;
	}

	@Test
	public void theNormTestBelowRoundOffIsNeverMet() {
		int notConverged = 0;
		for (long seed = 1; seed <= 20; seed++) {
			ColumnProblem problem = new ColumnProblem(12, seed);
			NestedNewtonThomas solver = solver(problem, problem.x(), false);
			solver.solver();
			if (!solver.converged()) {
				notConverged++;
			}
		}
		assertTrue("the norm test should fail in most columns, failed in " + notConverged, notConverged >= 15);
	}

	@Test
	public void theTestPerCellIsMetWithTheSameSolution() {
		for (long seed = 1; seed <= 20; seed++) {
			ColumnProblem problem = new ColumnProblem(12, seed);
			double[] byCell = problem.x();
			NestedNewtonThomas perCell = solver(problem, byCell, true);
			perCell.solver();
			assertTrue("seed " + seed, perCell.converged());
			assertTrue("seed " + seed, perCell.outerIterations() < 50);
			double[] byNorm = problem.x();
			solver(problem, byNorm, false).solver();
			for (int i = 0; i < problem.cells; i++) {
				// the two solutions differ by a few round-off units
				assertEquals("seed " + seed + ", cell " + i, byNorm[i], byCell[i], 1e-9 * Math.abs(byNorm[i]));
			}
		}
	}

	/** From 1 to 1024 the factor changes neither the convergence nor, beyond 1e-11, the solution. */
	@Test
	public void theSolutionDoesNotDependOnTheSafetyFactor() {
		for (int cells : new int[] { 2, 12, 40 }) {
			for (long seed = 1; seed <= 50; seed++) {
				ColumnProblem problem = new ColumnProblem(cells, seed);
				double[] expected = problem.x();
				solver(problem, expected, true, 64.0).solver();
				for (double safety : new double[] { 1.0, 8.0, 1024.0 }) {
					double[] x = problem.x();
					NestedNewtonThomas solver = solver(problem, x, true, safety);
					solver.solver();
					assertTrue("cells " + cells + ", seed " + seed + ", safety " + safety, solver.converged());
					for (int i = 0; i < cells; i++) {
						assertEquals("cells " + cells + ", seed " + seed + ", safety " + safety + ", cell " + i,
								expected[i], x[i], 1e-11 * Math.abs(expected[i]));
					}
				}
			}
		}
	}

	@Test
	public void aLargeToleranceStillStopsAtOnce() {
		ColumnProblem problem = new ColumnProblem(12, 4);
		double[] solution = problem.x();
		solver(problem, solution, true).solver();
		NestedNewtonThomas plain = new NestedNewtonThomas(0, 1e3, 5, problem.cells, problem.closures, 1.0);
		plain.setCellConvergence(64.0);
		plain.set(solution, problem.y.clone(), problem.main.clone(), problem.upper.clone(), problem.lower.clone(),
				problem.rhs.clone(), problem.cells, problem.parameterId.clone(), problem.closureId.clone());
		plain.solver();
		assertTrue(plain.converged());
		assertEquals(0, plain.outerIterations());
	}

	@Test(expected = IllegalArgumentException.class)
	public void rejectsANegativeSafety() {
		new NestedNewtonThomas(1, TOLERANCE, 50, 3, new ColumnProblem(3, 1).closures, 1.0).setCellConvergence(-1.0);
	}

	@Test
	public void theDefaultIsTheNormTest() {
		ColumnProblem problem = new ColumnProblem(12, 2);
		NestedNewtonThomas solver = solver(problem, problem.x(), false);
		solver.solver();
		assertFalse(solver.converged());
	}
}
