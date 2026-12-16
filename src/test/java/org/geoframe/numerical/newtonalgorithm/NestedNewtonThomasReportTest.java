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
 * The solver reports whether it converged, in how many iterations, and with
 * which residual.
 */
public class NestedNewtonThomasReportTest {

	private static NestedNewtonThomas solve(ColumnProblem problem, int nested, double tolerance, int cap) {
		NestedNewtonThomas solver = new NestedNewtonThomas(nested, tolerance, cap, problem.cells, problem.closures,
				1.0);
		solver.set(problem.x(), problem.y.clone(), problem.main.clone(), problem.upper.clone(),
				problem.lower.clone(), problem.rhs.clone(), problem.cells, problem.parameterId.clone(),
				problem.closureId.clone());
		solver.solver();
		return solver;
	}

	@Test
	public void reportsConvergence() {
		ColumnProblem problem = new ColumnProblem(12, 3);
		NestedNewtonThomas solver = solve(problem, 1, 1e-3, 50);
		assertTrue(solver.converged());
		assertTrue(solver.outerIterations() >= 1 && solver.outerIterations() < 50);
		assertTrue(solver.innerIterations() >= solver.outerIterations());
		assertTrue(solver.residual() < 1e-3);
	}

	@Test
	public void reportsTheIterationCap() {
		ColumnProblem problem = new ColumnProblem(12, 3);
		NestedNewtonThomas solver = solve(problem, 1, 1e-12, 1);
		assertFalse(solver.converged());
		assertEquals(1, solver.outerIterations());
		assertTrue(solver.residual() >= 1e-12);
	}

	@Test
	public void plainNewtonHasNoInnerIterations() {
		ColumnProblem problem = new ColumnProblem(5, 7);
		NestedNewtonThomas solver = solve(problem, 0, 1e-3, 1);
		assertFalse(solver.converged());
		assertEquals(0, solver.innerIterations());
	}

	@Test
	public void theReportIsResetAtEverySolve() {
		ColumnProblem problem = new ColumnProblem(12, 3);
		// solve() returns a converged solver: solving once more from its values gives a solution
		double[] solution = solve(problem, 1, 1e-6, 50).solver().clone();
		NestedNewtonThomas solver = new NestedNewtonThomas(0, 1e-3, 1, problem.cells, problem.closures, 1.0);
		solver.set(problem.x(), problem.y.clone(), problem.main.clone(), problem.upper.clone(),
				problem.lower.clone(), problem.rhs.clone(), problem.cells, problem.parameterId.clone(),
				problem.closureId.clone());
		solver.solver();
		assertFalse(solver.converged());
		// the plain Newton has no initial guess: started from a solution it stops at once
		solver.set(solution, problem.y.clone(), problem.main.clone(), problem.upper.clone(), problem.lower.clone(),
				problem.rhs.clone(), problem.cells, problem.parameterId.clone(), problem.closureId.clone());
		solver.solver();
		assertTrue(solver.converged());
		assertEquals(0, solver.outerIterations());
	}
}
