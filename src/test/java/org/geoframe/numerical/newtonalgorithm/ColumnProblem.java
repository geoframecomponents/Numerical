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

import java.util.Arrays;
import java.util.List;
import java.util.Random;

import org.geoframe.closureequation.equationstate.EquationState;

/**
 * One implicit step of 1D diffusion through a column of cells with the
 * {@link SigmoidEquationState}: the tridiagonal system of a WHETGEO kernel,
 * with random conductances, start values and old energies drawn from a seed.
 * Two cells, alternated, have different closures.
 */
final class ColumnProblem {

	static final double CAPACITY = 2.0e5;

	final int cells;
	final List<EquationState> closures;
	final double[] start;
	final double[] y;
	final double[] main;
	final double[] upper;
	final double[] lower;
	final double[] rhs;
	final int[] parameterId;
	final int[] closureId;

	ColumnProblem(int cells, long seed) {
		this.cells = cells;
		Random random = new Random(seed);
		closures = List.of(new SigmoidEquationState(CAPACITY, 3.0e7, 0.05, 273.15),
				new SigmoidEquationState(1.5 * CAPACITY, 1.0e7, 0.2, 273.0));
		start = new double[cells];
		y = new double[cells];
		main = new double[cells];
		upper = new double[cells];
		lower = new double[cells];
		rhs = new double[cells];
		parameterId = new int[cells];
		closureId = new int[cells];
		double timeDelta = 3600.0;
		double[] conductance = new double[cells + 1];
		for (int i = 0; i <= cells; i++) {
			conductance[i] = (0.2 + 2.0 * random.nextDouble()) / 0.1;
		}
		conductance[0] = 0.0; // no flux at the bottom
		for (int i = 0; i < cells; i++) {
			closureId[i] = i % 2;
			start[i] = 268.0 + 10.0 * random.nextDouble();
			double oldState = closures.get(closureId[i]).equationState(start[i], 0.0, 0, i);
			lower[i] = i > 0 ? -conductance[i] * timeDelta : 0.0;
			upper[i] = i < cells - 1 ? -conductance[i + 1] * timeDelta : 0.0;
			main[i] = conductance[i] * timeDelta + conductance[i + 1] * timeDelta;
			rhs[i] = oldState;
		}
		// top: Dirichlet value through the last conductance, energy in the source
		rhs[cells - 1] += conductance[cells] * timeDelta * (270.0 + 8.0 * random.nextDouble());
	}

	/** A fresh copy of the start values: the solver works in place. */
	double[] x() {
		return Arrays.copyOf(start, cells);
	}
}
