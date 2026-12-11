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

/**
 * A nonlinear term g(x) of a boundary row, solved implicitly with the rest of
 * the system: the row of the boundary cell reads
 *
 * <pre>
 * U(x) + A x = rhs + g(x)
 * </pre>
 *
 * where g is what enters the cell through the boundary over the time step, in
 * the units of the row (for heat, the time step times the flux, J m-2), as a
 * function of the value x of the boundary cell. An example is the surface
 * energy balance, which depends on the fourth power of the surface temperature.
 *
 * <p>
 * g must be non-increasing (derivative &lt;= 0): what enters decreases as the
 * cell warms. Then -g' adds to the diagonal of the Jacobian and the system keeps
 * the properties the nested Newton method relies on.
 */
public interface BoundaryTerm {

	/** g(x), in the units of the row. */
	double value(double x);

	/** dg/dx, not positive. */
	double derivative(double x);
}
