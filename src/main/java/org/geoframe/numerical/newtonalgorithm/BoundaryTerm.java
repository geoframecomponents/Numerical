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
 * <b>Conditions on g.</b> Over the values x can take,
 * <ol>
 * <li>g is non-increasing, g' &lt;= 0: what enters decreases as the cell
 * warms;</li>
 * <li>g is concave (-g convex), g' non-increasing.</li>
 * </ol>
 *
 * <p>
 * <b>Why.</b> The nested Newton method (Casulli and Zanolli, 2010) writes the
 * derivative of the equation of state as U' = p - q, with p and q non-negative
 * and non-decreasing, and linearises only the part of q in the outer iterations.
 * The solver adds -g to the part of p: the top row is solved with p - g' in
 * place of p, while q and the matrix A do not change. With (1) p - g' is
 * non-negative, with (2) it is non-decreasing, so the split is again one the
 * method admits. The theorem also asks for p bounded on the whole real line.
 * The derivative of a term such as -x^4 is not, but g can be thought of as
 * extended linearly outside a range that contains the solution, which leaves the
 * solution as it is.
 *
 * <p>
 * The conditions are sufficient, not necessary. With (1) alone the row is still
 * strictly increasing in x and the solution unique, but the iterations have no
 * guarantee: check {@link NestedNewtonThomas#converged()}. A balance whose
 * coefficients change at a threshold needs care: a drop of -g' there breaks (2),
 * and a jump of g, such as the latent heat passing from sublimation to
 * evaporation at the melting point, can leave the row without a solution. Where
 * the side beyond the threshold is not admitted, extending g linearly from the
 * threshold restores both conditions.
 */
public interface BoundaryTerm {

	/** g(x), in the units of the row. */
	double value(double x);

	/** dg/dx, not positive and non-increasing in x. */
	double derivative(double x);
}
