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

import org.geoframe.closureequation.equationstate.EquationState;

/**
 * A test equation of state shaped like the internal energy of a freezing cell:
 * U(x) = c x + L / (1 + exp(-(x - x*) / w)), convex below its inflection x* and
 * concave above, with the Jordan decomposition U = U1 - U2 of Casulli and
 * Zanolli (2010): p = U' below x* and U'(x*) above, q = p - U'.
 *
 * <p>
 * With large L and small w it is as stiff as a snow cell near 0 °C. The second
 * argument y and the parameter id are not used.
 */
final class SigmoidEquationState extends EquationState {

	private final double capacity;
	private final double latent;
	private final double width;
	private final double inflection;

	SigmoidEquationState(double capacity, double latent, double width, double inflection) {
		super(null);
		this.capacity = capacity;
		this.latent = latent;
		this.width = width;
		this.inflection = inflection;
	}

	private double sigmoid(double x) {
		return 1.0 / (1.0 + Math.exp(-(x - inflection) / width));
	}

	@Override
	public double equationState(double x, double y, int id, int element) {
		return capacity * x + latent * sigmoid(x);
	}

	@Override
	public double dEquationState(double x, double y, int id, int element) {
		double s = sigmoid(x);
		return capacity + latent * s * (1.0 - s) / width;
	}

	@Override
	public double ddEquationState(double x, double y, int id, int element) {
		double s = sigmoid(x);
		return latent * s * (1.0 - s) * (1.0 - 2.0 * s) / (width * width);
	}

	@Override
	public double p(double x, double y, int id, int element) {
		return dEquationState(Math.min(x, inflection), y, id, element);
	}

	@Override
	public double pIntegral(double x, double y, int id, int element) {
		if (x <= inflection) {
			return equationState(x, y, id, element);
		}
		return equationState(inflection, y, id, element) + dEquationState(inflection, y, id, element) * (x - inflection);
	}

	@Override
	public void computeXStar(double y, int id, int element) {
		// x* does not depend on y
	}

	@Override
	public double initialGuess(double x, int id, int element) {
		return Math.max(x, inflection);
	}
}
