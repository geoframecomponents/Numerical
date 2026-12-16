package org.geoframe.numerical.newtonalgorithm;

import java.util.List;

import org.geoframe.closureequation.equationstate.EquationState;
import org.geoframe.numerical.linearsystemsolver.Thomas;

/*
 * GNU GPL v3 License
 *
 * Copyright 2020  Niccolo` Tubini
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


/**
 * This class carries out the Nested-Newton algorithm
 * (A NESTED NEWTON-TYPE ALGORITHM FOR FINITE VOLUME METHODS SOLVING RICHARDS' EQUATION IN MIXED FORM, Casulli V., Zanolli P., Journal Scientific Computing, 2010)
 *  @author Niccolo' Tubini
 */

public class NestedNewtonThomas {
	private double outerResidual;
	private double innerResidual;

	private int nestedNewton;
	private int MAXITER_NEWT;
	private int KMAX;

	private double newtonTolerance;

	private double[] x;
	private double[] y;
	private double[] dx;
	private double[] mainDiagonal;
	private double[] upperDiagonal;
	private double[] lowerDiagonal;
	private double[] rhss;


	private double[] fs;
	private double[] fks;
	private double[] bb;
	private double[] cc;
	private double[] dis;
	private int[] equationStateID;
	private int[] parameterID;
	private double[] x_outer;

	private double delta;

	private List<EquationState> equationState;
	private Thomas thomasAlg = new Thomas();

	private static final double EPSILON = Math.ulp(1.0);

	private boolean cellConvergence = false;
	private double roundOffSafety;
	private boolean cellsWithin;

	private BoundaryTerm topTerm = null;

	private boolean converged;
	private int outerIterations;
	private int innerIterations;
	private double residual;



	public NestedNewtonThomas(int nestedNewton, double newtonTolerance, int MAXITER_NEWT, int VECTOR_LENGTH, List<EquationState> equationState, double delta){

		this.nestedNewton = nestedNewton;
		this.newtonTolerance = newtonTolerance;
		this.MAXITER_NEWT = MAXITER_NEWT;
		//		this.NUM_CONTROL_VOLUMES = VECTOR_LENGTH;
		this.equationState = equationState;
		this.delta = delta;


		x = new double[VECTOR_LENGTH];
		dx = new double[VECTOR_LENGTH];
		fs = new double[VECTOR_LENGTH];
		fks = new double[VECTOR_LENGTH];
		bb = new double[VECTOR_LENGTH]; 
		cc = new double[VECTOR_LENGTH];
		dis = new double[VECTOR_LENGTH];
		x_outer = new double[VECTOR_LENGTH];
	}




	public void set(double[] x, double[] y, double[] mainDiagonal, double[] upperDiagonal, double[] lowerDiagonal, double[] rhss, int KMAX, int[] parameterID, int[] equationStateID){

		this.x = x;
		this.y = y;
		this.mainDiagonal = mainDiagonal;
		this.upperDiagonal = upperDiagonal;
		this.lowerDiagonal = lowerDiagonal;
		this.rhss = rhss;

		this.KMAX = KMAX;
		
		this.parameterID = parameterID;
		this.equationStateID = equationStateID;

	}



	/**
	 * Replaces the test on the Euclidean norm of the residual with a test per
	 * cell, in both the outer and the inner iterations:
	 *
	 * <pre>
	 * |F_i| &lt;= tolerance + roundOffSafety * eps * (S_i + |J_ii| |x_i|)
	 * </pre>
	 *
	 * where eps is the machine epsilon, S_i the sum of the absolute values of the
	 * terms of F_i and J_ii the diagonal of its Jacobian. The second term is the
	 * round-off floor of the cell: the residual of a cell cannot be evaluated more
	 * accurately than that, so a test with an absolute tolerance below it is never
	 * met. It happens with steep equations of state, such as the internal energy
	 * of a cell near the melting point, and in columns where cells with large
	 * values dominate the norm. With the test per cell the tolerance is per cell
	 * too, in the units of F.
	 *
	 * <p>
	 * By default the norm test is used, as in numerical 1.1.0.
	 *
	 * @param roundOffSafety the factor of the round-off floor, at least 0. The
	 *                       round-off of a sum of n terms is at most about n eps
	 *                       S_i, with n below 10 here, plus a few eps for the
	 *                       equation of state: 64 is that with a margin. The
	 *                       solution depends little on it
	 */
	public void setCellConvergence(double roundOffSafety) {
		if (!(roundOffSafety >= 0.0) || Double.isInfinite(roundOffSafety)) {
			throw new IllegalArgumentException("roundOffSafety must be finite and >= 0, got " + roundOffSafety);
		}
		this.cellConvergence = true;
		this.roundOffSafety = roundOffSafety;
	}

	/**
	 * Adds a nonlinear term to the row of the top cell (the last one, KMAX-1),
	 * solved implicitly with the rest of the system. Convergence is guaranteed for
	 * a non-increasing and concave term: see {@link BoundaryTerm}. The
	 * linear part of the boundary condition stays in the diagonals and in the
	 * right-hand side given to {@link #set}.
	 *
	 * @param term the term, or null for none (the default)
	 */
	public void setTopBoundaryTerm(BoundaryTerm term) {
		this.topTerm = term;
	}

	/**
	 * Solves the system set with {@link #set}. The solution overwrites the array x
	 * given to {@code set} and is returned.
	 *
	 * <p>
	 * The solver stops when the outer residual meets the tolerance or after
	 * {@code MAXITER_NEWT} outer iterations, whichever comes first, and returns
	 * the last iterate in both cases: {@link #converged()} tells which.
	 */
	public double[] solver(){

		converged = false;
		outerIterations = MAXITER_NEWT;
		innerIterations = 0;

		/*
		 *  Initial guess
		 */
		if(nestedNewton == 0) {

		} else {
			for(int element = 0; element < KMAX; element++) {
				x[element] = equationState.get(equationStateID[element]).initialGuess(x[element],parameterID[element],element);
			}
		}

		/* 
		 * OUTER CYCLE
		 */
		for(int i = 0; i < MAXITER_NEWT; i++) {
			// the rows are summed in this order: interior cells, bottom, top; with a single
			// cell (KMAX == 1) its row has neither neighbour
			outerResidual = 0.0;
			cellsWithin = true;
			for(int element = 1; element < KMAX-1; element++) {
				fs[element] = outerRow(element, true, true);
				outerResidual += fs[element]*fs[element];
			}
			fs[0] = outerRow(0, false, KMAX > 1);
			outerResidual += fs[0]*fs[0];
			if(KMAX > 1) {
				fs[KMAX-1] = outerRow(KMAX-1, true, false);
				outerResidual += fs[KMAX-1]*fs[KMAX-1];
			}

			outerResidual = Math.pow(outerResidual,0.5);
			residual = outerResidual;
			if(cellConvergence ? cellsWithin : outerResidual < newtonTolerance) {
				converged = true;
				outerIterations = i;
				break;
			}

			if(nestedNewton == 0){

				bb = mainDiagonal.clone();
				cc = upperDiagonal.clone();
				for(int y = 0; y < KMAX; y++) {
					bb[y] += dis[y];
				}
				thomasAlg.set(cc,bb,lowerDiagonal,fs,KMAX);
				dx = thomasAlg.solver();

				//// UPDATE SOLUTION////
				for(int element = 0; element < KMAX; element++) {
					x[element] = x[element] - dx[element]*delta; //if multiply by delta you get the globally convergent Newton aka Newton damped.
				}

			} else {
				x_outer = x.clone();

				//// INNER CYCLE ////
				for(int j = 0; j < MAXITER_NEWT; j++) {
					innerResidual = 0.0;
					cellsWithin = true;
					for(int element=1; element < KMAX-1; element++) {
						fks[element] = innerRow(element, true, true);
						innerResidual += fks[element]*fks[element];
					}
					fks[0] = innerRow(0, false, KMAX > 1);
					innerResidual += fks[0]*fks[0];
					if(KMAX > 1) {
						fks[KMAX-1] = innerRow(KMAX-1, true, false);
						innerResidual += fks[KMAX-1]*fks[KMAX-1];
					}

					innerResidual = Math.pow(innerResidual,0.5);

					if(cellConvergence ? cellsWithin : innerResidual < newtonTolerance) {
						break;
					}

					//// THOMAS ALGORITHM////
					// Attention: the main diagonal of the coefficient matrix must not change!! The same for the upper diagonal

					bb = mainDiagonal.clone();
					cc = upperDiagonal.clone();
					for(int element = 0; element < KMAX; element++) {
						bb[element] += dis[element];
					}
					thomasAlg.set(cc,bb,lowerDiagonal,fks,KMAX);
					dx = thomasAlg.solver();
					innerIterations++;

					//// UPDATE solution ////
					for(int element = 0; element < KMAX; element++) {
						x[element] = x[element] - dx[element];
					}
				}
			} //// INNER CYCLE END ////
		}
		return x;
	}

	/**
	 * Residual of one row for the outer iteration, with the derivative of the
	 * equation of state in {@code dis}. The terms are added in the order of
	 * numerical 1.1.0, so that the result is the same to the last bit.
	 */
	private double outerRow(int element, boolean hasLower, boolean hasUpper) {
		EquationState state = equationState.get(equationStateID[element]);
		double stateValue = state.equationState(x[element],y[element],parameterID[element],element);
		double f = stateValue - rhss[element];
		double lower = hasLower ? lowerDiagonal[element]*x[element-1] : 0.0;
		double upper = hasUpper ? upperDiagonal[element]*x[element+1] : 0.0;
		if(hasLower) {
			f += lower;
		}
		f += mainDiagonal[element]*x[element];
		if(hasUpper) {
			f += upper;
		}
		dis[element] = state.dEquationState(x[element],y[element],parameterID[element],element);
		double boundary = boundaryTerm(element);
		f -= boundary; // exact without a term: f - 0.0 == f
		if(cellConvergence) {
			double terms = Math.abs(boundary) + Math.abs(stateValue) + Math.abs(rhss[element]) + Math.abs(lower)
					+ Math.abs(mainDiagonal[element]*x[element]) + Math.abs(upper);
			if(nestedNewton != 0) {
				// the inner iterations see U as pIntegral - qIntegral, whose terms can be much
				// larger than U: the outer test cannot ask for more than the inner one can give
				terms += Math.abs(state.pIntegral(x[element],y[element],parameterID[element],element))
						+ Math.abs(state.qIntegral(x[element],y[element],parameterID[element],element));
			}
			checkCell(f, terms, mainDiagonal[element] + dis[element], x[element]);
		}
		return f;
	}

	/**
	 * Residual of one row for the inner iteration, linearised around the outer
	 * iterate {@code x_outer}, with the derivative of the linearised equation of
	 * state in {@code dis}.
	 */
	private double innerRow(int element, boolean hasLower, boolean hasUpper) {
		EquationState state = equationState.get(equationStateID[element]);
		double pIntegral = state.pIntegral(x[element],y[element],parameterID[element],element);
		double qLinear = state.qIntegral(x_outer[element],y[element],parameterID[element],element) + state.q(x_outer[element],y[element],parameterID[element],element)*(x[element]-x_outer[element]);
		double f = pIntegral - qLinear - this.rhss[element];
		double lower = hasLower ? lowerDiagonal[element]*x[element-1] : 0.0;
		double upper = hasUpper ? upperDiagonal[element]*x[element+1] : 0.0;
		if(hasLower) {
			f += lower;
		}
		f += mainDiagonal[element]*x[element];
		if(hasUpper) {
			f += upper;
		}
		dis[element] = ( state.p(x[element],y[element],parameterID[element],element) - state.q(x_outer[element],y[element],parameterID[element],element) );
		double boundary = boundaryTerm(element);
		f -= boundary; // exact without a term: f - 0.0 == f
		if(cellConvergence) {
			double terms = Math.abs(boundary) + Math.abs(pIntegral) + Math.abs(qLinear) + Math.abs(rhss[element]) + Math.abs(lower)
					+ Math.abs(mainDiagonal[element]*x[element]) + Math.abs(upper);
			checkCell(f, terms, mainDiagonal[element] + dis[element], x[element]);
		}
		return f;
	}

	/**
	 * The value of the top boundary term at the top cell, with its derivative
	 * subtracted from {@code dis}; 0 for the other cells and without a term.
	 */
	private double boundaryTerm(int element) {
		if(topTerm == null || element != KMAX-1) {
			return 0.0;
		}
		dis[element] -= topTerm.derivative(x[element]);
		return topTerm.value(x[element]);
	}

	/** Clears {@code cellsWithin} if the residual of a cell exceeds its bound. */
	private void checkCell(double f, double terms, double diagonal, double value) {
		double bound = newtonTolerance + roundOffSafety * EPSILON * (terms + Math.abs(diagonal) * Math.abs(value));
		if(!(Math.abs(f) <= bound)) {
			cellsWithin = false;
		}
	}

	/**
	 * Whether the last call to {@link #solver()} met the convergence test on the
	 * outer residual (the norm test, or the test per cell of
	 * {@link #setCellConvergence}). When false the solver stopped at {@code MAXITER_NEWT} outer
	 * iterations and the returned values are not a solution of the system.
	 */
	public boolean converged() {
		return converged;
	}

	/**
	 * Outer (Newton) updates of the solution in the last call to
	 * {@link #solver()}: 0 when the initial guess already met the tolerance,
	 * {@code MAXITER_NEWT} when the tolerance was not met.
	 */
	public int outerIterations() {
		return outerIterations;
	}

	/**
	 * Inner (linearised) updates of the solution in the last call to
	 * {@link #solver()}, summed over the outer iterations; 0 for the plain Newton
	 * method ({@code nestedNewton == 0}).
	 */
	public int innerIterations() {
		return innerIterations;
	}

	/**
	 * Euclidean norm of the outer residual at the last check of the last call to
	 * {@link #solver()}: below the tolerance when {@link #converged()}, the
	 * residual before the last update otherwise.
	 */
	public double residual() {
		return residual;
	}

}
