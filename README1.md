# # MATLAB Implementation of an Infeasible Interior-Point Method based on (1/t)-bound kernel functions for Convex Quadratic Optimization

## Author

**Nawel Boudjellal**

## Affiliation

University of Akli Mohand Oulhadj – Bouira, Algeria

## 1. Description

This repository contains the MATLAB implementation of an infeasible interior-point method for solving convex quadratic optimization (CQP) problems.

The proposed method is based on a kernel function approach and uses full Newton steps.

## 2. Problem Formulation

The convex quadratic optimization problem considered in this work is formulated as follows:

**Objective function:**

$$
\min_{x}\quad \frac{1}{2}x^TQx+c^Tx
$$

**Subject to:**

$$
Ax=b,\qquad x\geq 0.
$$

where:

- \(Q\) is a symmetric positive semidefinite matrix.
- \(A\) is a full row-rank matrix.
- \(b\) and \(c\) are given vectors.
- \(x\) is the vector of decision variables.

## 3. Repository Contents

- **`Main_Infeasible_IPM_CQO.m`**: The main MATLAB program implementing the proposed algorithm and  **`Examples.m `** containing the numerical examples.

## 4. Requirements

- MATLAB.

## 5. How to Run

1. Download or clone this repository.
2. Open MATLAB.
3. Set the repository folder as the current working directory.
4. Open `Main_IPM_CQO.m`.
5. Select the desired numerical example from the file **`Examples.m `**.
5. Run the program.

## 6. Numerical Examples

The Examples file includes a 4  numerical examples of of convex quadratic optimization problems used to test the proposed algorithm.
## Numerical Results

The numerical results reported by the algorithm include:

Primal objective value:

$$
f(x)=\frac{1}{2}x^TQx+c^Tx
$$

Dual objective value:

$$
g(y)=-\frac{1}{2}x^TQx+b^Ty
$$

Duality gap:

$$
x^Ts
$$

Number of centering iterations: (IterC)

Number of feasibility iterations: (IterF)

CPU time: measured in seconds.

Primal residual:

$$
\left\|Ax-b\right\|
$$


Dual residual:

$$
\left\|Qx+c-A^Ty-s\right\|
$$

Complementarity norm:

$$\left\|XSe\right\|$$