# numerical-electromagnetics
A collection of electromagnetism solvers and visualizers. These include 1D & 2D Laplace equation solvers, 2D & 3D Poisson equation solvers, and a Finite-Difference Time-Domain (FDTD) method solver for Maxwells equations.

## Features

The program has two main parts:

- The Laplace/Poisson Solver.
- The FDTD solver utilizing Yee's method.

The Laplace/Poisson solvers use finite-difference approximations to compute the potential and electric field within a defined domain. Its boundaries of the domain are an n-dimensional cube. 

The 2D Laplace/Poisson and the 3D Poisson calculator also include visualizations with matplotlib, showing the potential and electric field (in 3D there are multiple graphs showing potential, the direction of the electric field along the z-axis, and both have multiple layers at different z values).

The FDTD simulator utilizes Yee's method and its staggered grid. It is a numerical implementation of Faraday's Law of Induction and the Ampère–Maxwell Law.

## Mathematics 

### Laplace and Poisson Solvers

The electrostatic potential is governed by Laplace's and Poisson's equations::
$$
\nabla^2 V = 0
\\
\nabla^2 V = -\frac{\rho}{\varepsilon_0}
$$

The Program uses the Finite Difference Approximation (FDA) to approximate the PDEs over a discrete grid in space.

The 2D Laplacian with uniform spacing ($h$) can be approximated as:
$$
\nabla^2 V \approx \frac{V_{i+1,j}+V_{i-1,j}+V_{i,j+1}+V_{i,j-1}-4V_{i,j}}{h^2}
$$

Where:
$$
V_{i,j}=\frac{1}{4} (V_{i+1,j}+V_{i-1,j}+V_{i,j+1}+V_{i,j-1} + \frac{h^2\rho_{i,j}}{\varepsilon_0})
$$
(When Laplace's equation is being solved, $\rho$ is simply equal to $0$) 

This means that, at an interior grid point, the potential is the average of its four neighbouring points.

The program uses the boundary conditions along the edge of the domain given to then calculate the potential and electric field throughout the domain

### Finite-Difference Time-Domain (FDTD) Method

To be added.

## Examples

To be added.

## Dependencies
- Python 3
- Matplotlib
- Numpy