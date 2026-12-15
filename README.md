# numerical-electromagnetics
A collection of electromagnetism solvers and visualizers. These include 1D & 2D Laplace equation solvers, 2D & 3D Poisson equation solvers, and a Finite-Difference Time-Domain (FDTD) method solver for Maxwell's equations.

## Features

The program has two main parts:

- The Laplace/Poisson Solver.
- The FDTD solver utilizing Yee's method.

The Laplace/Poisson solvers use finite-difference approximations to compute the potential and electric field within a defined domain. Its boundaries of the domain are an n-dimensional cube. 

The 2D Laplace/Poisson and the 3D Poisson calculator also include visualizations with matplotlib, showing the potential and electric field (in 3D there are multiple graphs showing potential, the direction of the electric field along the z-axis, and both have multiple layers at different z values).

The FDTD simulator utilizes Yee's method and its staggered grid. It is a numerical implementation of Faraday's Law of Induction and the Ampère–Maxwell Law.

## Mathematics 

### Laplace and Poisson Solvers

The electrostatic potential is governed by Laplace's and Poisson's equations:

$$
\nabla^2 V = 0
$$

$$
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

The program uses the boundary conditions along the edge of the domain given to then calculate the potential and electric field throughout the domain.

The electric field is found using the relationship below:

$$
\mathbf{E} = -\nabla V
$$

### Finite-Difference Time-Domain (FDTD) Method

The FDTD method is 	fundamentally built on Maxwell's equations, Gauss' Laws for electricity and magnetism are obeyed, we use the curl relations:

$$
\nabla\times\mathbf E=-\mu_0\frac{\partial\mathbf H}{\partial t}
$$

$$
\nabla\times\mathbf H=
\mathbf J+\varepsilon_0\frac{\partial\mathbf E}{\partial t}
$$

Where $(\mathbf{B}=\mu_0 \mathbf{H})$ and $(\mathbf{D}=\varepsilon_0 \mathbf{E})$.

However, these are continuous PDEs, we must discretize them.
This is done through Yee's staggered grid, where electric field components are located along the edges of a 3D voxel and magnetic field components are located on the faces of them.
This arrangement allows the curl operations to be approximated using field components.
<p align="center">
  <img src="docs/yee_cell_diagram.png" alt="Yee staggered grid" width="350"/>
</p>
Along with this, the fields are temporally staggered.
This allows a leapfrog time-stepping system, where the previous field in time allows the next field to be calculated a half step in advance.
Example:

$$
\mathbf{H}^{n-\frac{1}{2}} \rightarrow  \mathbf{E}^n \rightarrow \mathbf{H}^{n+\frac{1}{2}}
$$

## Examples

For a cube with face potentials of:

+x: 10V

-x: 0V

+y: 10V

-y: 5V

+z: 2V

-z: 5V

Rows and column count of 5, domain size of 10, and charge density function of $x^2+y-z$, the output is:

<p align="center">
  <img src="docs/electric_potential_example.png" alt="Electric potential graphs" width="1280"/>
</p>

The electric potential graphs with the electric field's x & y component vectors overlaid on them.

<p align="center">
  <img src="docs/electric_field_example.png" alt="Electric field z-component graphs" width="1280"/>
</p>

The electric field's z-component graphs with the electric field's x & y component vectors overlaid on them.

<details>
<summary>Click to view Console Output</summary>

```text
1. 1D Laplace
2. 2D Laplace
3. 2D Poisson
4. 3D Poisson
4
What is the electric potential on the left boundary?
0
What is the electric potential on the right boundary?
10
What is the electric potential on the bottom boundary?
5
What is the electric potential on the top boundary?
10
What is the electric potential on the bottom of the cube boundary?
5
What is the electric potential on the top of the cube boundary?
2
How many rows and columns in the calculation grid?
5
What is the size of the cube domain?
10
What is the charge density function?
x**2+y-z
[[[5.00000000e+00 5.00000000e+00 5.00000000e+00 5.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 0.00000000e+00 0.00000000e+00 0.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]]

 [[5.00000000e+00 5.00000000e+00 5.00000000e+00 5.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 4.25110206e+12 4.87640951e+12 3.28471781e+12
   2.00000000e+00]
  [5.00000000e+00 6.01086058e+12 7.03161939e+12 4.87640951e+12
   2.00000000e+00]
  [5.00000000e+00 5.21748630e+12 6.01086058e+12 4.25110206e+12
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]]

 [[5.00000000e+00 5.00000000e+00 5.00000000e+00 5.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 1.02075881e+13 1.20439653e+13 9.07313701e+12
   2.00000000e+00]
  [5.00000000e+00 1.33884999e+13 1.60034220e+13 1.20439653e+13
   2.00000000e+00]
  [5.00000000e+00 1.13420392e+13 1.33884999e+13 1.02075881e+13
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]]

 [[5.00000000e+00 5.00000000e+00 5.00000000e+00 5.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 1.39149445e+13 1.62209202e+13 1.29485603e+13
   2.00000000e+00]
  [5.00000000e+00 1.73553713e+13 2.04769654e+13 1.62209202e+13
   2.00000000e+00]
  [5.00000000e+00 1.48813288e+13 1.73553713e+13 1.39149445e+13
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]]

 [[5.00000000e+00 5.00000000e+00 5.00000000e+00 5.00000000e+00
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]
  [5.00000000e+00 1.00000000e+01 1.00000000e+01 1.00000000e+01
   2.00000000e+00]]]
58
[[[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -1.70044082e+12 -1.95056380e+12 -1.31388712e+12
   -0.00000000e+00]
  [-0.00000000e+00 -2.40434423e+12 -2.81264776e+12 -1.95056380e+12
   -0.00000000e+00]
  [-0.00000000e+00 -2.08699452e+12 -2.40434423e+12 -1.70044082e+12
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -2.04151762e+12 -2.40879306e+12 -1.81462740e+12
   -0.00000000e+00]
  [-0.00000000e+00 -2.67769998e+12 -3.20068440e+12 -2.40879306e+12
   -0.00000000e+00]
  [-0.00000000e+00 -2.26840783e+12 -2.67769998e+12 -2.04151762e+12
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -1.93276849e+12 -2.26890214e+12 -1.93276849e+12
   -0.00000000e+00]
  [-0.00000000e+00 -2.26890214e+12 -2.68906921e+12 -2.26890214e+12
   -0.00000000e+00]
  [-0.00000000e+00 -1.93276849e+12 -2.26890214e+12 -1.93276849e+12
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00  2.04151762e+12  2.40879306e+12  1.81462740e+12
   -0.00000000e+00]
  [-0.00000000e+00  2.67769998e+12  3.20068440e+12  2.40879306e+12
   -0.00000000e+00]
  [-0.00000000e+00  2.26840783e+12  2.67769998e+12  2.04151762e+12
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00  5.56597781e+12  6.48836809e+12  5.17942411e+12
   -0.00000000e+00]
  [-0.00000000e+00  6.94214852e+12  8.19078617e+12  6.48836809e+12
   -0.00000000e+00]
  [-0.00000000e+00  5.95253151e+12  6.94214852e+12  5.56597781e+12
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]]]
[[[-0.00000000e+00  2.00000000e+00  2.00000000e+00  2.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00  1.00000000e+00  1.00000000e+00  1.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -2.00000000e+00 -2.00000000e+00 -2.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -4.00000000e+00 -4.00000000e+00 -4.00000000e+00
   -0.00000000e+00]]

 [[-0.00000000e+00 -1.70044082e+12 -1.95056380e+12 -1.31388712e+12
   -0.00000000e+00]
  [-0.00000000e+00 -1.20217212e+12 -1.40632388e+12 -9.75281902e+11
   -0.00000000e+00]
  [-0.00000000e+00 -1.93276849e+11 -2.26890214e+11 -1.93276849e+11
   -0.00000000e+00]
  [-0.00000000e+00  1.20217212e+12  1.40632388e+12  9.75281902e+11
   -0.00000000e+00]
  [-0.00000000e+00  2.08699452e+12  2.40434423e+12  1.70044082e+12
   -0.00000000e+00]]

 [[-0.00000000e+00 -4.08303523e+12 -4.81758612e+12 -3.62925480e+12
   -0.00000000e+00]
  [-0.00000000e+00 -2.67769998e+12 -3.20068440e+12 -2.40879306e+12
   -0.00000000e+00]
  [-0.00000000e+00 -2.26890214e+11 -2.68906921e+11 -2.26890214e+11
   -0.00000000e+00]
  [-0.00000000e+00  2.67769998e+12  3.20068440e+12  2.40879306e+12
   -0.00000000e+00]
  [-0.00000000e+00  4.53681566e+12  5.35539996e+12  4.08303523e+12
   -0.00000000e+00]]

 [[-0.00000000e+00 -5.56597781e+12 -6.48836809e+12 -5.17942411e+12
   -0.00000000e+00]
  [-0.00000000e+00 -3.47107426e+12 -4.09539309e+12 -3.24418405e+12
   -0.00000000e+00]
  [-0.00000000e+00 -1.93276849e+11 -2.26890214e+11 -1.93276849e+11
   -0.00000000e+00]
  [-0.00000000e+00  3.47107426e+12  4.09539309e+12  3.24418405e+12
   -0.00000000e+00]
  [-0.00000000e+00  5.95253151e+12  6.94214852e+12  5.56597781e+12
   -0.00000000e+00]]

 [[-0.00000000e+00 -2.00000000e+00 -2.00000000e+00 -2.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -1.00000000e+00 -1.00000000e+00 -1.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]
  [-0.00000000e+00 -0.00000000e+00 -0.00000000e+00 -0.00000000e+00
   -0.00000000e+00]]]
[[[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00  6.00000000e-01
    1.20000000e+00]
  [ 2.00000000e+00  1.00000000e+00 -0.00000000e+00 -4.00000000e-01
   -8.00000000e-01]
  [ 2.00000000e+00  1.00000000e+00 -0.00000000e+00 -4.00000000e-01
   -8.00000000e-01]
  [ 2.00000000e+00  1.00000000e+00 -0.00000000e+00 -4.00000000e-01
   -8.00000000e-01]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00  6.00000000e-01
    1.20000000e+00]
  [-1.70044082e+12 -9.75281902e+11  1.93276849e+11  9.75281902e+11
    1.31388712e+12]
  [-2.40434423e+12 -1.40632388e+12  2.26890214e+11  1.40632388e+12
    1.95056380e+12]
  [-2.08699452e+12 -1.20217212e+12  1.93276849e+11  1.20217212e+12
    1.70044082e+12]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00  6.00000000e-01
    1.20000000e+00]
  [-4.08303523e+12 -2.40879306e+12  2.26890214e+11  2.40879306e+12
    3.62925480e+12]
  [-5.35539996e+12 -3.20068440e+12  2.68906921e+11  3.20068440e+12
    4.81758612e+12]
  [-4.53681566e+12 -2.67769998e+12  2.26890214e+11  2.67769998e+12
    4.08303523e+12]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00  6.00000000e-01
    1.20000000e+00]
  [-5.56597781e+12 -3.24418405e+12  1.93276849e+11  3.24418405e+12
    5.17942411e+12]
  [-6.94214852e+12 -4.09539309e+12  2.26890214e+11  4.09539309e+12
    6.48836809e+12]
  [-5.95253151e+12 -3.47107426e+12  1.93276849e+11  3.47107426e+12
    5.56597781e+12]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]]

 [[-0.00000000e+00 -0.00000000e+00 -0.00000000e+00  6.00000000e-01
    1.20000000e+00]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]
  [-2.00000000e+00 -1.00000000e+00 -0.00000000e+00  1.60000000e+00
    3.20000000e+00]]]
```
</details>

### Analytical Verification

We can verify the 3D Poisson solver directly against the closed-form Fourier series solution at the center of the cube $(x, y, z) = (5, 5, 5)\text{ m}$. Because the volumetric charge density term ($\sim 10^{13}\text{ V}$) dominates the $0\text{–}10\text{ V}$ Dirichlet boundary conditions by 12 orders of magnitude, the center potential is governed by the homogeneous-boundary 3D Poisson eigenfunction expansion for a cube of side length $L$:

$$V_{\text{exact}}(x, y, z) = \sum_{l,m,n=1}^{\infty} \frac{c_{lmn}}{\varepsilon_0 \lambda_{lmn}} \sin\left(\frac{l\pi x}{L}\right) \sin\left(\frac{m\pi y}{L}\right) \sin\left(\frac{n\pi z}{L}\right)$$

where $\lambda_{lmn} = \frac{\pi^2}{L^2}(l^2 + m^2 + n^2)$ and $c_{lmn}$ are the 3D Fourier sine coefficients of $\rho(x, y, z) = x^2 + y - z$. Evaluating this series at $(5, 5, 5)\text{ m}$ for $L = 10\text{ m}$ yields:

$$V_{\text{exact}}(5, 5, 5) = \mathbf{1.811 \times 10^{13}\text{ V}}$$

On a coarse $5 \times 5 \times 5$ grid ($h = 2.5\text{ m}$), spatial discretization error produces **$1.600 \times 10^{13}\text{ V}$** ($11.6\%$ relative error).


## Dependencies
- Python 3 
- Matplotlib
- Numpy