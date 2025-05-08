# About

This repositary serves as a zapocet project under the subject NMMO403. There are 3 main directories:

- scripts
- presentation
- results,

each of them having a non-suprising content. 

# The plan

## Methods
The project aims to compare two numerical methods, the Finite Element Method (FEM) and the Smoothed Particles Hydrodynamics (SPH) method, in a standard benchmark experiment - a flow around a cylinder. FEM is implemented in the [FEniCS project](https://fenicsproject.org/) written in Python, whereas SPH is implemented in the [SmoothedParticles.jl](https://github.com/OndrejKincl/SmoothedParticles.jl) package written in Julia.
 
## Formulation of the problem

Flow around a cylinder is a [classical benchmark experiment](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html). The goal is to simulate a stationary flow of viscous incompressible Newtonian fluid in a 2D pipe geometry with a round obstacle. 

### Equations
The system is governed by the stationary incompressible (Navier-)Stokes equations:
$$ - \nu \Delta \textbf{u} + (\textbf{u} \cdot \nabla)\textbf{u} + \nabla p = 0 \, \text{in} \, \Omega \\
\nabla \cdot \textbf{u} = 0 \, \text{in} \, \Omega $$
with $\textbf{u} = (u_1, u_2)$ being the velocity field, $\nu$ being the (kinematic) viscosity and $p$ is the pressure. The parameters of the fluid are

- $\rho = 1.0$,
- $\nu = 0.001$,

and the domain $\Omega$ is given as $\Omega = [0, 2.2] \times [0,0.41] \setminus B_r((0.2, 0.2))$, where $B_r((0.2,0.2)) \sub \mathbb{R}^2$ is a ball centered at $(0.2,0.2)$ with the radius $r$, which is taken to be $r = 0.05$.

![Geometry of the problem. [Source](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html)](problem_geometry.png)

*Geometry of the problem. [Source](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html)*


### Boundary conditions
Denote $\Gamma_1 = [0,2.2] \times \{0\}, \Gamma_2 = [0,2.2] \times \{0.41\}, \Gamma_3 = \{0\} \times [0,0.41], \Gamma_4 = \{2.2\} \times [0,0.41]$ as the lower, upper, left and right boundary wall and $S = \partial B_r((0.2,0.2))$ as the surface of the cylinder.

No-slip boundary conditions for the velocity are prescribed on $\Gamma_1, \Gamma_2, S$, meaning 

$$\textbf{u} = 0 \, \text{on} \, \Gamma_1 \cup \Gamma_2 \cup S,$$

whereas a parabolic inflow profile is prescribed on the left boundary wall $\Gamma_3$

$$\textbf{u}(0,y) = \Big( \frac{4Uy(0.41-y)}{0.41^2},0\Big), \, \text{on} \, \Gamma_3,$$

with $U = 0.3$ being the (maximum) inflow velocity. Finally, on the right boundary wall $\Gamma_4$ (i.e., at the outflow), do-nothing boundary condition is prescribed

$$\nu \frac{\partial \textbf{u}}{\partial\textbf{n}} = p \textbf{n} \, \text{on} \, \Gamma_4,$$

where $\textbf{n} = (n_1, n_2, 0)$ is the outer unit normal to $\Gamma_4$.


With these parameters, the mean velocity becomes 
$$U_{\text{mean}} = \frac{2}{3} U = 0.2,$$

the characteristic length is 
$$ L = 2 \cdot r = 0.1, $$

and the resulting Reynolds number

$$ \text{Re} = \frac{U_{\text{mean}} L}{\nu} = 20.$$

## Evaluation

### Important quantities

Of interest will be the drag and lift forces

$$(F_D, F_L) = \int_S \sigma \textbf{n}\, \text{dS}, $$
where $\textbf{n}$ is the outer unit normal to the circle $S$ and $\mathbb{\sigma} = \nu \nabla \textbf{u} - p \mathbb{I}$ is the stress tensor. The forces can also be calculated as


$$F_D = \int_S \Big( \nu \frac{\partial u_{t_1}}{\partial \textbf{n}} n_2 - p n_1\Big) \, \text{dS}, F_L = -\int_S \Big( \nu \frac{\partial u_{t_2}}{\partial \textbf{n}} n_1 + p n_2\Big) \, \text{dS},$$
where $u_{t_1} = \textbf{u} \cdot \textbf{t}_1, u_{t_2}=\textbf{u} \cdot \textbf{t}_2$ are projections of $\textbf{u}$ in the directions $\textbf{t}_1 = (n_2, - n_1, 0), \textbf{t}_2 = (0,0,1)$ tangential to the cylinder surface.


From the drag and lift forces, the dimensionless drag and lift coefficients $C_D, C_L$ can be calculated

$$C_D = \frac{2}{U_{\text{mean}}^2 L} F_D, C_L = \frac{2}{U_{\text{mean}}^2 L} F_L.$$

Together with $C_D$ and $C_L$ we will also measure 

$$p_{\text{diff}} = p((0.15, 0.2)) - p((0.25,0.2)),$$

the difference of pressure at the points $(0.15, 0.2)$ and $(0.25, 0.2).$

### Reference results

We will compare our results with the reference results from the [benchmark details](https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html)

$$ C_D = 5.57953523384$$
$$ C_L = 0.010618948146$$
$$ p_{\text{diff}} = 0.11752016697$$


