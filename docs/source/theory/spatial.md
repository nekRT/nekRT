# Spectral Element Discretization

How the spatial dependence of the flux is discretized with spectral elements, built on MFEM {cite}`mfem`.

## Weak form

For each direction $\vOmega_n$ and group $g$, the transport equation with a known source $q$ is multiplied by a test function $v$ and the streaming term is integrated by parts.
The angular flux $\angflux$ satisfies, for every $v$,

$$
-\int_V \angflux\, \vOmega_n \cdot \nabla v \, dV
+ \int_{\partial V} \max(\vOmega_n \cdot \mathbf{n}, 0)\, \angflux\, v \, dS
+ \int_V \sigt\, \angflux\, v \, dV
= \int_V q\, v \, dV .
$$ (eq-weak-form)

The boundary term is the outflow. The inflow term is missing because the incoming flux is zero at a vacuum boundary, which is the only boundary condition supported for now.

## Basis and nodes

The flux is continuous and expanded in Lagrange polynomials of order $p$ on the Gauss-Lobatto-Legendre (GLL) points of each element.
The collision and source terms are integrated with the GLL rule on the same points, which is exact through degree $2p - 1$ in each direction.
Since the quadrature points are the nodes, the collision matrix is diagonal.

## Sources at material interfaces

The scattering and fission sources are products of a continuous flux and cross sections that jump between materials, so they are discontinuous.
A continuous field has one value at a node shared by two elements and can't represent this.
The sources are therefore stored in a second, element-local space with the same GLL nodes, in which each element has its own copy of the nodes on its faces.

Because the two spaces share their nodes, moving the flux to the element-local space is a copy with no interpolation error. Each element then applies its own cross sections.

## Convergence

For a smooth solution on a uniform mesh with element size $h$, the $L_2$ error of the flux decreases as $h^{p+1}$ when the order $p$ is odd, but only as $h^p$ when it is even.
This is a property of the continuous Galerkin method without stabilization, so order 2 converges at the same rate as order 1.
The flux is often not smooth: its derivatives jump across rays that start at corners, which lowers the rate.
