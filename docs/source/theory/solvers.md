# Solvers and Acceleration

How the discretized system is solved.

## Source iteration

The scattering and fission sources depend on the flux, so the solution is found by iterating on them.
There are two nested loops:

1. **Outer iterations** converge the fission source. Without a fissile material they are skipped after the first pass.
2. **Inner iterations** converge the scattering source. In each one, the scattering source is built from the moments of the previous iteration, {eq}`eq-weak-form` is solved for every group and direction, and the results are added to the new moments.

The inner iterations stop when the scattering source moments $\mathbf{q}$ satisfy

$$
\frac{\lVert \mathbf{q}^{(i)} - \mathbf{q}^{(i-1)} \rVert_2}{\lVert \mathbf{q}^{(i)} \rVert_2} \le \varepsilon,
$$ (eq-inner-convergence)

where $\varepsilon$ is the `tolerance` of the `solver` block.
The outer iterations use the same test on the flux moments.
This measures the change between iterations, not the error: when scattering dominates, iterations converge slowly and the error can be much larger than $\varepsilon$.

## Transport solves

Each solve of {eq}`eq-weak-form` is a sparse, nonsymmetric linear system. It is solved with restarted GMRES, without a preconditioner, starting from zero.

:::{note}
This page does not cover preconditioning or acceleration yet, since neither is implemented.
:::
