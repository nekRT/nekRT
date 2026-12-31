# Angular Discretization

How the angular dependence of the flux is discretized.

## Discrete ordinates

The angular flux is solved for along a set of directions $\vOmega_n$ with weights $w_n$, so that integrals over the unit sphere become sums:

$$
\int_{4\pi} f(\vOmega)\, d\Omega \approx \sum_n w_n f(\vOmega_n).
$$ (eq-ordinates)

The set is a tensor product of a rule over the azimuthal angle on $[0, 2\pi]$ and a rule over the polar cosine on $[-1, 1]$.
The azimuthal angle is periodic, so its trapezoid rule leaves out the point at $2\pi$, which is the same direction as $0$.

## Spherical harmonic moments

The angular flux itself is not stored.
Once it has been solved for along a direction, it is added to its moments and discarded:

$$
\sclflux^g_{lm}(\vr) = \sum_n w_n\, \angflux^g_n(\vr)\, Y_{lm}(\vOmega_n),
$$ (eq-flux-moments)

where $Y_{lm}$ are orthonormal real spherical harmonics, computed with the recurrences in [arXiv:1410.1748](https://doi.org/10.48550/arXiv.1410.1748).
Because $Y_{00} = 1/\sqrt{4\pi}$, the scalar flux is $\sclflux^g = \sqrt{4\pi}\, \sclflux^g_{00}$.

## Anisotropic scattering

The scattering cross section is expanded in Legendre moments $\Sigma_{s,l}$ of the scattering cosine.
The addition theorem,

$$
\frac{2l + 1}{4\pi} P_l(\vOmega' \cdot \vOmega) = \sum_{m=-l}^{l} Y_{lm}(\vOmega')\, Y_{lm}(\vOmega),
$$ (eq-addition-theorem)

turns the scattering integral into a sum over moments:

$$
q^{g'}_{lm}(\vr) = \sum_g \Sigma_{s,l}^{g \to g'}(\vr)\, \sclflux^g_{lm}(\vr),
\qquad
q^{g'}_n(\vr) = \sum_{l=0}^{L_q} \sum_{m=-l}^{l} q^{g'}_{lm}(\vr)\, Y_{lm}(\vOmega_n).
$$ (eq-scatter-moments)

The factor $(2l + 1)/4\pi$ is absorbed by the addition theorem, so the input file gives $\Sigma_{s,l}$ without it.
The degree $L_q$ is the largest Legendre degree given for any material. Moments that a material does not give are zero.
