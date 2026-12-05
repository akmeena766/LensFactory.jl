# Elliptical NFW Mass Distribution (eNFWMD) lens
The eNFWMD lens is an [NFW lens](@ref) whose surface mass density is constant on concentric 
ellipses instead of circles. Let $q ≤ 1$ be the axis ratio of these ellipses and $φ$ the angle 
between their major axis and the $x$-axis. We work in the frame of the lens, with coordinates scaled 
by $θ_s' = θ_s / \sqrt{q}$,
```math
\begin{equation*}
\tilde{θ}_1 = \frac{+(θ_1 - θ_{c1}) \cos φ + (θ_2 - θ_{c2}) \sin φ}{θ_s'}, \qquad
\tilde{θ}_2 = \frac{-(θ_1 - θ_{c1}) \sin φ + (θ_2 - θ_{c2}) \cos φ}{θ_s'},
\end{equation*}
```
where $\pmb{θ}_c$ represents the lens center. The convergence is
```math
\begin{equation*}
κ(\pmb{θ}) = 2 κ_s\, h(a), \qquad a^2 = \tilde{θ}_1^2 + \frac{\tilde{θ}_2^2}{q^2}, \qquad
h(a) = \frac{1 - F(a)}{a^2 - 1},
\end{equation*}
```
with $κ_s$ and $F$ as defined for the [NFW lens](@ref). The ellipse $a = 1$ has semi-axes $θ_s'$ 
and $q θ_s'$, i.e., the same area as a circle of radius $θ_s$. For $q = 1$ the lens reduces to the 
circular NFW lens.

## Deflection angle
For any elliptical mass distribution, the deflection angle can be written as a pair of 
one-dimensional integrals [1990AA....231...19S, 2001astro.ph..2341K](@cite). In the above 
coordinates, and with $\tilde{\pmb{α}} = \pmb{α} / θ_s'$,
```math
\begin{equation*}
\tilde{α}_1 = q\, \tilde{θ}_1 \int_0^1 \frac{κ(ξ(u))}{\left[ 1 - (1 - q^2) u \right]^{1/2}}\, {\rm d}u, \qquad
\tilde{α}_2 = q\, \tilde{θ}_2 \int_0^1 \frac{κ(ξ(u))}{\left[ 1 - (1 - q^2) u \right]^{3/2}}\, {\rm d}u, \qquad
ξ^2(u) = u \left[ \tilde{θ}_1^2 + \frac{\tilde{θ}_2^2}{1 - (1 - q^2) u} \right].
\end{equation*}
```
For the NFW profile these integrals have a closed-form solution [2024AA....690A..19H](@cite). 
Introducing the complex coordinate $z = \tilde{θ}_1 + i \tilde{θ}_2$, the eccentricity 
$e = \sqrt{1 - q^2}$ and
```math
\begin{equation*}
w = \sqrt{1 - \frac{e^2 a^2}{z^2}},
\end{equation*}
```
the deflection angle is
```math
\begin{equation*}
\tilde{α}_1 - i\, \tilde{α}_2 = 4 κ_s\, q\, \frac{z}{z^2 - e^2}\, G, \qquad
G = w\, F(a) + \ln\left( \frac{a}{1 + w} \right).
\end{equation*}
```
This expression is exact. For $q → 1$ we have $e → 0$ and $w → 1$, and it reduces to the deflection 
angle of the circular NFW lens, $α = 4 κ_s θ_s [F(x) + \ln(x/2)] / x$. The deflection angle in the 
sky frame follows by multiplying with $θ_s'$ and rotating back by the angle $φ$.

## Convergence and shear
With the derivatives $∂_z = (∂_{\tilde{θ}_1} - i ∂_{\tilde{θ}_2}) / 2$ and 
$∂_{\bar{z}} = (∂_{\tilde{θ}_1} + i ∂_{\tilde{θ}_2}) / 2$, the convergence and the shear follow from 
the deflection angle as
```math
\begin{equation*}
κ = \frac{∂ (\tilde{α}_1 - i \tilde{α}_2)}{∂ \bar{z}}, \qquad
γ_1 - i γ_2 = \frac{∂ (\tilde{α}_1 - i \tilde{α}_2)}{∂ z},
\end{equation*}
```
and the second derivatives of the potential in the frame of the lens are $ψ_{11} = κ + γ_1$, 
$ψ_{22} = κ - γ_1$ and $ψ_{12} = γ_2$. Differentiating the closed-form deflection angle, with 
$∂_z a^2 = \tilde{θ}_1 - i \tilde{θ}_2 / q^2$, gives
```math
\begin{equation*}
γ_1 - i γ_2 = 4 κ_s\, q \left[ - \frac{z^2 + e^2}{(z^2 - e^2)^2}\, G + \frac{z}{z^2 - e^2}\, ∂_z G \right],
\end{equation*}
```
```math
\begin{equation*}
∂_z G = \left[ F(a) - \frac{1}{1 + w} \right] ∂_z w 
        + \frac{1}{2} \left[ \frac{1 - w}{a^2} + w\, h(a) \right] ∂_z a^2, \qquad
∂_z w = \frac{1 - w^2}{w} \left[ \frac{1}{z} - \frac{∂_z a^2}{2 a^2} \right],
\end{equation*}
```
where we used ${\rm d}F / {\rm d}a = [h(a) - F(a)] / a$ and $h - F + 1 = a^2 h$. The convergence is 
$κ = 2 κ_s h(a)$, as given above.

## Numerical evaluation
The functions $F$, $h$ and $g(a) = F(a) + \ln(a/2)$ are evaluated as described for the 
[NFW lens](@ref). In addition, the closed-form solution is evaluated as follows.

**Outside the foci.** The bracket $G$ suffers from the same cancellation as $g$ for $q → 1$. It is 
evaluated in the equivalent form $G = w\, g(a) + (1 - w) \ln(a/2) - \ln[1 - (1 - w)/2]$, with 
$1 - w = (1 - w^2) / (1 + w)$.

**Around the foci.** At the two foci of the ellipses, $z = ±e$, the closed-form expressions take the 
form $0/0$, although the lens itself is perfectly regular there: the bracket $G$ vanishes at the 
foci, where $w = s \equiv \sqrt{1 - a^2}$. Using the identity $s\, F(a) = \ln[(1 + s)/a]$ for 
$a < 1$, the bracket can be factorized as
```math
\begin{equation*}
G = (w - s)\, \hat{G}, \qquad 
\hat{G} = F(a) - \frac{φ(u)}{1 + s}, \qquad 
u = \frac{w - s}{1 + s}, \qquad φ(u) = \frac{\ln(1 + u)}{u},
\end{equation*}
```
and since $w - s = a^2 (z^2 - e^2) / [z^2 (w + s)]$, the factor $z^2 - e^2$ cancels analytically:
```math
\begin{equation*}
\tilde{α}_1 - i\, \tilde{α}_2 = 4 κ_s\, q\, \frac{a^2\, \hat{G}}{z\, (w + s)}.
\end{equation*}
```
This form is exact and regular at the foci. Its derivative gives the shear,
```math
\begin{equation*}
γ_1 - i γ_2 = 4 κ_s\, q \left[ \frac{∂_z a^2\, \hat{G} + a^2\, ∂_z \hat{G}}{z\, (w + s)} 
              - \frac{a^2\, \hat{G}}{z\, (w + s)} \left( \frac{1}{z} + \frac{∂_z w + ∂_z s}{w + s} \right) \right],
\end{equation*}
```
```math
\begin{equation*}
∂_z \hat{G} = \frac{h(a) - F(a)}{2 a^2}\, ∂_z a^2 - \frac{φ'(u)\, ∂_z w - χ(u)\, ∂_z s}{(1 + s)^2}, \qquad
∂_z s = - \frac{∂_z a^2}{2 s}, \qquad
χ(u) = \frac{1 - φ(u)}{u},
\end{equation*}
```
where $φ(u)$, $φ'(u)$ and $χ(u)$ are evaluated with their Taylor series for $|u| < 0.1$. Because $s → 0$ 
at $a = 1$, this form is used inside the ellipse $a^2 < 1 - τ$ with $τ = \min(0.05, q^2/4)$, which 
always contains both foci (they lie at $a^2 = 1 - q^2$); the closed form given above is used outside.

**At the center.** The potential and the deflection angle vanish, whereas the convergence diverges 
logarithmically. `LensFactory` returns $ψ = 0$, $\pmb{α} = 0$ and $ψ_{xx} = ψ_{yy} = ∞$ at 
$\pmb{θ} = \pmb{θ}_c$.

The closed-form solution agrees with a 256-bit evaluation of the one-dimensional integrals above to 
$∼ 10^{-27}$, i.e., it is exact. The double-precision implementation of the deflection angle and the 
Jacobian does not require any quadrature and is accurate to a relative error of $\lesssim 10^{-14}$, 
including the foci and the vicinity of the center. The only exception is a thin band between a focus 
and the ellipse $a = 1$ at large ellipticity, where the two forms meet: there the error of the Jacobian 
rises to $∼ 10^{-12}$ for $ϵ = 0.8$ and $∼ 2 × 10^{-11}$ for $ϵ = 0.9$ (and of the deflection angle to 
$∼ 10^{-13}$).

## Lens potential
No closed form is used for the lens potential, which is evaluated from the one-dimensional integral
```math
\begin{equation*}
ψ(\pmb{θ}) = 2 κ_s θ_s^2 \int_0^1 \frac{g(ξ(u))}{u \sqrt{1 - (1 - q^2) u}}\, {\rm d}u
           = 2 κ_s θ_s^2 \int_0^1 \frac{4\, g(ξ(t^4))}{t \sqrt{1 - (1 - q^2) t^4}}\, {\rm d}t,
\end{equation*}
```
with $ξ(u)$ as defined above. The substitution $u = t^4$ removes the logarithmic singularity of the 
integrand at $u = 0$; the integral is evaluated by adaptive Gauss-Kronrod quadrature with a relative 
tolerance of $10^{-12}$.

In `LensFactory`, to define an eNFWMD lens, the user needs to specify its position in the image 
plane ($x_c,~y_c$), its mass ($M_{200}$), either the concentration ($c$) or the scale radius 
($x_s \equiv θ_s$), the ellipticity ($ϵ$) and the position angle of the major axis ($φ$, in degrees, 
measured from the $x$-axis), together with the cosmology and the lens redshift ($z_d$). The axis 
ratio is related to the ellipticity as $q = (1 - ϵ) / (1 + ϵ)$. By default, the lens is placed at 
the origin, i.e., ($x_c,~y_c$) = (0, 0).

```@docs
Lenses.init_eNFWMDLens
Lenses.eNFWMDLens.potential!
Lenses.eNFWMDLens.deflection!
Lenses.eNFWMDLens.jacobian!
```