# Elliptical Hernquist Mass Distribution (eHernquistMD) lens
The eHernquistMD lens is a [Hernquist lens](@ref) whose surface mass density is constant on 
concentric ellipses instead of circles. We use the same notation as for the 
[Elliptical NFW Mass Distribution (eNFWMD) lens](@ref): the axis ratio $q$, the angle $φ$ between 
the major axis and the $x$-axis, the scaled coordinates $(\tilde{θ}_1, \tilde{θ}_2)$ in the frame of 
the lens with $θ_s' = θ_s / \sqrt{q}$, the elliptical radius 
$a^2 = \tilde{θ}_1^2 + \tilde{θ}_2^2 / q^2$, the complex coordinate $z = \tilde{θ}_1 + i \tilde{θ}_2$, 
the eccentricity $e = \sqrt{1 - q^2}$ and $w = \sqrt{1 - e^2 a^2 / z^2}$. The convergence is
```math
\begin{equation*}
κ(\pmb{θ}) = κ_s\, k(a), \qquad k(a) = \frac{(2 + a^2) F(a) - 3}{(a^2 - 1)^2},
\end{equation*}
```
with $κ_s = M / (2π r_s^2 Σ_{\rm cr})$ and $F$ as defined for the [Hernquist lens](@ref). For 
$q = 1$ the lens reduces to the circular Hernquist lens.

## Deflection angle
The Hernquist density profile is the derivative of the NFW density profile with respect to the 
scale radius,
```math
\begin{equation*}
\frac{1}{r \left( r + r_s \right)^3} = - \frac{1}{2} \frac{∂}{∂ r_s} \left[ \frac{1}{r \left( r + r_s \right)^2} \right],
\end{equation*}
```
and the same relation holds between the two surface mass densities. Since the deflection angle is 
linear in the surface mass density, applying this derivative (at a fixed axis ratio) to the 
closed-form deflection angle of the elliptical NFW lens [2024AA....690A..19H](@cite) gives the 
deflection angle of the elliptical Hernquist lens. The quantity $w$ depends only on the direction 
of $\pmb{θ}$ and not on the scale radius, and with $\tilde{\pmb{α}} = \pmb{α} / θ_s'$ the result is
```math
\begin{equation*}
\tilde{α}_1 - i\, \tilde{α}_2 = 2 κ_s\, q \left[ \frac{z}{z^2 - e^2}\, P - \frac{2 e^2 z}{(z^2 - e^2)^2}\, G \right],
\end{equation*}
```
```math
\begin{equation*}
P = 1 - w + w\, a^2 h(a), \qquad
G = w\, F(a) + \ln\left( \frac{a}{1 + w} \right), \qquad
h(a) = \frac{1 - F(a)}{a^2 - 1}.
\end{equation*}
```
This expression is exact. For $q → 1$ we have $e → 0$ and $w → 1$, and it reduces to the deflection 
angle of the circular Hernquist lens, $α = 2 κ_s θ_s\, x\, h(x)$. The deflection angle in the sky 
frame follows by multiplying with $θ_s'$ and rotating back by the angle $φ$.

## Convergence and shear
As for the eNFWMD lens, the shear follows from the derivative of the deflection angle with respect 
to $z$, and $ψ_{11} = κ + γ_1$, $ψ_{22} = κ - γ_1$ and $ψ_{12} = γ_2$ in the frame of the lens. 
With $∂_z a^2 = \tilde{θ}_1 - i \tilde{θ}_2 / q^2$,
```math
\begin{equation*}
γ_1 - i γ_2 = 2 κ_s\, q \left[ - \frac{z^2 + e^2}{(z^2 - e^2)^2}\, P + \frac{z}{z^2 - e^2}\, ∂_z P 
              + \frac{2 e^2 (3 z^2 + e^2)}{(z^2 - e^2)^3}\, G - \frac{2 e^2 z}{(z^2 - e^2)^2}\, ∂_z G \right],
\end{equation*}
```
```math
\begin{equation*}
∂_z P = \left[ a^2 h(a) - 1 \right] ∂_z w + \frac{1}{2}\, w\, k(a)\, ∂_z a^2,
\end{equation*}
```
where $∂_z G$ and $∂_z w$ are the same as for the eNFWMD lens, and we used 
${\rm d}(a^2 h) / {\rm d}(a^2) = k / 2$. The convergence is $κ = κ_s k(a)$, as given above.

## Numerical evaluation
The functions $F$, $h$ and $k$ are evaluated as described for the [Hernquist lens](@ref), and the 
bracket $G$ in the form given for the [Elliptical NFW Mass Distribution (eNFWMD) lens](@ref), 
$G = w F(a) + \ln(a/2) - \ln[1 - (1 - w)/2]$ with $1 - w = (1 - w^2)/(1 + w)$. In addition, the 
closed-form solution is evaluated as follows.

**Around the foci.** At the two foci of the ellipses, $z = ±e$, the closed-form expressions take the 
form $0/0$, and here twice, because of the factor $(z^2 - e^2)^2$; the lens itself is perfectly 
regular there. As for the eNFWMD lens, with $s = \sqrt{1 - a^2}$ the bracket factorizes as 
$G = (w - s)\, \hat{G}$, $\hat{G} = F(a) - φ(u)/(1 + s)$, with $u = (w - s)/(1 + s)$ and 
$φ(u) = \ln(1 + u)/u$. Using $w - s = a^2 (z^2 - e^2) / [z^2 (w + s)]$ in both terms of the 
deflection angle, both factors $z^2 - e^2$ cancel analytically, and
```math
\begin{equation*}
\tilde{α}_1 - i\, \tilde{α}_2 = 2 κ_s\, q\, \frac{a^2\, Q}{z\, (w + s)^2},
\end{equation*}
```
```math
\begin{equation*}
Q = 1 + \left[ a^2 h(a) - 1 \right] (w + 2 s) + 2 F(a)\, (w + s) - \frac{2 (w + s)}{1 + s} 
    - \frac{2 (1 - w^2)\, χ(u)}{(1 + s)^2}, \qquad
χ(u) = \frac{1 - φ(u)}{u}.
\end{equation*}
```
This form is exact and regular at the foci. It does not depend on the sign of $s$ and remains valid 
outside the ellipse $a = 1$, where $s = i \sqrt{a^2 - 1}$ is imaginary. Its derivative gives the 
shear,
```math
\begin{equation*}
γ_1 - i γ_2 = 2 κ_s\, q \left[ \frac{∂_z a^2\, Q + a^2\, ∂_z Q}{z\, (w + s)^2} 
              - \frac{a^2\, Q}{z\, (w + s)^2} \left( \frac{1}{z} + \frac{2 (∂_z w + ∂_z s)}{w + s} \right) \right],
\end{equation*}
```
```math
\begin{equation*}
\begin{split}
∂_z Q = {} & \frac{k(a)}{2}\, ∂_z a^2\, (w + 2 s) + \left[ a^2 h(a) - 1 \right] (∂_z w + 2 ∂_z s) 
             + \frac{h(a) - F(a)}{a^2}\, ∂_z a^2\, (w + s) + 2 F(a)\, (∂_z w + ∂_z s) \\
           & - \frac{2 \left[ ∂_z w\, (1 + s) + ∂_z s\, (1 - w) \right]}{(1 + s)^2} 
             + \frac{2 \left[ 2 w\, ∂_z w\, χ(u) - (1 - w^2)\, χ'(u)\, ∂_z u \right]}{(1 + s)^2} 
             + \frac{4 (1 - w^2)\, χ(u)\, ∂_z s}{(1 + s)^3},
\end{split}
\end{equation*}
```
with $∂_z s = - ∂_z a^2 / (2 s)$ and $∂_z u = [∂_z w\, (1 + s) - ∂_z s\, (1 + w)] / (1 + s)^2$; 
$χ(u)$ and $χ'(u)$ are evaluated with their Taylor series for $|u| < 0.1$.

**Choice of the form.** The deflection angle is evaluated with the regularized form for $a^2 < 2$ 
and with the closed form outside. Because $∂_z s$ diverges at $a = 1$, the Jacobian is evaluated 
with the regularized form for $a^2 < 2$ except in the band $|1 - a^2| \le σ_0$ with 
$σ_0 = \min(0.05, q^6)$, and with the closed form in this band and for $a^2 \ge 2$. The band never 
contains a focus (the foci lie at $1 - a^2 = q^2$).

**At the center.** The potential and the deflection angle vanish, whereas the convergence diverges 
logarithmically. `LensFactory` returns $ψ = 0$, $\pmb{α} = 0$ and $ψ_{xx} = ψ_{yy} = ∞$ at 
$\pmb{θ} = \pmb{θ}_c$.

The closed-form solution agrees with a 256-bit evaluation of the general one-dimensional integrals 
for elliptical mass distributions [1990AA....231...19S, 2001astro.ph..2341K](@cite) to $∼ 10^{-27}$, 
i.e., it is exact. The double-precision implementation of the deflection angle and the Jacobian does 
not require any quadrature. Its relative error is $\lesssim 10^{-14}$ for the deflection angle and 
$\lesssim 10^{-13}$ for the Jacobian at generic points, $\lesssim 3 × 10^{-13}$ at and around the foci, 
and $∼ 10^{-16}$ close to the center. The only exception is a small region near the ends of the major 
axis at large ellipticity, around the ellipse $a = 1$, which there passes close to the foci (at a 
distance $≈ q^2/2$): the error of the Jacobian rises to $∼ 6 × 10^{-12}$ for $ϵ = 0.6$, 
$∼ 5 × 10^{-10}$ for $ϵ = 0.82$ and $∼ 8 × 10^{-9}$ for $ϵ = 0.9$, and that of the deflection angle 
to $\lesssim 3 × 10^{-12}$.

## Lens potential
No closed form is used for the lens potential, which is evaluated from the one-dimensional integral
```math
\begin{equation*}
ψ(\pmb{θ}) = κ_s θ_s^2 \int_0^1 \frac{ξ^2(u)\, h(ξ(u))}{u \sqrt{1 - (1 - q^2) u}}\, {\rm d}u
           = κ_s θ_s^2 \int_0^1 \frac{4\, ξ^2(t^4)\, h(ξ(t^4))}{t \sqrt{1 - (1 - q^2) t^4}}\, {\rm d}t, \qquad
ξ^2(u) = u \left[ \tilde{θ}_1^2 + \frac{\tilde{θ}_2^2}{1 - (1 - q^2) u} \right].
\end{equation*}
```
The substitution $u = t^4$ removes the logarithmic singularity of the integrand at $u = 0$ (where 
$h(ξ) ∼ \ln(2/ξ)$); the integral is evaluated by adaptive Gauss-Kronrod quadrature with a relative 
tolerance of $10^{-12}$.

In `LensFactory`, to define an eHernquistMD lens, the user needs to specify seven parameters: its 
position in the image plane ($x_c,~y_c$), its total mass ($M$), the scale radius 
($x_s \equiv θ_s$), the ellipticity ($ϵ$), the position angle of the major axis ($φ$, in degrees, 
measured from the $x$-axis), and the angular diameter distance to the lens ($D_d$). The axis ratio 
is related to the ellipticity as $q = (1 - ϵ) / (1 + ϵ)$. By default, the lens is placed at the 
origin, i.e., ($x_c,~y_c$) = (0, 0).

```@docs
Lenses.init_eHernquistMDLens
Lenses.eHernquistMDLens.potential!
Lenses.eHernquistMDLens.deflection!
Lenses.eHernquistMDLens.jacobian!
```