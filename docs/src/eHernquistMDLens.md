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
The functions $F$, $h$, $g$ and $k$ are evaluated as described for the [Hernquist lens](@ref), the 
bracket $G$ in the form given for the eNFWMD lens, and the two foci of the ellipses, $z = ±e$, are 
treated in the same way (linear interpolation within a distance of $10^{-4} e$).

The closed-form deflection angle agrees with the numerical evaluation of the general 
one-dimensional integrals for elliptical mass distributions 
[1990AA....231...19S, 2001astro.ph..2341K](@cite) to a relative accuracy of $∼ 10^{-11}$, and the 
closed-form Jacobian is consistent with the derivatives of the deflection angle to $∼ 10^{-10}$.

## Lens potential
No closed form is used for the lens potential, which is evaluated from the one-dimensional integral
```math
\begin{equation*}
ψ(\pmb{θ}) = κ_s θ_s^2 \int_0^1 \frac{ξ^2(u)\, h(ξ(u))}{u \sqrt{1 - (1 - q^2) u}}\, {\rm d}u, \qquad
ξ^2(u) = u \left[ \tilde{θ}_1^2 + \frac{\tilde{θ}_2^2}{1 - (1 - q^2) u} \right].
\end{equation*}
```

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