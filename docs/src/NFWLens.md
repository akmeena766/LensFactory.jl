# NFW lens
The Navarro-Frenk-White (NFW) profile [1997ApJ...490..493N](@cite) describes the density 
distribution of dark matter halos found in $N$-body simulations. Its three-dimensional density 
profile is given by
```math
\begin{equation*}
ρ(r) = \frac{ρ_s}{(r/r_s) \left( 1 + r/r_s \right)^2},
\end{equation*}
```
where $r_s$ is the scale radius and $ρ_s$ is the characteristic density. Defining the angular scale 
radius $θ_s = r_s / D_d$, the dimensionless radius $x = |\pmb{θ} - \pmb{θ}_c| / θ_s$ and the 
characteristic convergence $κ_s = ρ_s r_s / Σ_{\rm cr}$, the convergence, the (radial) deflection 
angle and the lens potential are [1996AA....313..697B, 2001astro.ph..2341K](@cite)
```math
\begin{equation*}
κ(x) = 2 κ_s \frac{1 - F(x)}{x^2 - 1}, \qquad
α(x) = 4 κ_s θ_s \frac{F(x) + \ln(x/2)}{x}, \qquad
ψ(x) = 2 κ_s θ_s^2 \left[ \ln^2(x/2) + (x^2 - 1) F^2(x) \right],
\end{equation*}
```
with
```math
\begin{equation*}
F(x) =
\begin{cases}
\dfrac{{\rm arccosh}(1/x)}{\sqrt{1 - x^2}}, & x < 1, \\[2ex]
1, & x = 1, \\[1ex]
\dfrac{\arccos(1/x)}{\sqrt{x^2 - 1}}, & x > 1.
\end{cases}
\end{equation*}
```
These expressions are exact. The deflection angle points along $\pmb{θ} - \pmb{θ}_c$, and 
$\pmb{θ}_c$ represents the lens center.

## Numerical evaluation
Evaluated as written, the above expressions lose accuracy in two places. `LensFactory` uses the 
following equivalent forms, written in terms of
```math
\begin{equation*}
h(x) = \frac{1 - F(x)}{x^2 - 1}, \qquad g(x) = F(x) + \ln(x/2),
\end{equation*}
```
so that $κ = 2 κ_s h$ and $α = 4 κ_s θ_s g / x$.

**Near the center.** For $x \ll 1$, $F(x) ≃ \ln(2/x)$ and the two terms of $g(x)$ cancel, although 
$g(x)$ itself is of order $x^2 \ln(1/x)$. For $x < 1$ we therefore write 
${\rm arccosh}(1/x) = \ln[(1 + s)/x]$ with $s = \sqrt{1 - x^2}$, and define 
$w = (1 - s)/2 = x^2 / [2 (1 + s)]$. The cancellation can then be done analytically:
```math
\begin{equation*}
g(x) = \frac{\ln(1 - w) + 2 w \ln(2/x)}{s}, \qquad
ψ(x) = 2 κ_s θ_s^2 \ln(1 - w) \ln(w).
\end{equation*}
```
These are the same closed forms (no approximation is involved), but every term is now small when 
$x$ is small.

**Around the scale radius.** At $x = 1$ the expressions for $F$, $h$ and $g$ take the form $0/0$. 
For $|x^2 - 1| < 0.05$ we use the Taylor expansions in $y = x^2 - 1$,
```math
\begin{equation*}
F = \sum_{k=0}^{∞} \frac{(-y)^k}{2k + 1}, \qquad
h = \sum_{k=0}^{∞} \frac{(-y)^k}{2k + 3},
\end{equation*}
```
truncated after 14 terms. At the scale radius itself, $h(1) = 1/3$ and $g(1) = 1 - \ln 2$, i.e., 
$κ = 2 κ_s / 3$ and $α = 4 κ_s θ_s (1 - \ln 2)$.

**At the center.** The potential and the deflection angle vanish, $ψ → 0$ and $α → 0$, whereas the 
convergence diverges logarithmically. `LensFactory` returns $ψ = 0$, $\pmb{α} = 0$ and 
$ψ_{xx} = ψ_{yy} = ∞$ at $\pmb{θ} = \pmb{θ}_c$.

With these forms, the potential, the deflection angle and the convergence are accurate to a 
relative error of $\lesssim 10^{-13}$ at all radii.

In `LensFactory`, to define an NFW lens, the user needs to specify its position in the image plane 
($x_c,~y_c$), its mass ($M_{200}$, defined with respect to 200 times the critical density of the 
Universe at the lens redshift) and either the concentration ($c$) or the scale radius 
($x_s \equiv θ_s$), together with the cosmology and the lens redshift ($z_d$). By default, the lens 
is placed at the origin, i.e., ($x_c,~y_c$) = (0, 0). The elliptical version of this lens is 
described in [Elliptical NFW Mass Distribution (eNFWMD) lens](@ref).

```@docs
Lenses.init_NFWLens
Lenses.NFWLens.potential!
Lenses.NFWLens.deflection!
Lenses.NFWLens.jacobian!
```