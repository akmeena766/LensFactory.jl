# Hernquist lens
The Hernquist profile [1990ApJ...356..359H](@cite) is widely used to describe the stellar mass 
distribution of elliptical galaxies and bulges. Its three-dimensional density profile is given by
```math
\begin{equation*}
ρ(r) = \frac{M}{2π} \frac{r_s}{r \left( r + r_s \right)^3},
\end{equation*}
```
where $M$ is the total mass and $r_s$ is the scale radius. Defining the angular scale radius 
$θ_s = r_s / D_d$, the dimensionless radius $x = |\pmb{θ} - \pmb{θ}_c| / θ_s$ and the characteristic 
convergence $κ_s = M / (2π r_s^2 Σ_{\rm cr})$, the convergence, the (radial) deflection angle and 
the lens potential are [2001astro.ph..2341K](@cite)
```math
\begin{equation*}
κ(x) = κ_s \frac{(2 + x^2) F(x) - 3}{(x^2 - 1)^2}, \qquad
α(x) = 2 κ_s θ_s \frac{x \left[ 1 - F(x) \right]}{x^2 - 1}, \qquad
ψ(x) = 2 κ_s θ_s^2 \left[ F(x) + \ln(x/2) \right],
\end{equation*}
```
where $F(x)$ is the same function as for the [NFW lens](@ref),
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
These expressions are exact, and $\pmb{θ}_c$ represents the lens center.

## Numerical evaluation
In terms of the functions $h(x) = [1 - F(x)] / (x^2 - 1)$ and $g(x) = F(x) + \ln(x/2)$ introduced 
for the [NFW lens](@ref), and of
```math
\begin{equation*}
k(x) = \frac{F(x) - 3 h(x)}{x^2 - 1} = \frac{(2 + x^2) F(x) - 3}{(x^2 - 1)^2},
\end{equation*}
```
the Hernquist lens is given by $κ = κ_s k$, $α = 2 κ_s θ_s\, x\, h$ and $ψ = 2 κ_s θ_s^2\, g$. 
The same two precautions as for the NFW lens apply.

**Near the center.** For $x < 1$ (outside the expansion window below), $g(x)$ is evaluated in the 
form in which the cancellation between $F(x)$ and $\ln(x/2)$ is done analytically, 
$g(x) = [\ln(1 - w) + 2 w \ln(2/x)] / s$ with $s = \sqrt{1 - x^2}$ and $w = x^2 / [2 (1 + s)]$.

**Around the scale radius.** At $x = 1$ the convergence takes the form $0/0$ twice over. For 
$|x^2 - 1| < 0.2$ we use the Taylor expansions in $y = x^2 - 1$,
```math
\begin{equation*}
F = \sum_{m=0}^{∞} \frac{(-y)^m}{2m + 1}, \qquad
h = \sum_{m=0}^{∞} \frac{(-y)^m}{2m + 3}, \qquad
k = \sum_{m=0}^{∞} \frac{4 (m + 1) (-y)^m}{(2m + 3)(2m + 5)},
\end{equation*}
```
truncated after 24 terms. At the scale radius itself, $h(1) = 1/3$ and $k(1) = 4/15$, i.e., 
$α = 2 κ_s θ_s / 3$ and $κ = 4 κ_s / 15$.

**At the center.** The potential and the deflection angle vanish, whereas the convergence diverges 
logarithmically. `LensFactory` returns $ψ = 0$, $\pmb{α} = 0$ and $ψ_{xx} = ψ_{yy} = ∞$ at 
$\pmb{θ} = \pmb{θ}_c$.

In `LensFactory`, to define a Hernquist lens, the user needs to specify five parameters: its 
position in the image plane ($x_c,~y_c$), its total mass ($M$), the scale radius 
($x_s \equiv θ_s$), and the angular diameter distance to the lens ($D_d$). By default, the lens is 
placed at the origin, i.e., ($x_c,~y_c$) = (0, 0). The elliptical version of this lens is described 
in [Elliptical Hernquist Mass Distribution (eHernquistMD) lens](@ref).

```@docs
Lenses.init_HernquistLens
Lenses.HernquistLens.potential!
Lenses.HernquistLens.deflection!
Lenses.HernquistLens.jacobian!
```