# Truncated NFW (tNFW) lens
The truncated NFW profile of [2009JCAP...01..015B](@cite) multiplies the [NFW lens](@ref) profile by 
a smooth truncation factor. `LensFactory` uses their model with $n = 2$,
```math
\begin{equation*}
ρ(r) = \frac{ρ_s}{(r/r_s) \left( 1 + r/r_s \right)^2} \left( \frac{r_t^2}{r^2 + r_t^2} \right)^2,
\end{equation*}
```
where $r_t$ is the truncation radius. The density follows the NFW profile for $r \ll r_t$ and falls 
off as $r^{-7}$ for $r \gg r_t$, so that the total mass is finite. With the same notation as for the 
[NFW lens](@ref), $x = |\pmb{θ} - \pmb{θ}_c| / θ_s$ and $κ_s = ρ_s r_s / Σ_{\rm cr}$, and with 
$τ = r_t / r_s = θ_t / θ_s$, the convergence is [2009JCAP...01..015B](@cite)
```math
\begin{equation*}
\begin{split}
κ(x) = \frac{κ_s τ^4}{(τ^2 + 1)^3} \Bigg[ & 2 (τ^2 + 1)\, h(x) + 8 F(x) + \frac{τ^4 - 1}{τ^2 (τ^2 + x^2)} 
       - \frac{π \left[ 4 (τ^2 + x^2) + τ^2 + 1 \right]}{(τ^2 + x^2)^{3/2}} \\
     & + \frac{τ^2 (τ^4 - 1) + (τ^2 + x^2)(3 τ^4 - 6 τ^2 - 1)}{τ^3 (τ^2 + x^2)^{3/2}}\, L(x) \Bigg],
\end{split}
\end{equation*}
```
where $F(x)$ and $h(x) = [1 - F(x)] / (x^2 - 1)$ are defined as for the [NFW lens](@ref) and
```math
\begin{equation*}
L(x) = \ln \left( \frac{x}{\sqrt{τ^2 + x^2} + τ} \right).
\end{equation*}
```
The (radial) deflection angle is $α(x) = 4 κ_s θ_s\, m(x) / x$, where $m(x)$ is the projected mass 
within $x$ in units of $4 π ρ_s r_s^3$,
```math
\begin{equation*}
\begin{split}
m(x) = \frac{τ^4}{2 (τ^2 + 1)^3} \Bigg[ & 2 \left( τ^2 + 1 + 4 (x^2 - 1) \right) F(x) 
       + \frac{π (3 τ^2 - 1) + 2 τ (τ^2 - 3) \ln τ}{τ} \\
     & + \frac{- τ^3 π \left[ 4 (τ^2 + x^2) - τ^2 - 1 \right] + \left[ τ^2 (1 - τ^4) + (τ^2 + x^2)(3 τ^4 - 6 τ^2 - 1) \right] L(x)}{τ^3 \sqrt{τ^2 + x^2}} \Bigg],
\end{split}
\end{equation*}
```
and the lens potential, normalized such that $ψ(0) = 0$, is $ψ(x) = 4 κ_s θ_s^2\, p(x)$ with
$p(x) = \int_0^x m(x') / x'\, {\rm d}x'$,
```math
\begin{equation*}
\begin{split}
p(x) = \frac{1}{2 (τ^2 + 1)^3} \Big[ & τ^3 π \left[ (3 τ^2 - 1) \ln \left( τ + \sqrt{τ^2 + x^2} \right) - 4 τ \sqrt{τ^2 + x^2} \right] 
       + (3 τ^4 - 6 τ^2 - 1)\, τ \sqrt{τ^2 + x^2}\, L(x) + τ^4 (τ^2 - 3) L^2(x) \\
     & + 8 τ^4 (x^2 - 1) F(x) + τ^4 (τ^2 - 3)(x^2 - 1) F^2(x) 
       + τ^2 \left[ 2 τ^2 (τ^2 - 3) \ln τ - 3 τ^4 - 2 τ^2 + 1 \right] \ln x + C(τ) \Big],
\end{split}
\end{equation*}
```
```math
\begin{equation*}
C(τ) = τ^2 \left\{ τ^2 \left[ 4 π τ + (τ^2 - 3) \ln^2 2 + 8 \ln 2 \right] 
       - \ln(2τ) \left[ 1 + 6 τ^2 - 3 τ^4 + τ^2 (τ^2 - 3) \ln(2τ) + π τ (3 τ^2 - 1) \right] \right\}.
\end{equation*}
```
These expressions are exact. The total projected mass is $4 π ρ_s r_s^3\, m_∞$ with
```math
\begin{equation*}
m_∞ = \lim_{x → ∞} m(x) = \frac{τ^2}{2 (τ^2 + 1)^3} \left[ π τ (3 τ^2 - 1) + 2 τ^2 (τ^2 - 3) \ln τ - 3 τ^4 - 2 τ^2 + 1 \right].
\end{equation*}
```
For $τ → ∞$ the lens reduces to the NFW lens.

## Numerical evaluation
The functions $F$, $h$ and $g = F + \ln(x/2)$ are evaluated as described for the 
[NFW lens](@ref), including the Taylor expansions around $x = 1$. In addition:

**Near the center.** For $x \ll \min(1, τ)$, the brackets of $m(x)$ and $p(x)$ are sums of terms of 
order $\ln x$ and $1$ that cancel down to order $x^2 \ln x$, so that evaluated as written, the 
deflection angle and the potential lose all accuracy close to the center. Substituting 
$F = g - \ln(x/2)$ and $L = \ln[x/(2τ)] - ℓ$ with
```math
\begin{equation*}
ℓ(x) = \ln \left( \frac{S + τ}{2τ} \right) = \ln \left( 1 + \frac{x^2}{2 τ (S + τ)} \right), \qquad S = \sqrt{τ^2 + x^2},
\end{equation*}
```
which is of order $x^2$, all large terms cancel analytically, and
```math
\begin{equation*}
\begin{split}
m(x) = \frac{τ^4}{2 (τ^2 + 1)^3} \Bigg\{ & 2 (τ^2 - 3 + 4 x^2)\, g(x) - c(x)\, ℓ(x) \\
     & + x^2 \left[ d(x) \ln \frac{x}{2τ} - 8 \ln \frac{x}{2} + π \left( \frac{3 τ^2 - 1}{τ S (S + τ)} - \frac{4}{S} \right) \right] \Bigg\},
\end{split}
\end{equation*}
```
```math
\begin{equation*}
c(x) = \frac{2 τ^4 (τ^2 - 3) + x^2 b}{τ^3 S}, \qquad 
d(x) = \frac{b}{τ^3 S} - \frac{2 (τ^2 - 3)}{S (S + τ)}, \qquad 
b = 3 τ^4 - 6 τ^2 - 1,
\end{equation*}
```
```math
\begin{equation*}
\begin{split}
p(x) = \frac{1}{2 (τ^2 + 1)^3} \Bigg\{ & τ^4 a\, x^2 λ^2 + x^2 \left[ \frac{b\, τ μ}{S + τ} - 8 τ^4 λ - \frac{4 π τ^4}{S + τ} \right] 
       + τ^4 (x^2 - 1)\, g(x) \left[ 8 + a \left( g(x) - 2 λ \right) \right] \\
     & + ℓ(x) \left[ τ^4 a \left( ℓ(x) - 2 μ \right) - b\, τ S + π τ^3 (3 τ^2 - 1) \right] \Bigg\},
\end{split}
\end{equation*}
```
with $a = τ^2 - 3$, $λ = \ln(x/2)$ and $μ = \ln[x/(2τ)]$. Every term is now of order 
$x^2 \ln^2 x$ or smaller. These forms are used for $x < \min(3, 3τ)$, and the original ones outside.

**At the center.** The potential and the deflection angle vanish, whereas the convergence diverges 
logarithmically. `LensFactory` returns $ψ = 0$, $\pmb{α} = 0$ and $ψ_{xx} = ψ_{yy} = ∞$ at 
$\pmb{θ} = \pmb{θ}_c$.

With these forms, the potential, the deflection angle and the Jacobian are accurate to a relative 
error of $\lesssim 3 × 10^{-14}$ for $x \le 10$, including the center and $x = 1$. Further out the 
terms of order $x/τ$ in the bracket of $m(x)$ cancel, and the error grows to $\lesssim 3 × 10^{-12}$ 
at $x = 10^3$ and $\lesssim 5 × 10^{-11}$ at $x = 10^4$ (for small $τ$, where $x/τ$ is largest). The 
convergence is accurate to $\lesssim 3 × 10^{-13}$ for $x < 3τ$. Far outside the truncation radius, 
$κ ∝ x^{-6}$ is the difference of terms of order $1/x$, and its relative error grows as 
$∼ 10^{-16} (x/τ)^5$; there $κ$ is negligible compared with $α/x$, and the Jacobian is not affected.

In `LensFactory`, to define a tNFW lens, the user needs to specify its position in the image plane 
($x_c,~y_c$), its mass ($M_{200}$), either the concentration ($c$) or the scale radius 
($x_s \equiv θ_s$), and the truncation radius ($x_t \equiv θ_t$), together with the cosmology and the 
lens redshift ($z_d$). Here $M_{200}$ and $c$ are those of the untruncated NFW profile, which fix 
$ρ_s$ and $r_s$; the total mass of the truncated lens is smaller,
$M_{\rm tot} = M_{200}\, m_∞ / [\ln(1 + c) - c / (1 + c)]$. By default, the lens is placed at the 
origin, i.e., ($x_c,~y_c$) = (0, 0).

```@docs
Lenses.init_tNFWLens
Lenses.tNFWLens.potential!
Lenses.tNFWLens.deflection!
Lenses.tNFWLens.jacobian!
```