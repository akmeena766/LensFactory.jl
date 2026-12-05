module eNFWMDLens


# --------------------------------------------------------------------------------------------------
# Julia inbuilt functions to import
# --------------------------------------------------------------------------------------------------
using QuadGK

# --------------------------------------------------------------------------------------------------
# LensFactory modules to use
# --------------------------------------------------------------------------------------------------
using ..Constants


# --------------------------------------------------------------------------------------------------
# Functions to export
# --------------------------------------------------------------------------------------------------
export potential! 
export deflection!
export jacobian!


# --------------------------------------------------------------------------------------------------
# Helper functions
# --------------------------------------------------------------------------------------------------
# Radial functions of the NFW profile for x = r / r_s:
#    F(x) = acosh(1/x) / sqrt(1 - x^2)   for x < 1
#         = acos(1/x)  / sqrt(x^2 - 1)   for x > 1
#    h(x) = (1 - F) / (x^2 - 1)          -->  κ(x) = 2 κs h(x)
#    g(x) = F + ln(x/2)                  -->  α(x) = 4 κs θs g(x) / x
# These are the exact closed forms. For x < 1 they are written with s = sqrt(1 - x^2) and 
# w = (1 - s)/2 = x^2 / (2 (1 + s)), using acosh(1/x) = ln((1 + s)/x), so that the large terms of 
# F + ln(x/2) cancel analytically (and not numerically) near the center. 
# Around x = 1, where the closed forms become 0/0, we use their Taylor expansion in y = x^2 - 1:
#    F = Σ (-y)^k / (2k + 1),   h = Σ (-y)^k / (2k + 3)
@inline function F_h_g(x::Real)
   y = (x - 1.0) * (x + 1.0)
   if abs(y) < 0.05
      F = 0.0
      h = 0.0
      t = 1.0
      for k in 0:13
         F = F + t / (2.0 * k + 1.0)
         h = h + t / (2.0 * k + 3.0)
         t = - t * y
      end
      return F, h, F + log(0.5 * x)
   elseif x < 1.0
      s = sqrt(-y)
      w = x^2 / (2.0 * (1.0 + s))
      F = log((1.0 + s) / x) / s
      return F, (F - 1.0) / (-y), (log1p(-w) + 2.0 * w * log(2.0 / x)) / s
   else
      s = sqrt(y)
      F = atan(s) / s
      return F, (1.0 - F) / y, F + log(0.5 * x)
   end
end

# Deflection of the elliptical NFW lens in scaled coordinates (x, y), with the major axis along x 
# and axis-ratio q. Closed-form solution of Heyrovský & Karamazov (2024, A&A 690, A19, Eq. 25):
#    α_x - i α_y = z / (z^2 - e^2) * [w F(a) + ln(a / (1 + w))]
# where z = x + iy, e^2 = 1 - q^2, a^2 = x^2 + y^2 / q^2 and w = sqrt(1 - e^2 a^2 / z^2).
# The bracket is evaluated as w g(a) + u ln(a/2) - ln(1 - u/2) with u = 1 - w, which is the same 
# expression but stays accurate for q -> 1. This form is used outside the ellipse a^2 = 1 - τ (see 
# α_xy below); inside, the regularized form α_xy_inner is used.
# Returns the deflection in units of (4 k_s θs_p q), where θs_p = θs / sqrt(q).
@inline function α_xy_closed(x::Real, y::Real, q::Real)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   δ = e2 * a2 / z^2
   w = sqrt(1.0 - δ)
   u = δ / (1.0 + w)

   _, _, g = F_h_g(a)
   G = w * g + u * log(0.5 * a) - log1p(-0.5 * u)
   I = z / (z^2 - e2) * G

   return real(I), -imag(I)
end

# Jacobian of the elliptical NFW lens in scaled coordinates, from the same closed-form solution:
#    κ = ∂(α_x - i α_y)/∂z̄   and   γ1 - i γ2 = ∂(α_x - i α_y)/∂z
# Returns (ψxx, ψyy, ψxy) in units of (4 k_s).
@inline function ψ_ij_closed(x::Real, y::Real, q::Real)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   δ = e2 * a2 / z^2
   w = sqrt(1.0 - δ)
   u = δ / (1.0 + w)

   F, h, g = F_h_g(a)
   G = w * g + u * log(0.5 * a) - log1p(-0.5 * u)

   # Partial derivatives of G(w, a^2) and of w(z, a^2); ∂(a^2)/∂z = x - i y / q^2
   # [using h - F + 1 = a^2 h, so that ∂G/∂(a^2) = (w (h - F) + 1) / (2 a^2) has no cancellation]
   G_w  = F - 1.0 / (1.0 + w)
   G_a2 = 0.5 * (u / a2 + w * h)
   w_z  = δ / (z * w)
   w_a2 = - δ / (2.0 * a2 * w)
   a2_z = complex(x, -y / q^2)

   # γ1 - i γ2
   G_z = G_w * (w_z + w_a2 * a2_z) + G_a2 * a2_z
   γ   = - (z^2 + e2) / (z^2 - e2)^2 * G + z / (z^2 - e2) * G_z

   # Convergence (in the same units)
   κ = 0.5 * h

   return κ + q * real(γ), κ - q * real(γ), - q * imag(γ)
end

# φ(u) = log(1 + u) / u for complex u, with its derivative φ'(u) and χ(u) = (1 - φ(u)) / u
# [Taylor series for |u| < 0.1, where the closed forms lose accuracy]
@inline function φ_u(u::Complex)
   if abs(u) < 0.1
      φ = zero(u)
      t = one(u)
      for k in 0:17
         φ = φ + t / (k + 1.0)
         t = - t * u
      end
      return φ
   else
      return log1p(u) / u
   end
end

@inline function φ_dφ_χ(u::Complex)
   if abs(u) < 0.1
      φ  = zero(u)
      dφ = zero(u)
      χ  = zero(u)
      t  = one(u)
      for k in 0:17
         φ  = φ  + t / (k + 1.0)
         dφ = dφ - (k + 1.0) * t / (k + 2.0)
         χ  = χ  + t / (k + 2.0)
         t  = - t * u
      end
      return φ, dφ, χ
   else
      φ = log1p(u) / u
      return φ, (1.0 / (1.0 + u) - φ) / u, (1.0 - φ) / u
   end
end

# Regularized form of the deflection inside the ellipse a^2 < 1, used for a^2 < 1 - τ.
# The bracket G = w F(a) + ln(a / (1 + w)) vanishes at the foci z = ±e (where w = s), and the closed 
# form is 0/0 there. With s = sqrt(1 - a^2) and the identity s F(a) = ln((1 + s) / a),
#    G = (w - s) Ĝ,   Ĝ = F(a) - φ(u) / (1 + s),   u = (w - s) / (1 + s),
#    w - s = a^2 (z^2 - e^2) / (z^2 (w + s)),
# so that the factor (z^2 - e^2) cancels analytically:
#    α_x - i α_y = a^2 Ĝ / (z (w + s))
# Returns the deflection in units of (4 k_s θs_p q).
@inline function α_xy_inner(x::Real, y::Real, q::Real)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   F, _, _ = F_h_g(a)
   s = sqrt((1.0 - a) * (1.0 + a))
   w = sqrt(1.0 - e2 * a2 / z^2)
   u = a2 * (z^2 - e2) / (z^2 * (w + s) * (1.0 + s))

   Ĝ = F - φ_u(u) / (1.0 + s)
   I = a2 * Ĝ / (z * (w + s))

   return real(I), -imag(I)
end

# Jacobian from the regularized form, γ1 - i γ2 = q ∂(α_x - i α_y)/∂z and κ = 2 κs h(a), with
#    ∂Ĝ/∂z = (h - F) / (2 a^2) ∂(a^2)/∂z - [φ'(u) ∂w/∂z - χ(u) ∂s/∂z] / (1 + s)^2,
#    ∂s/∂z = -∂(a^2)/∂z / (2 s),   ∂(a^2)/∂z = x - i y / q^2
# Returns (ψxx, ψyy, ψxy) in units of (4 k_s).
@inline function ψ_ij_inner(x::Real, y::Real, q::Real)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   F, h, _ = F_h_g(a)
   s = sqrt((1.0 - a) * (1.0 + a))
   δ = e2 * a2 / z^2
   w = sqrt(1.0 - δ)
   u = a2 * (z^2 - e2) / (z^2 * (w + s) * (1.0 + s))
   φ, dφ, χ = φ_dφ_χ(u)

   Ĝ = F - φ / (1.0 + s)
   N = 1.0 / (z * (w + s))
   I = a2 * Ĝ * N

   # Derivatives with respect to z (at fixed z̄)
   a2_z = complex(x, -y / q^2)
   w_z  = δ / (z * w) - δ / (2.0 * a2 * w) * a2_z
   s_z  = - a2_z / (2.0 * s)
   Ĝ_z  = 0.5 * (h - F) * (a2_z / a2) - (dφ * w_z - χ * s_z) / (1.0 + s)^2

   # γ1 - i γ2 (divided by q)
   γ = N * (a2_z * Ĝ + a2 * Ĝ_z) - I * (1.0 / z + (w_z + s_z) / (w + s))

   # Convergence (in the same units)
   κ = 0.5 * h

   return κ + q * real(γ), κ - q * real(γ), - q * imag(γ)
end

# Inside the ellipse a^2 = 1 - τ, which contains both foci, the regularized form is used; outside it, 
# the closed form. [τ = min(0.05, q^2 / 4) keeps the foci, at a^2 = 1 - q^2, on the inner side.]
@inline function α_xy(x::Real, y::Real, q::Real)
   if x^2 + y^2 / q^2 < 1.0 - min(0.05, 0.25 * q^2)
      return α_xy_inner(x, y, q)
   else
      return α_xy_closed(x, y, q)
   end
end

@inline function ψ_ij(x::Real, y::Real, q::Real)
   if x^2 + y^2 / q^2 < 1.0 - min(0.05, 0.25 * q^2)
      return ψ_ij_inner(x, y, q)
   else
      return ψ_ij_closed(x, y, q)
   end
end

# Integrand for the potential (one-dimensional integral over the deflection), after the substitution 
# u = t^4, which removes the logarithmic singularity of the integrand at u = 0
function I_integrand(t::Real, x::Real, y::Real, q::Real)
   e2u = (1.0 - q) * (1.0 + q) * t^4
   ξ   = t^2 * sqrt(x^2 + y^2 / (1.0 - e2u))
   _, _, g = F_h_g(ξ)
   return 4.0 * g / (t * sqrt(1.0 - e2u))
end

function I_integral(x::Real, y::Real, q::Real)
   I, _ = quadgk(t -> I_integrand(t, x, y, q), 0.0, 1.0; rtol = 1.0E-12)
   return I
end


# --------------------------------------------------------------------------------------------------
# Main functions
# --------------------------------------------------------------------------------------------------
"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = 4.0 * k_s
   κs = κs * θs_p^2

   # Precompute trigonometric functions
   pa_rad = deg2rad(pa)
   cos_pa = cos(pa_rad)
   sin_pa = sin(pa_rad)

   # Coordinate in the rotated frame
   dx_r = + (θx - θxc) * cos_pa + (θy - θyc) * sin_pa
   dy_r = - (θx - θxc) * sin_pa + (θy - θyc) * cos_pa

   # Scaled coordinates
   x = dx_r / θs_p
   y = dy_r / θs_p

   # Potential vanishes at the center
   if x^2 + y^2 == 0.0
      return ψ
   end

   # Calculate integral
   I = I_integral(x, y, q)

   # Calculate potential
   ψ_up = ψ + κs * 0.5 * q * I

   return ψ_up
end

"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = 4.0 * k_s
   κs = κs * θs_p^2

   # Precompute trigonometric functions
   pa_rad = deg2rad(pa)
   cos_pa = cos(pa_rad)
   sin_pa = sin(pa_rad)

   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         # Coordinate in the rotated frame
         dx_r = + (θx[i, j] - θxc) * cos_pa + (θy[i, j] - θyc) * sin_pa
         dy_r = - (θx[i, j] - θxc) * sin_pa + (θy[i, j] - θyc) * cos_pa

         # Scaled coordinates
         x = dx_r / θs_p
         y = dy_r / θs_p

         # Potential vanishes at the center
         if x^2 + y^2 == 0.0
            continue
         end

         # Calculate integral
         I = I_integral(x, y, q)

         # Calculate potential
         ψ[i, j] += κs * 0.5 * q * I
      end
   end
   return nothing
end

"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = 4.0 * k_s
   κs = κs * θs_p

   # Precompute trigonometric functions
   pa_rad = deg2rad(pa)
   cos_pa = cos(pa_rad)
   sin_pa = sin(pa_rad)

   # Coordinate in the rotated frame
   dx_r = + (θx - θxc) * cos_pa + (θy - θyc) * sin_pa
   dy_r = - (θx - θxc) * sin_pa + (θy - θyc) * cos_pa

   # Scaled coordinates
   x = dx_r / θs_p
   y = dy_r / θs_p

   # Deflection vanishes at the center
   if x^2 + y^2 == 0.0
      return ψx, ψy
   end

   # Calculate deflection vector in rotated frame
   αx, αy = α_xy(x, y, q)
   ψx_r = κs * q * αx
   ψy_r = κs * q * αy

   # Get deflection vector in original frame
   ψx_up = ψx + ψx_r * cos_pa - ψy_r * sin_pa
   ψy_up = ψy + ψx_r * sin_pa + ψy_r * cos_pa

   return ψx_up, ψy_up
end

"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = 4.0 * k_s
   κs = κs * θs_p

   # Precompute trigonometric functions
   pa_rad = deg2rad(pa)
   cos_pa = cos(pa_rad)
   sin_pa = sin(pa_rad)

   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         # Coordinate in the rotated frame
         dx_r = + (θx[i, j] - θxc) * cos_pa + (θy[i, j] - θyc) * sin_pa
         dy_r = - (θx[i, j] - θxc) * sin_pa + (θy[i, j] - θyc) * cos_pa

         # Scaled coordinates
         x = dx_r / θs_p
         y = dy_r / θs_p

         # Deflection vanishes at the center
         if x^2 + y^2 == 0.0
            continue
         end

         # Calculate deflection vector in rotated frame
         αx, αy = α_xy(x, y, q)
         ψx_r = κs * q * αx
         ψy_r = κs * q * αy

         # Get deflection vector in original frame
         ψx[i, j] += ψx_r * cos_pa - ψy_r * sin_pa
         ψy[i, j] += ψx_r * sin_pa + ψy_r * cos_pa
      end
   end
   return nothing
end

"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = 4.0 * k_s

   # Precompute trigonometric functions
   pa_rad = deg2rad(pa)
   cos_pa = cos(pa_rad)
   sin_pa = sin(pa_rad)
   sin_2pa = sin(2.0 * pa_rad)
   cos_2pa = cos(2.0 * pa_rad)

   # Coordinate in the rotated frame
   dx_r = + (θx - θxc) * cos_pa + (θy - θyc) * sin_pa
   dy_r = - (θx - θxc) * sin_pa + (θy - θyc) * cos_pa

   # Scaled coordinates
   x = dx_r / θs_p
   y = dy_r / θs_p

   # Convergence diverges at the center
   if x^2 + y^2 == 0.0
      return ψxx + Inf, ψyy + Inf, ψxy
   end
   
   # Calculate Jacobian in rotated frame
   ψxx_s, ψyy_s, ψxy_s = ψ_ij(x, y, q)
   ψxx_r = κs * ψxx_s
   ψyy_r = κs * ψyy_s
   ψxy_r = κs * ψxy_s

   # Get jacobian in original frame
   ψxx_up = ψxx + ψxx_r * cos_pa^2 - ψxy_r * sin_2pa + ψyy_r * sin_pa^2
   ψyy_up = ψyy + ψxx_r * sin_pa^2 + ψxy_r * sin_2pa + ψyy_r * cos_pa^2
   ψxy_up = ψxy + 0.5 * sin_2pa * (ψxx_r - ψyy_r) + cos_2pa * ψxy_r

   return ψxx_up, ψyy_up, ψxy_up
end

"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = 4.0 * k_s

   # Precompute trigonometric functions
   pa_rad = deg2rad(pa)
   cos_pa = cos(pa_rad)
   sin_pa = sin(pa_rad)
   sin_2pa = sin(2.0 * pa_rad)
   cos_2pa = cos(2.0 * pa_rad)

   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         # Coordinate in the rotated frame
         dx_r = + (θx[i, j] - θxc) * cos_pa + (θy[i, j] - θyc) * sin_pa
         dy_r = - (θx[i, j] - θxc) * sin_pa + (θy[i, j] - θyc) * cos_pa

         # Scaled coordinates
         x = dx_r / θs_p
         y = dy_r / θs_p

         # Convergence diverges at the center
         if x^2 + y^2 == 0.0
            ψxx[i, j] = ψxx[i, j] + Inf
            ψyy[i, j] = ψyy[i, j] + Inf
            continue
         end

         # Calculate Jacobian in rotated frame
         ψxx_s, ψyy_s, ψxy_s = ψ_ij(x, y, q)
         ψxx_r = κs * ψxx_s
         ψyy_r = κs * ψyy_s
         ψxy_r = κs * ψxy_s

         # Get jacobian in original frame
         ψxx[i, j] += ψxx_r * cos_pa^2 - ψxy_r * sin_2pa + ψyy_r * sin_pa^2
         ψyy[i, j] += ψxx_r * sin_pa^2 + ψxy_r * sin_2pa + ψyy_r * cos_pa^2
         ψxy[i, j] += 0.5 * sin_2pa * (ψxx_r - ψyy_r) + cos_2pa * ψxy_r
      end
   end
   return nothing
end

# @inline function F_x(x::Real)
#    if x < 0.999999999
#       if x > 1E-6 
#          arg = sqrt( 1.0 - x^2 )
#          return atanh( arg ) / arg
#       else
#          return log(2.0 / x)
#       end
#    elseif x > 1.000000001 
#       arg = sqrt( x^2 - 1.0 )
#       return atan( arg ) / arg
#    else
#       return 1.0
#    end
# end

# @inline function α_r(x::Real)
#    return (F_x(x) + log(0.5 * x)) / x
# end

# @inline function κ_r(x::Real)
#    return 0.5 * (1.0 - F_x(x)) / (x^2 - 1.0)
# end

# @inline function κ_dr(x::Real)
#    return 0.5 * (3.0 * x^2 * F_x(x) - 2.0 * x^2 - 1.0) / (x * (x^2 - 1.0)^2)
# end

# function I_integrand(u::Real, x::Real, y::Real, q::Real)
#    ξ_u = sqrt(u * (x^2 + y^2 / (1.0 - (1.0 - q^2) * u)))
#    return ξ_u * α_r(ξ_u) / (u * sqrt(1.0 - (1.0 - q^2) * u))
# end

# function I_integral(x::Real, y::Real, q::Real)
#    I, _ = quadgk(u -> I_integrand(u, x, y, q), 0, 1)
#    return I
# end

# function J_integrand(u::Real, x::Real, y::Real, q::Real, n::Int64)
#    ξ_u = sqrt(u * (x^2 + y^2 / (1.0 - (1.0 - q^2) * u)))
#    return κ_r(ξ_u) / (1.0 - (1.0 - q^2) * u)^(n + 0.5)
# end

# function J_integral(x::Real, y::Real, q::Real, n::Int64)
#    J, _ = quadgk(u -> J_integrand(u, x, y, q, n), 0, 1)
#    return J
# end

# function K_integrand(u::Real, x::Real, y::Real, q::Real, n::Int64)
#    ξ_u = sqrt(u * (x^2 + y^2 / (1.0 - (1.0 - q^2) * u)))
#    return 0.5 * u * κ_dr(ξ_u) / ξ_u / (1.0 - (1.0 - q^2) * u)^(n + 0.5)
# end

# function K_integral(x::Real, y::Real, q::Real, n::Int64)
#    K, _ = quadgk(u -> K_integrand(u, x, y, q, n), 0, 1)
#    return K
# end


# # --------------------------------------------------------------------------------------------------
# # Main functions
# # --------------------------------------------------------------------------------------------------
# """
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = 4.0 * k_s
#    κs = κs * θs_p^2

#    # Precompute trigonometric functions
#    pa_rad = deg2rad(pa)
#    cos_pa = cos(pa_rad)
#    sin_pa = sin(pa_rad)

#    # Coordinate in the rotated frame
#    dx_r = + (θx - θxc) * cos_pa + (θy - θyc) * sin_pa
#    dy_r = - (θx - θxc) * sin_pa + (θy - θyc) * cos_pa

#    # Scaled coordinates
#    x = dx_r / θs_p + eps()
#    y = dy_r / θs_p + eps()

#    # Calculate integral
#    I = I_integral(x, y, q)

#    # Calculate potential
#    ψ_up = ψ + κs * 0.5 * q * I

#    return ψ_up
# end

# """
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = 4.0 * k_s
#    κs = κs * θs_p^2

#    # Precompute trigonometric functions
#    pa_rad = deg2rad(pa)
#    cos_pa = cos(pa_rad)
#    sin_pa = sin(pa_rad)

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          # Coordinate in the rotated frame
#          dx_r = + (θx[i, j] - θxc) * cos_pa + (θy[i, j] - θyc) * sin_pa
#          dy_r = - (θx[i, j] - θxc) * sin_pa + (θy[i, j] - θyc) * cos_pa

#          # Scaled coordinates
#          x = dx_r / θs_p + eps()
#          y = dy_r / θs_p + eps()

#          # Calculate integral
#          I = I_integral(x, y, q)

#          # Calculate potential
#          ψ[i, j] += κs * 0.5 * q * I
#       end
#    end
#    return nothing
# end

# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = 4.0 * k_s
#    κs = κs * θs_p

#    # Precompute trigonometric functions
#    pa_rad = deg2rad(pa)
#    cos_pa = cos(pa_rad)
#    sin_pa = sin(pa_rad)

#    # Coordinate in the rotated frame
#    dx_r = + (θx - θxc) * cos_pa + (θy - θyc) * sin_pa
#    dy_r = - (θx - θxc) * sin_pa + (θy - θyc) * cos_pa

#    # Scaled coordinates
#    x = dx_r / θs_p + eps()
#    y = dy_r / θs_p + eps()

#       # Calculate integrals
#    J_0 = J_integral(x, y, q, 0)
#    J_1 = J_integral(x, y, q, 1)

#    # Calculate deflection vector in rotated frame
#    ψx_r = κs * q * x * J_0
#    ψy_r = κs * q * y * J_1

#    # Get deflection vector in original frame
#    ψx_up = ψx + ψx_r * cos_pa - ψy_r * sin_pa
#    ψy_up = ψy + ψx_r * sin_pa + ψy_r * cos_pa

#    return ψx_up, ψy_up
# end

# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = 4.0 * k_s
#    κs = κs * θs_p

#    # Precompute trigonometric functions
#    pa_rad = deg2rad(pa)
#    cos_pa = cos(pa_rad)
#    sin_pa = sin(pa_rad)

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          # Coordinate in the rotated frame
#          dx_r = + (θx[i, j] - θxc) * cos_pa + (θy[i, j] - θyc) * sin_pa
#          dy_r = - (θx[i, j] - θxc) * sin_pa + (θy[i, j] - θyc) * cos_pa

#          # Scaled coordinates
#          x = dx_r / θs_p + eps()
#          y = dy_r / θs_p + eps()

#          # Calculate integrals
#          J_0 = J_integral(x, y, q, 0)
#          J_1 = J_integral(x, y, q, 1)

#          # Calculate deflection vector in rotated frame
#          ψx_r = κs * q * x * J_0
#          ψy_r = κs * q * y * J_1

#          # Get deflection vector in original frame
#          ψx[i, j] += ψx_r * cos_pa - ψy_r * sin_pa
#          ψy[i, j] += ψx_r * sin_pa + ψy_r * cos_pa
#       end
#    end
#    return nothing
# end

# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = 4.0 * k_s

#    # Precompute trigonometric functions
#    pa_rad = deg2rad(pa)
#    cos_pa = cos(pa_rad)
#    sin_pa = sin(pa_rad)
#    sin_2pa = sin(2.0 * pa_rad)
#    cos_2pa = cos(2.0 * pa_rad)

#    # Coordinate in the rotated frame
#    dx_r = + (θx - θxc) * cos_pa + (θy - θyc) * sin_pa
#    dy_r = - (θx - θxc) * sin_pa + (θy - θyc) * cos_pa

#    # Scaled coordinates
#    x = dx_r / θs_p + eps()
#    y = dy_r / θs_p + eps()
   
#    # Calculate integrals
#    J_0 = J_integral(x, y, q, 0)
#    J_1 = J_integral(x, y, q, 1)
#    K_0 = K_integral(x, y, q, 0)
#    K_1 = K_integral(x, y, q, 1)
#    K_2 = K_integral(x, y, q, 2)

#    # Calculate Jacobian in rotated frame
#    ψxx_r = κs * q * (J_0 + 2.0 * x^2 * K_0)
#    ψyy_r = κs * q * (J_1 + 2.0 * y^2 * K_2)
#    ψxy_r = κs * q * (2.0 * x * y * K_1)

#    # Get jacobian in original frame
#    ψxx_up = ψxx + ψxx_r * cos_pa^2 - ψxy_r * sin_2pa + ψyy_r * sin_pa^2
#    ψyy_up = ψyy + ψxx_r * sin_pa^2 + ψxy_r * sin_2pa + ψyy_r * cos_pa^2
#    ψxy_up = ψxy + 0.5 * sin_2pa * (ψxx_r - ψyy_r) + cos_2pa * ψxy_r

#    return ψxx_up, ψyy_up, ψxy_up
# end

# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = 4.0 * k_s

#    # Precompute trigonometric functions
#    pa_rad = deg2rad(pa)
#    cos_pa = cos(pa_rad)
#    sin_pa = sin(pa_rad)
#    sin_2pa = sin(2.0 * pa_rad)
#    cos_2pa = cos(2.0 * pa_rad)

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          # Coordinate in the rotated frame
#          dx_r = + (θx[i, j] - θxc) * cos_pa + (θy[i, j] - θyc) * sin_pa
#          dy_r = - (θx[i, j] - θxc) * sin_pa + (θy[i, j] - θyc) * cos_pa

#          # Scaled coordinates
#          x = dx_r / θs_p + eps()
#          y = dy_r / θs_p + eps()

#          # Calculate integrals
#          J_0 = J_integral(x, y, q, 0)
#          J_1 = J_integral(x, y, q, 1)
#          K_0 = K_integral(x, y, q, 0)
#          K_1 = K_integral(x, y, q, 1)
#          K_2 = K_integral(x, y, q, 2)

#          # Calculate Jacobian in rotated frame
#          ψxx_r = κs * q * (J_0 + 2.0 * x^2 * K_0)
#          ψyy_r = κs * q * (J_1 + 2.0 * y^2 * K_2)
#          ψxy_r = κs * q * (2.0 * x * y * K_1)

#          # Get jacobian in original frame
#          ψxx[i, j] += ψxx_r * cos_pa^2 - ψxy_r * sin_2pa + ψyy_r * sin_pa^2
#          ψyy[i, j] += ψxx_r * sin_pa^2 + ψxy_r * sin_2pa + ψyy_r * cos_pa^2
#          ψxy[i, j] += 0.5 * sin_2pa * (ψxx_r - ψyy_r) + cos_2pa * ψxy_r
#       end
#    end
# end

end