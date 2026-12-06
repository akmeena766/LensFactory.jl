module eHernquistMDLens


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
# Radial functions of the Hernquist profile for x = r / r_s (exact closed forms; around x = 1, where 
# they become 0/0, their Taylor expansions in y = x^2 - 1 are used):
#    F(x) = acosh(1/x) / sqrt(1 - x^2)   for x < 1,   acos(1/x) / sqrt(x^2 - 1)   for x > 1
#    h(x) = (1 - F) / (x^2 - 1)                     -->  α(x) = 2 κs θs x h(x)
#    k(x) = (F - 3h) / (x^2 - 1)                    -->  κ(x) = κs k(x)
#    F = Σ (-y)^m / (2m + 1),   h = Σ (-y)^m / (2m + 3),   k = Σ 4 (m + 1) (-y)^m / ((2m + 3)(2m + 5))
@inline function F_h_k(x::Real)
   y = (x - 1.0) * (x + 1.0)
   if abs(y) < 0.2
      F = 0.0
      h = 0.0
      k = 0.0
      t = 1.0
      for m in 0:23
         F = F + t / (2.0 * m + 1.0)
         h = h + t / (2.0 * m + 3.0)
         k = k + t * 4.0 * (m + 1.0) / ((2.0 * m + 3.0) * (2.0 * m + 5.0))
         t = - t * y
      end
      return F, h, k
   elseif x < 1.0
      s = sqrt(-y)
      F = log((1.0 + s) / x) / s
   else
      s = sqrt(y)
      F = atan(s) / s
   end
   h = (1.0 - F) / y
   return F, h, (F - 3.0 * h) / y
end


# h(x) only (used by the potential)
@inline function h_x(x::Real)
   y = (x - 1.0) * (x + 1.0)
   if abs(y) < 0.2
      h = 0.0
      t = 1.0
      for m in 0:23
         h = h + t / (2.0 * m + 3.0)
         t = - t * y
      end
      return h
   elseif x < 1.0
      s = sqrt(-y)
      return (1.0 - log((1.0 + s) / x) / s) / y
   else
      s = sqrt(y)
      return (1.0 - atan(s) / s) / y
   end
end


# χ(u) = (1 - φ(u)) / u with φ(u) = log(1 + u) / u, and its derivative χ'(u), for complex u
# [Taylor series for |u| < 0.1: χ = Σ (-u)^j / (j + 2),  χ' = -Σ (j + 1) (-u)^j / (j + 3)]
@inline function χ_u(u::Complex)
   if abs(u) < 0.1
      χ = zero(u)
      t = one(u)
      for j in 0:17
         χ = χ + t / (j + 2.0)
         t = - t * u
      end
      return χ
   else
      return (1.0 - log1p(u) / u) / u
   end
end

@inline function χ_dχ(u::Complex)
   if abs(u) < 0.1
      χ  = zero(u)
      dχ = zero(u)
      t  = one(u)
      for j in 0:17
         χ  = χ  + t / (j + 2.0)
         dχ = dχ - (j + 1.0) * t / (j + 3.0)
         t  = - t * u
      end
      return χ, dχ
   else
      φ  = log1p(u) / u
      χ  = (1.0 - φ) / u
      dφ = (1.0 / (1.0 + u) - φ) / u
      return χ, - (dφ + χ) / u
   end
end


# Closed-form deflection of the elliptical Hernquist lens in scaled coordinates (x, y), with the 
# major axis along x and axis-ratio q. The Hernquist density is the derivative of the NFW density 
# with respect to the scale radius, 1 / (r (r + r_s)^3) = -(1/2) ∂/∂r_s [1 / (r (r + r_s)^2)], and 
# lensing is linear in the density. Applying the same derivative to the closed-form deflection of the
# elliptical NFW lens (Heyrovský & Karamazov 2024, A&A 690, A19, Eq. 25; see eNFWMDLens.jl) gives
#    α_x - i α_y = 2 { z P / (z^2 - e^2) - 2 e^2 z G / (z^2 - e^2)^2 }
# with
#    G = w F(a) + ln(a / (1 + w)),   P = u + w a^2 h(a),
# where z = x + iy, e^2 = 1 - q^2, a^2 = x^2 + y^2 / q^2, w = sqrt(1 - e^2 a^2 / z^2) and u = 1 - w.
# This form is 0/0 (twice) at the foci z = ±e; it is used for a^2 >= 2 (deflection) and in a thin band 
# around a = 1 (Jacobian), see α_xy and ψ_ij below.
# Returns the deflection in units of (κs θs_p q), where θs_p = θs / sqrt(q).
@inline function α_xy_closed(x::Real, y::Real, q::Real)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   δ = e2 * a2 / z^2
   w = sqrt(1.0 - δ)
   u = δ / (1.0 + w)

   F, h, _ = F_h_k(a)
   G = w * F + log(0.5 * a) - log1p(-0.5 * u)
   P = u + w * a2 * h
   J = z * P / (z^2 - e2) - 2.0 * e2 * z * G / (z^2 - e2)^2

   return 2.0 * real(J), -2.0 * imag(J)
end

# Jacobian from the closed form:  κ = k(a)  and  γ1 - i γ2 = q ∂(α_x - i α_y)/∂z
# Returns (ψxx, ψyy, ψxy) in units of κs.
@inline function ψ_ij_closed(x::Real, y::Real, q::Real)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   δ = e2 * a2 / z^2
   w = sqrt(1.0 - δ)
   u = δ / (1.0 + w)

   F, h, k = F_h_k(a)
   G = w * F + log(0.5 * a) - log1p(-0.5 * u)
   P = u + w * a2 * h

   # Derivatives with respect to z (at fixed z̄) of w, G and P; ∂(a^2)/∂z = x - i y / q^2
   # [using ∂G/∂w = F - 1/(1 + w), ∂G/∂(a^2) = (u / a^2 + w h) / 2 and d(a^2 h)/d(a^2) = k / 2]
   a2_z = complex(x, -y / q^2)
   w_z  = δ / (z * w) - δ / (2.0 * a2 * w) * a2_z
   G_z  = (F - 1.0 / (1.0 + w)) * w_z + 0.5 * (u / a2 + w * h) * a2_z
   P_z  = (a2 * h - 1.0) * w_z + 0.5 * w * k * a2_z

   # (γ1 - i γ2) / (2 q)
   d = z^2 - e2
   γ = - (z^2 + e2) / d^2 * P + z / d * P_z + 2.0 * e2 * (3.0 * z^2 + e2) / d^3 * G - 2.0 * e2 * z / d^2 * G_z

   return k + 2.0 * q * real(γ), k - 2.0 * q * real(γ), - 2.0 * q * imag(γ)
end


# Regularized form of the same deflection, without the 0/0 at the foci. With s = sqrt(1 - a^2) 
# (real for a < 1, imaginary for a > 1; the result does not depend on the sign of s) and the 
# identity s F(a) = ln((1 + s) / a), the bracket G vanishes at the foci (where w = s) as
#    G = (w - s) Ĝ,   Ĝ = F - φ(u) / (1 + s),   u = (w - s) / (1 + s),   φ(u) = ln(1 + u) / u,
#    w - s = a^2 (z^2 - e^2) / (z^2 (w + s)),
# and both factors (z^2 - e^2) cancel analytically:
#    α_x - i α_y = 2 a^2 Q / (z (w + s)^2),
#    Q = 1 + (a^2 h - 1)(w + 2s) + 2F (w + s) - 2 (w + s) / (1 + s) - 2 (1 - w^2) χ(u) / (1 + s)^2,
# with χ(u) = (1 - φ(u)) / u. Used for a^2 < 2 (deflection) and away from a = 1 (Jacobian).
# Returns the deflection in units of (κs θs_p q).
@inline function α_xy_regular(x::Real, y::Real, q::Real, s::Number)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   F, h, _ = F_h_k(a)
   δ = e2 * a2 / z^2
   w = sqrt(1.0 - δ)
   u = a2 * (z^2 - e2) / (z^2 * (w + s) * (1.0 + s))

   Q = 1.0 + (a2 * h - 1.0) * (w + 2.0 * s) + 2.0 * F * (w + s) - 2.0 * (w + s) / (1.0 + s) - 2.0 * δ * χ_u(u) / (1.0 + s)^2
   J = a2 * Q / (z * (w + s)^2)

   return 2.0 * real(J), -2.0 * imag(J)
end

# Jacobian from the regularized form, with (∂ = ∂/∂z at fixed z̄)
#    ∂Q = (k/2) ∂(a^2) (w + 2s) + (a^2 h - 1)(∂w + 2 ∂s) + (h - F) ∂(a^2) / a^2 (w + s) + 2F (∂w + ∂s)
#         - 2 [∂w (1 + s) + ∂s (1 - w)] / (1 + s)^2 + 2 [2 w ∂w χ - (1 - w^2) χ' ∂u] / (1 + s)^2
#         + 4 (1 - w^2) χ ∂s / (1 + s)^3,
#    ∂s = -∂(a^2) / (2s),   ∂u = [∂w (1 + s) - ∂s (1 + w)] / (1 + s)^2,   ∂(a^2) = x - i y / q^2
# [using dF/d(a^2) = (h - F) / (2 a^2) and d(a^2 h)/d(a^2) = k / 2]. Because ∂s diverges at a = 1, 
# this form is not used within |1 - a^2| < min(0.05, q^6).
# Returns (ψxx, ψyy, ψxy) in units of κs.
@inline function ψ_ij_regular(x::Real, y::Real, q::Real, s::Number)
   e2 = (1.0 - q) * (1.0 + q)
   a2 = x^2 + y^2 / q^2
   a  = sqrt(a2)
   z  = complex(x, y)

   F, h, k = F_h_k(a)
   δ = e2 * a2 / z^2
   w = sqrt(1.0 - δ)
   u = a2 * (z^2 - e2) / (z^2 * (w + s) * (1.0 + s))
   χ, dχ = χ_dχ(u)

   A = a2 * h
   Q = 1.0 + (A - 1.0) * (w + 2.0 * s) + 2.0 * F * (w + s) - 2.0 * (w + s) / (1.0 + s) - 2.0 * δ * χ / (1.0 + s)^2
   N = 1.0 / (z * (w + s)^2)
   J = a2 * Q * N

   # Derivatives with respect to z (at fixed z̄)
   a2_z = complex(x, -y / q^2)
   w_z  = δ / (z * w) - δ / (2.0 * a2 * w) * a2_z
   s_z  = - a2_z / (2.0 * s)
   u_z  = (w_z * (1.0 + s) - s_z * (1.0 + w)) / (1.0 + s)^2
   Q_z  = 0.5 * k * a2_z * (w + 2.0 * s) + (A - 1.0) * (w_z + 2.0 * s_z) + (h - F) * (a2_z / a2) * (w + s) +
          2.0 * F * (w_z + s_z) - 2.0 * (w_z * (1.0 + s) + s_z * (1.0 - w)) / (1.0 + s)^2 +
          2.0 * (2.0 * w * w_z * χ - δ * dχ * u_z) / (1.0 + s)^2 + 4.0 * δ * χ * s_z / (1.0 + s)^3

   # (γ1 - i γ2) / (2 q)
   γ = N * (a2_z * Q + a2 * Q_z) - J * (1.0 / z + 2.0 * (w_z + s_z) / (w + s))

   return k + 2.0 * q * real(γ), k - 2.0 * q * real(γ), - 2.0 * q * imag(γ)
end


# Deflection: regularized form for a^2 < 2, i.e., 1 - a^2 > -1 (real s inside a = 1, imaginary s 
# outside), closed form beyond
@inline function α_xy(x::Real, y::Real, q::Real)
   σ = (1.0 - x) * (1.0 + x) - y^2 / q^2
   if σ > 0.0
      return α_xy_regular(x, y, q, sqrt(σ))
   elseif σ > -1.0
      return α_xy_regular(x, y, q, sqrt(complex(σ)))
   else
      return α_xy_closed(x, y, q)
   end
end

# Jacobian: regularized form for 1 - a^2 > σ0 (real s) and for -σ0 > 1 - a^2 > -1 (imaginary s), 
# closed form elsewhere. σ0 = min(0.05, q^6) keeps the closed form away from the foci, which lie at 
# 1 - a^2 = q^2.
@inline function ψ_ij(x::Real, y::Real, q::Real)
   σ  = (1.0 - x) * (1.0 + x) - y^2 / q^2
   σ0 = min(0.05, q^6)
   if σ > σ0
      return ψ_ij_regular(x, y, q, sqrt(σ))
   elseif - 1.0 < σ < - σ0
      return ψ_ij_regular(x, y, q, sqrt(complex(σ)))
   else
      return ψ_ij_closed(x, y, q)
   end
end


# Integrand for the potential, I = ∫_0^1 ξ α(ξ) / (u sqrt(1 - e^2 u)) du with α(ξ) = 2 ξ h(ξ) and 
# ξ^2 = u (x^2 + y^2 / (1 - e^2 u)), after the substitution u = t^4, which removes the logarithmic 
# singularity of the integrand at u = 0
function I_integrand(t::Real, x::Real, y::Real, q::Real)
   e2u = (1.0 - q) * (1.0 + q) * t^4
   ξ2u = x^2 + y^2 / (1.0 - e2u)
   ξ   = t^2 * sqrt(ξ2u)
   return 8.0 * t^3 * ξ2u * h_x(ξ) / sqrt(1.0 - e2u)
end

function I_integral(x::Real, y::Real, q::Real)
   I, _ = quadgk(t -> I_integrand(t, x, y, q), 0.0, 1.0; rtol = 1.0E-12)
   return I
end


# --------------------------------------------------------------------------------------------------
# Main functions
# --------------------------------------------------------------------------------------------------
"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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
         ψ[i, j] = ψ[i, j] + κs * 0.5 * q * I
      end
   end
   return nothing
end

"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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
   deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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
         ψx[i, j] = ψx[i, j] + ψx_r * cos_pa - ψy_r * sin_pa
         ψy[i, j] = ψy[i, j] + ψx_r * sin_pa + ψy_r * cos_pa
      end
   end
   return nothing
end

"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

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
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
   # Get axis-ratio
   q = (1.0 - ϵ) / (1.0 + ϵ)
   θs_p = θs / sqrt(q)

   # Get normalization constant κs
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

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
         ψxx[i, j] = ψxx[i, j] + ψxx_r * cos_pa^2 - ψxy_r * sin_2pa + ψyy_r * sin_pa^2
         ψyy[i, j] = ψyy[i, j] + ψxx_r * sin_pa^2 + ψxy_r * sin_2pa + ψyy_r * cos_pa^2
         ψxy[i, j] = ψxy[i, j] + 0.5 * sin_2pa * (ψxx_r - ψyy_r) + cos_2pa * ψxy_r
      end
   end
   return nothing
end

end

# module eHernquistMDLens


# # --------------------------------------------------------------------------------------------------
# # Julia inbuilt functions to import
# # --------------------------------------------------------------------------------------------------
# using QuadGK

# # --------------------------------------------------------------------------------------------------
# # LensFactory modules to use
# # --------------------------------------------------------------------------------------------------
# using ..Constants


# # --------------------------------------------------------------------------------------------------
# # Functions to export
# # --------------------------------------------------------------------------------------------------
# export potential! 
# export deflection!
# export jacobian!


# # --------------------------------------------------------------------------------------------------
# # Helper functions
# # --------------------------------------------------------------------------------------------------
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
#    return 2.0 * x * (1.0 - F_x(x)) / (x^2 - 1.0)
# end

# @inline function κ_r(x::Real)
#    return (-3.0 + (2.0 + x^2) * F_x(x)) / (x^2 - 1.0)^2
# end

# @inline function κ_dr(x::Real)
#    return (1.0 / x / (x^2 - 1.0)^3) * (2.0 + 13.0 * x^2 - 3.0 * x^2 * (x^2 + 4.0) * F_x(x))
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
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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
#          ψ[i, j] = ψ[i, j] + κs * 0.5 * q * I
#       end
#    end
#    return nothing
# end

# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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

#    # Calculate integrals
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
#    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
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
#          ψx[i, j] = ψx[i, j] + ψx_r * cos_pa - ψy_r * sin_pa
#          ψy[i, j] = ψy[i, j] + ψx_r * sin_pa + ψy_r * cos_pa
#       end
#    end
#    return nothing
# end

# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:Real, S<:Real, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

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
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T, ϵ::T, pa::T) where {U<:ROA, S<:ROA, T<:Real}
#    # Get axis-ratio
#    q = (1.0 - ϵ) / (1.0 + ϵ)
#    θs_p = θs / sqrt(q)

#    # Get normalization constant κs
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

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
#          x = dx_r / θs_p
#          y = dy_r / θs_p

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
#          ψxx[i, j] = ψxx[i, j] + ψxx_r * cos_pa^2 - ψxy_r * sin_2pa + ψyy_r * sin_pa^2
#          ψyy[i, j] = ψyy[i, j] + ψxx_r * sin_pa^2 + ψxy_r * sin_2pa + ψyy_r * cos_pa^2
#          ψxy[i, j] = ψxy[i, j] + 0.5 * sin_2pa * (ψxx_r - ψyy_r) + cos_2pa * ψxy_r
#       end
#    end
#    return nothing
# end

# end