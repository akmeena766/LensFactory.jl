module tNFWLens


# --------------------------------------------------------------------------------------------------
# Julia inbuilt functions to import
# --------------------------------------------------------------------------------------------------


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
# Radial functions of the NFW profile for x = r / r_s (as in NFWLens.jl):
#    F(x) = acosh(1/x) / sqrt(1 - x^2)   for x < 1,   acos(1/x) / sqrt(x^2 - 1)   for x > 1
#    h(x) = (1 - F) / (x^2 - 1),   g(x) = F + ln(x/2)
# For x < 1 they are written with s = sqrt(1 - x^2) and w = x^2 / (2 (1 + s)), so that the large
# terms of F + ln(x/2) cancel analytically near the center; around x = 1, where the closed forms
# become 0/0, their Taylor expansions in y = x^2 - 1 are used:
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
      l = log(2.0 / x)
      g = (log1p(-w) + 2.0 * w * l) / s
      F = g + l
      return F, (F - 1.0) / (-y), g
   else
      s = sqrt(y)
      F = atan(s) / s
      return F, (1.0 - F) / y, F + log(0.5 * x)
   end
end


# The truncated NFW profile of Baltz, Marshall & Oguri (2009, JCAP 01, 015) with n = 2,
#    ρ(r) = ρs / [x (1 + x)^2] * [τ^2 / (τ^2 + x^2)]^2,   x = r / r_s,   τ = r_t / r_s,
# in terms of F(x), S = sqrt(τ^2 + x^2) and L(x) = ln[x / (S + τ)].
#
# Close to the center, the closed forms of the projected mass and of the potential are sums of
# terms of order ln(x) and 1 that cancel down to order x^2 ln(x). There we substitute
#    F = g - ln(x/2)   and   L = ln(x / (2τ)) - ℓ,   ℓ = ln[(S + τ) / (2τ)] = log1p(x^2 / (2τ (S + τ))),
# where g and ℓ are of order x^2 ln(x) and x^2, and cancel the large terms analytically. The
# rearranged ("inner") forms are used for x < min(3, 3τ), the original ones outside.


# Projected mass within x, M_2D(x) / (4π ρs r_s^3); the deflection is α(x) = 4 k_s θs m(x) / x
@inline function m_x(x::Real, τ::Real, F::Real, g::Real)
   t2 = τ^2
   t4 = t2^2
   x2 = x^2
   S  = sqrt(t2 + x2)
   b  = 3.0 * t4 - 6.0 * t2 - 1.0

   if x < min(3.0, 3.0 * τ)
      c  = (2.0 * t4 * (t2 - 3.0) + x2 * b) / (t2 * τ * S)
      dc = b / (t2 * τ * S) - 2.0 * (t2 - 3.0) / (S * (S + τ))
      ℓ  = log1p(x2 / (2.0 * τ * (S + τ)))
      B  = 2.0 * (t2 - 3.0 + 4.0 * x2) * g - c * ℓ +
           x2 * (dc * log(x / (2.0 * τ)) - 8.0 * log(0.5 * x) + pi * ((3.0 * t2 - 1.0) / (τ * S * (S + τ)) - 4.0 / S))
   else
      L  = log(x / (S + τ))
      B  = 2.0 * (t2 - 3.0 + 4.0 * x2) * F + (pi * (3.0 * t2 - 1.0) + 2.0 * τ * (t2 - 3.0) * log(τ)) / τ +
           (- t2 * τ * pi * (4.0 * x2 + 3.0 * t2 - 1.0) + (t2 * (1.0 - t4) + (t2 + x2) * b) * L) / (t2 * τ * S)
   end
   return 0.5 * t4 / (t2 + 1.0)^3 * B
end


# Surface density Σ(x) / (4 ρs r_s); the convergence is κ(x) = 4 k_s k(x)
@inline function k_x(x::Real, τ::Real, F::Real, h::Real)
   t2 = τ^2
   t4 = t2^2
   S2 = t2 + x^2
   S  = sqrt(S2)
   L  = log(x / (S + τ))
   B  = 2.0 * (t2 + 1.0) * h + 8.0 * F + (t4 - 1.0) / (t2 * S2) - pi * (4.0 * S2 + t2 + 1.0) / (S2 * S) +
        (t2 * (t4 - 1.0) + S2 * (3.0 * t4 - 6.0 * t2 - 1.0)) * L / (t2 * τ * S2 * S)
   return 0.25 * t4 / (t2 + 1.0)^3 * B
end


# Lens potential, p(x) = ∫_0^x m(x') / x' dx' (so that p(0) = 0); the potential is ψ(x) = 4 k_s θs^2 p(x)
@inline function p_x(x::Real, τ::Real, F::Real, g::Real)
   t2 = τ^2
   t4 = t2^2
   x2 = x^2
   S  = sqrt(t2 + x2)
   a  = t2 - 3.0
   b  = 3.0 * t4 - 6.0 * t2 - 1.0

   if x < min(3.0, 3.0 * τ)
      λ = log(0.5 * x)
      μ = log(x / (2.0 * τ))
      ℓ = log1p(x2 / (2.0 * τ * (S + τ)))
      B = t4 * a * x2 * λ^2 + x2 * (b * τ * μ / (S + τ) - 8.0 * t4 * λ - 4.0 * t4 * pi / (S + τ)) +
          t4 * (x - 1.0) * (x + 1.0) * g * (8.0 + a * (g - 2.0 * λ)) +
          ℓ * (t4 * a * (ℓ - 2.0 * μ) - b * τ * S + t2 * τ * pi * (3.0 * t2 - 1.0))
   else
      L   = log(x / (S + τ))
      l2  = log(2.0)
      l2τ = log(2.0 * τ)
      B = t2 * τ * pi * ((3.0 * t2 - 1.0) * log(τ + S) - 4.0 * τ * S) + b * τ * S * L + t4 * a * L^2 +
          8.0 * t4 * (x2 - 1.0) * F + t4 * a * (x2 - 1.0) * F^2 +
          t2 * (2.0 * t2 * a * log(τ) - 3.0 * t4 - 2.0 * t2 + 1.0) * log(x) +
          t2 * (t2 * (4.0 * τ * pi + a * l2^2 + 8.0 * l2) - l2τ * (1.0 + 6.0 * t2 - 3.0 * t4 + t2 * a * l2τ + τ * pi * (3.0 * t2 - 1.0)))
   end
   return 0.5 / (t2 + 1.0)^3 * B
end


# --------------------------------------------------------------------------------------------------
# Main functions
# --------------------------------------------------------------------------------------------------
"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs^2
   τ = θt / θs

   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Potential vanishes at the center
   if dr == 0.0
      return ψ
   end

   F, _, g = F_h_g(dr)
   ψ_up = ψ + κs * p_x(dr, τ, F, g)
   return ψ_up
end

"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs^2
   τ = θt / θs

   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         dx = (θx[i, j] - θxc) / θs
         dy = (θy[i, j] - θyc) / θs
         dr = sqrt(dx^2 + dy^2)

         # Potential vanishes at the center
         if dr == 0.0
            continue
         end

         F, _, g = F_h_g(dr)
         ψ[i, j] = ψ[i, j] + κs * p_x(dr, τ, F, g)
      end
   end
   return nothing
end


"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs
   τ = θt / θs

   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Deflection vanishes at the center
   if dr == 0.0
      return ψx, ψy
   end

   F, _, g = F_h_g(dr)
   α_r = m_x(dr, τ, F, g) / dr

   ψx_up = ψx + κs * α_r * dx / dr
   ψy_up = ψy + κs * α_r * dy / dr
   return ψx_up, ψy_up
end

"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs
   τ = θt / θs

   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         dx = (θx[i, j] - θxc) / θs
         dy = (θy[i, j] - θyc) / θs
         dr = sqrt(dx^2 + dy^2)

         # Deflection vanishes at the center
         if dr == 0.0
            continue
         end

         F, _, g = F_h_g(dr)
         α_r = m_x(dr, τ, F, g) / dr

         ψx[i, j] = ψx[i, j] + κs * α_r * dx / dr
         ψy[i, j] = ψy[i, j] + κs * α_r * dy / dr
      end
   end
   return nothing
end


"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
   κs = 4.0 * k_s
   τ = θt / θs

   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Convergence diverges at the center
   if dr == 0.0
      return ψxx + Inf, ψyy + Inf, ψxy
   end

   F, h, g = F_h_g(dr)
   α_r = κs * m_x(dr, τ, F, g) / dr
   κ_r = κs * k_x(dr, τ, F, h)

   ψxx_up = ψxx + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
   ψyy_up = ψyy + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
   ψxy_up = ψxy + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
   return ψxx_up, ψyy_up, ψxy_up
end

"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = 4.0 * k_s
   τ = θt / θs

   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         dx = (θx[i, j] - θxc) / θs
         dy = (θy[i, j] - θyc) / θs
         dr = sqrt(dx^2 + dy^2)

         # Convergence diverges at the center
         if dr == 0.0
            ψxx[i, j] = ψxx[i, j] + Inf
            ψyy[i, j] = ψyy[i, j] + Inf
            continue
         end

         F, h, g = F_h_g(dr)
         α_r = κs * m_x(dr, τ, F, g) / dr
         κ_r = κs * k_x(dr, τ, F, h)

         ψxx[i, j] = ψxx[i, j] + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
         ψyy[i, j] = ψyy[i, j] + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
         ψxy[i, j] = ψxy[i, j] + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
      end
   end
   return nothing
end

end

# module tNFWLens


# # --------------------------------------------------------------------------------------------------
# # Julia inbuilt functions to import
# # --------------------------------------------------------------------------------------------------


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
# # Helper in-line functions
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

# @inline function L_x(x::Real, τ::Real)
#    return log(x / (sqrt(τ^2 + x^2) + τ))
# end


# # --------------------------------------------------------------------------------------------------
# # Main functions
# # --------------------------------------------------------------------------------------------------
# """
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
#    κs = 4.0 * k_s
#    τ = θt / θs

#    t2 = τ * τ
#    t4 = t2 * t2
#    term0 = 0.5 / (t2 + 1.0)^3

#    dx = (θx - θxc) / θs
#    dy = (θy - θyc) / θs
#    dr = sqrt(dx^2 + dy^2)
#    dr2 = dx^2 + dy^2
   
#    term1 = τ^3 * pi * ((3.0 * t2 - 1.0) * log(τ + sqrt(t2 + dr2)) - 4.0 * τ * sqrt(t2 + dr2))
#    term2 = (3.0 * t4 - 6.0 * t2 - 1.0) * τ * sqrt(t2 + dr2) * L_x(dr, τ) + t4 * (t2 - 3.0) * L_x(dr, τ)^2
#    term3 = 8.0 * t4 * (dr2 - 1.0) * F_x(dr) + t4 * (t2 - 3.0) * (dr2 - 1.0) * F_x(dr)^2
#    term4 = t2 * (2.0 * t2 * (t2 - 3.0) * log(τ) - 3.0 * t4 - 2.0 * t2 + 1.0) * log(dr)
#    term5 = t2 * (t2 * (4.0 * τ * pi + (t2 - 3.0) * log(2)^2 + 8.0 * log(2)) 
#          - log(2.0 * τ) * (1.0 + 6.0 * t2 - 3.0 * t4 + t2 * (t2 - 3.0) * log(2.0 * τ) + τ * pi * (3.0 * t2 - 1.0)))
#    ψ_up = ψ + κs * θs^2 * term0 * (term1 + term2 + term3 + term4 + term5)
#    return ψ_up
# end

# """
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = 4.0 * k_s
#    τ = θt / θs

#    t2 = τ * τ
#    t4 = t2 * t2
#    term0 = 0.5 / (t2 + 1.0)^3

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs
#          dy = (θy[i, j] - θyc) / θs
#          dr = sqrt(dx^2 + dy^2)
#          dr2 = dx^2 + dy^2
         
#          term1 = τ^3 * pi * ((3.0 * t2 - 1.0) * log(τ + sqrt(t2 + dr2)) - 4.0 * τ * sqrt(t2 + dr2))
#          term2 = (3.0 * t4 - 6.0 * t2 - 1.0) * τ * sqrt(t2 + dr2) * L_x(dr, τ) + t4 * (t2 - 3.0) * L_x(dr, τ)^2
#          term3 = 8.0 * t4 * (dr2 - 1.0) * F_x(dr) + t4 * (t2 - 3.0) * (dr2 - 1.0) * F_x(dr)^2
#          term4 = t2 * (2.0 * t2 * (t2 - 3.0) * log(τ) - 3.0 * t4 - 2.0 * t2 + 1.0) * log(dr)
#          term5 = t2 * (t2 * (4.0 * τ * pi + (t2 - 3.0) * log(2)^2 + 8.0 * log(2)) 
#                - log(2.0 * τ) * (1.0 + 6.0 * t2 - 3.0 * t4 + t2 * (t2 - 3.0) * log(2.0 * τ) + τ * pi * (3.0 * t2 - 1.0)))

#          ψ[i, j] = ψ[i, j] + κs * θs^2 * term0 * (term1 + term2 + term3 + term4 + term5)
#       end
#    end
# end


# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
#    κs = 4.0 * k_s
#    τ = θt / θs
   
#    t2 = τ * τ
#    t4 = t2 * t2
#    term0 = 0.5 * t4 / (t2 + 1.0)^3

#    dx = (θx - θxc) / θs
#    dy = (θy - θyc) / θs
#    dr = sqrt(dx^2 + dy^2)
#    dr2 = dx^2 + dy^2

#    term1 = 2.0 * F_x(dr) * (t2 + 1.0 + 4.0 * (dr2 - 1.0))   
#    term2 = (pi * (3.0 * t2 - 1.0) + 2.0 * τ * (t2 - 3.0) * log(τ)) / τ
#    term3 = - t2 * τ * pi * (4.0 * (t2 + dr2) - t2 - 1.0) + (t2 * (1.0 - t4) + (t2 + dr2) * (3.0 * t4 - 6.0 * t2 - 1.0)) * L_x(dr, τ)
#    α_r = term0 * (term1 + term2 + term3 / t2 / τ / sqrt(t2 + dr2)) / dr

#    ψx_up = ψx + κs * θs * α_r * dx / dr
#    ψy_up = ψy + κs * θs * α_r * dy / dr
#    return ψx_up, ψy_up
# end

# """
#      deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function  deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = 4.0 * k_s
#    τ = θt / θs
   
#    t2 = τ * τ
#    t4 = t2 * t2
#    term0 = 0.5 * t4 / (t2 + 1.0)^3

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs
#          dy = (θy[i, j] - θyc) / θs
#          dr = sqrt(dx^2 + dy^2)
#          dr2 = dx^2 + dy^2

#          term1 = 2.0 * F_x(dr) * (t2 + 1.0 + 4.0 * (dr2 - 1.0))   
#          term2 = (pi * (3.0 * t2 - 1.0) + 2.0 * τ * (t2 - 3.0) * log(τ)) / τ
#          term3 = - t2 * τ * pi * (4.0 * (t2 + dr2) - t2 - 1.0) + (t2 * (1.0 - t4) + (t2 + dr2) * (3.0 * t4 - 6.0 * t2 - 1.0)) * L_x(dr, τ)
#          α_r = term0 * (term1 + term2 + term3 / t2 / τ / sqrt(t2 + dr2)) / dr
         
#          ψx[i, j] = ψx[i, j] + κs * θs * α_r * dx / dr
#          ψy[i, j] = ψy[i, j] + κs * θs * α_r * dy / dr
#       end
#    end
# end


# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T, θt::T) where {U<:Real, S<:Real, T<:Real}
#    κs = 4.0 * k_s
#    τ = θt / θs
   
#    t2 = τ * τ
#    t4 = t2 * t2
#    term0_α = 0.50 * t4 / (t2 + 1.0)^3
#    term0_κ = 0.25 * t4 / (t2 + 1.0)^3

#    dx = (θx - θxc) / θs
#    dy = (θy - θyc) / θs
#    dr = sqrt(dx^2 + dy^2)
#    dr2 = dx^2 + dy^2

#    term1 = 2.0 * F_x(dr) * (t2 + 1.0 + 4.0 * (dr2 - 1.0))   
#    term2 = (pi * (3.0 * t2 - 1.0) + 2.0 * τ * (t2 - 3.0) * log(τ)) / τ
#    term3 = - t2 * τ * pi * (4.0 * (t2 + dr2) - t2 - 1.0) + (t2 * (1.0 - t4) + (t2 + dr2) * (3.0 * t4 - 6.0 * t2 - 1.0)) * L_x(dr, τ)
#    α_r = κs * term0_α * (term1 + term2 + term3 / (t2 * τ * sqrt(t2 + dr2))) / dr

#    term1 = 2.0 * (t2 + 1.0) * (1.0 - F_x(dr)) / (dr2 - 1.0) + 8.0 * F_x(dr)
#    term2 = (t4 - 1.0) / t2 / (t2 + dr2) - pi * (4.0 * (t2 + dr2) + t2 + 1.0) / (t2 + dr2)^(3/2)
#    term3 = (t2 * (t4 - 1.0) + (t2 + dr2) * (3.0 * t4 - 6.0 * t2 - 1.0)) * L_x(dr, τ) / (t2 * τ * (t2 + dr2)^(3/2))
#    κ_r = κs * term0_κ * (term1 + term2 + term3)

#    ψxx_up = ψxx + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
#    ψyy_up = ψyy + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
#    ψxy_up = ψxy + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
#    return ψxx_up, ψyy_up, ψxy_up
# end

# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T, θt::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = 4.0 * k_s
#    τ = θt / θs
   
#    t2 = τ * τ
#    t4 = t2 * t2
#    term0_α = 0.50 * t4 / (t2 + 1.0)^3
#    term0_κ = 0.25 * t4 / (t2 + 1.0)^3

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs
#          dy = (θy[i, j] - θyc) / θs
#          dr = sqrt(dx^2 + dy^2)
#          dr2 = dx^2 + dy^2

#          term1 = 2.0 * F_x(dr) * (t2 + 1.0 + 4.0 * (dr2 - 1.0))   
#          term2 = (pi * (3.0 * t2 - 1.0) + 2.0 * τ * (t2 - 3.0) * log(τ)) / τ
#          term3 = - t2 * τ * pi * (4.0 * (t2 + dr2) - t2 - 1.0) + (t2 * (1.0 - t4) + (t2 + dr2) * (3.0 * t4 - 6.0 * t2 - 1.0)) * L_x(dr, τ)
#          α_r = κs * term0_α * (term1 + term2 + term3 / (t2 * τ * sqrt(t2 + dr2))) / dr

#          term1 = 2.0 * (t2 + 1.0) * (1.0 - F_x(dr)) / (dr2 - 1.0) + 8.0 * F_x(dr)
#          term2 = (t4 - 1.0) / t2 / (t2 + dr2) - pi * (4.0 * (t2 + dr2) + t2 + 1.0) / (t2 + dr2)^(3/2)
#          term3 = (t2 * (t4 - 1.0) + (t2 + dr2) * (3.0 * t4 - 6.0 * t2 - 1.0)) * L_x(dr, τ) / (t2 * τ * (t2 + dr2)^(3/2))
#          κ_r = κs * term0_κ * (term1 + term2 + term3)

#          ψxx[i, j] = ψxx[i, j] + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
#          ψyy[i, j] = ψyy[i, j] + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
#          ψxy[i, j] = ψxy[i, j] + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
#       end
#    end
# end

# end