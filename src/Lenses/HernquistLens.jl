module HernquistLens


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
# Radial functions of the Hernquist profile for x = r / r_s. They are exact closed forms; around 
# x = 1, where the closed forms become 0/0, their Taylor expansions in y = x^2 - 1 are used.
#
# F(x) = acosh(1/x) / sqrt(1 - x^2)   for x < 1
#      = acos(1/x)  / sqrt(x^2 - 1)   for x > 1     [F = Σ (-y)^m / (2m + 1) around x = 1]
@inline function F_x(x::Real)
   y = (x - 1.0) * (x + 1.0)
   if abs(y) < 0.2
      F = 0.0
      t = 1.0
      for m in 0:23
         F = F + t / (2.0 * m + 1.0)
         t = - t * y
      end
      return F
   elseif x < 1.0
      s = sqrt(-y)
      return log((1.0 + s) / x) / s
   else
      s = sqrt(y)
      return atan(s) / s
   end
end


# h(x) = (1 - F) / (x^2 - 1)   -->   α(x) = 2 κs θs x h(x)     [h = Σ (-y)^m / (2m + 3)]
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
   else
      return (1.0 - F_x(x)) / y
   end
end


# h(x) and k(x) = (F - 3h) / (x^2 - 1) = ((2 + x^2) F - 3) / (x^2 - 1)^2   -->   κ(x) = κs k(x)
# [k = Σ 4 (m + 1) (-y)^m / ((2m + 3)(2m + 5))]
@inline function h_k(x::Real)
   y = (x - 1.0) * (x + 1.0)
   if abs(y) < 0.2
      h = 0.0
      k = 0.0
      t = 1.0
      for m in 0:23
         h = h + t / (2.0 * m + 3.0)
         k = k + t * 4.0 * (m + 1.0) / ((2.0 * m + 3.0) * (2.0 * m + 5.0))
         t = - t * y
      end
      return h, k
   else
      F = F_x(x)
      h = (1.0 - F) / y
      return h, (F - 3.0 * h) / y
   end
end


# g(x) = F + ln(x/2)   -->   ψ(x) = 2 κs θs^2 g(x)
# [for x < 1 written with s = sqrt(1 - x^2) and w = x^2 / (2 (1 + s)), using acosh(1/x) = ln((1 + s)/x),
#  so that the large terms of F and ln(x/2) cancel analytically (and not numerically) near the center]
@inline function g_x(x::Real)
   y = (x - 1.0) * (x + 1.0)
   if y <= -0.2
      s = sqrt(-y)
      w = x^2 / (2.0 * (1.0 + s))
      return (log1p(-w) + 2.0 * w * log(2.0 / x)) / s
   else
      return F_x(x) + log(0.5 * x)
   end
end


# --------------------------------------------------------------------------------------------------
# Main functions
# --------------------------------------------------------------------------------------------------
"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Potential vanishes at the center
   if dr == 0.0
      return ψ
   end

   ψ_up = ψ + κs * θs^2 * 2.0 * g_x(dr)
   return ψ_up
end

"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
Calculate potential at given coordinates for Hernquist lens and update the potential values in-place.

# Arguments
- `ψ`   : Potential at given coordinates
- `θx`  : x-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
- `θy`  : y-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
- `D_d` : Angular diameter distance to the lens (in ``\\rm \\mathbf{meters}``).
- `θxc` : x-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
- `θyc` : y-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
- `mass`: Mass of the lens (in ``\\rm \\mathbf{M_\\odot}``).
- `θs`  : Scale radius i.e., standard deviation of the Gaussian (in ``\\rm \\mathbf{arcseconds}``).
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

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

         ψ[i, j] = ψ[i, j] + κs * θs^2 * 2.0 * g_x(dr)
      end
   end
end


"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Deflection vanishes at the center
   if dr == 0.0
      return ψx, ψy
   end

   α_r = 2.0 * dr * h_x(dr)

   ψx_up = ψx + κs * θs * α_r * dx / dr
   ψy_up = ψy + κs * θs * α_r * dy / dr
   return ψx_up, ψy_up
end

"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
Calculate deflection at given coordinates for Hernquist lens and update the deflection values in-place.

# Arguments
- `ψx`  : x-component of deflection at given coordinates
- `ψy`  : y-component of deflection at given coordinates
- `θx`  : x-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
- `θy`  : y-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
- `D_d` : Angular diameter distance to the lens (in ``\\rm \\mathbf{meters}``).
- `θxc` : x-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
- `θyc` : y-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
- `mass`: Mass of the lens (in ``\\rm \\mathbf{M_\\odot}``).
- `θs`  : Scale radius i.e., standard deviation of the Gaussian (in ``\\rm \\mathbf{arcseconds}``).
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
   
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

         α_r = 2.0 * dr * h_x(dr)
         
         ψx[i, j] = ψx[i, j] + κs * θs * α_r * dx / dr
         ψy[i, j] = ψy[i, j] + κs * θs * α_r * dy / dr
      end
   end
end


"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
   
   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Convergence diverges at the center
   if dr == 0.0
      return ψxx + Inf, ψyy + Inf, ψxy
   end

   h, k = h_k(dr)
   α_r = κs * 2.0 * dr * h
   κ_r = κs * k

   ψxx_up = ψxx + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
   ψyy_up = ψyy + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
   ψxy_up = ψxy + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2

   return ψxx_up, ψyy_up, ψxy_up
end

"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
Calculate Jacobian at given coordinates for Hernquist lens and update the Jacobian values in-place.

# Arguments
- `ψxx` : xx-component of Jacobian at given coordinates
- `ψyy` : yy-component of Jacobian at given coordinates
- `ψxy` : xy-component of Jacobian at given coordinates
- `θx`  : x-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
- `θy`  : y-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
- `D_d` : Angular diameter distance to the lens (in ``\\rm \\mathbf{meters}``).
- `θxc` : x-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
- `θyc` : y-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
- `mass`: Mass of the lens (in ``\\rm \\mathbf{M_\\odot}``).
- `θs`  : Scale radius i.e., standard deviation of the Gaussian (in ``\\rm \\mathbf{arcseconds}``).
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
   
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

         h, k = h_k(dr)
         α_r = κs * 2.0 * dr * h
         κ_r = κs * k

         ψxx[i, j] = ψxx[i, j] + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
         ψyy[i, j] = ψyy[i, j] + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
         ψxy[i, j] = ψxy[i, j] + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
      end
   end
end

end


# module HernquistLens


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


# # --------------------------------------------------------------------------------------------------
# # Main functions
# # --------------------------------------------------------------------------------------------------
# """
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

#    dx = (θx - θxc) / θs + eps()
#    dy = (θy - θyc) / θs + eps()
#    dr = sqrt(dx^2 + dy^2)

#    ψ_up = ψ + κs * θs^2 * (2.0 * F_x(dr) + log(0.25 * dr^2))
#    return ψ_up
# end

# """
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
# Calculate potential at given coordinates for Hernquist lens and update the potential values in-place.

# # Arguments
# - `ψ`   : Potential at given coordinates
# - `θx`  : x-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
# - `θy`  : y-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
# - `D_d` : Angular diameter distance to the lens (in ``\\rm \\mathbf{meters}``).
# - `θxc` : x-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
# - `θyc` : y-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
# - `mass`: Mass of the lens (in ``\\rm \\mathbf{M_\\odot}``).
# - `θs`  : Scale radius i.e., standard deviation of the Gaussian (in ``\\rm \\mathbf{arcseconds}``).
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs + eps()
#          dy = (θy[i, j] - θyc) / θs + eps()
#          dr = sqrt(dx^2 + dy^2)
#          ψ[i, j] = ψ[i, j] + κs * θs^2 * (2.0 * F_x(dr) + log(0.25 * dr^2))
#       end
#    end
# end


# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)

#    dx = (θx - θxc) / θs + eps()
#    dy = (θy - θyc) / θs + eps()
#    dr = sqrt(dx^2 + dy^2)

#    α_r = 2.0 * dr * (1.0 - F_x(dr)) / (dr^2 - 1.0)

#    ψx_up = ψx + κs * θs * α_r * dx / dr
#    ψy_up = ψy + κs * θs * α_r * dy / dr
#    return ψx_up, ψy_up
# end

# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
# Calculate deflection at given coordinates for Hernquist lens and update the deflection values in-place.

# # Arguments
# - `ψx`  : x-component of deflection at given coordinates
# - `ψy`  : y-component of deflection at given coordinates
# - `θx`  : x-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
# - `θy`  : y-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
# - `D_d` : Angular diameter distance to the lens (in ``\\rm \\mathbf{meters}``).
# - `θxc` : x-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
# - `θyc` : y-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
# - `mass`: Mass of the lens (in ``\\rm \\mathbf{M_\\odot}``).
# - `θs`  : Scale radius i.e., standard deviation of the Gaussian (in ``\\rm \\mathbf{arcseconds}``).
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
   
#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs + eps()
#          dy = (θy[i, j] - θyc) / θs + eps()
#          dr = sqrt(dx^2 + dy^2)

#          α_r = 2.0 * dr * (1.0 - F_x(dr)) / (dr^2 - 1.0)
         
#          ψx[i, j] = ψx[i, j] + κs * θs * α_r * dx / dr
#          ψy[i, j] = ψy[i, j] + κs * θs * α_r * dy / dr
#       end
#    end
# end


# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:Real, S<:Real, T<:Real}
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
   
#    dx = (θx - θxc) / θs + eps()
#    dy = (θy - θyc) / θs + eps()
#    dr = sqrt(dx^2 + dy^2)

#    α_r = κs * 2.0 * dr * (1.0 - F_x(dr)) / (dr^2 - 1.0)
#    κ_r = κs * (-3.0 + (2.0 + dr^2) * F_x(dr)) / (dr^2 - 1.0)^2

#    ψxx_up = ψxx + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
#    ψyy_up = ψyy + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
#    ψxy_up = ψxy + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2

#    return ψxx_up, ψyy_up, ψxy_up
# end

# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
# Calculate Jacobian at given coordinates for Hernquist lens and update the Jacobian values in-place.

# # Arguments
# - `ψxx` : xx-component of Jacobian at given coordinates
# - `ψyy` : yy-component of Jacobian at given coordinates
# - `ψxy` : xy-component of Jacobian at given coordinates
# - `θx`  : x-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
# - `θy`  : y-coordinate(s) (in ``\\rm \\mathbf{arcseconds}``).
# - `D_d` : Angular diameter distance to the lens (in ``\\rm \\mathbf{meters}``).
# - `θxc` : x-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
# - `θyc` : y-coordinate of the lens (in ``\\rm \\mathbf{arcseconds}``).
# - `mass`: Mass of the lens (in ``\\rm \\mathbf{M_\\odot}``).
# - `θs`  : Scale radius i.e., standard deviation of the Gaussian (in ``\\rm \\mathbf{arcseconds}``).
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, mass::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = (2.0 * CONST_G * mass * MASS_SUN / CONST_C^2) / (D_d * θs^2 * ANGLE_ARCSEC^2)
   
#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs + eps()
#          dy = (θy[i, j] - θyc) / θs + eps()
#          dr = sqrt(dx^2 + dy^2)

#          α_r = κs * 2.0 * dr * (1.0 - F_x(dr)) / (dr^2 - 1.0)
#          κ_r = κs * (-3.0 + (2.0 + dr^2) * F_x(dr)) / (dr^2 - 1.0)^2

#          ψxx[i, j] = ψxx[i, j] + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
#          ψyy[i, j] = ψyy[i, j] + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
#          ψxy[i, j] = ψxy[i, j] + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
#       end
#    end
# end

# end