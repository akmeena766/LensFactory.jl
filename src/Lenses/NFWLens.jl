module NFWLens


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


# g(x) = F + ln(x/2) only (same expressions as in F_h_g; used by the deflection)
@inline function g_x(x::Real)
   y = (x - 1.0) * (x + 1.0)
   if abs(y) < 0.05
      F = 0.0
      t = 1.0
      for k in 0:13
         F = F + t / (2.0 * k + 1.0)
         t = - t * y
      end
      return F + log(0.5 * x)
   elseif x < 1.0
      s = sqrt(-y)
      w = x^2 / (2.0 * (1.0 + s))
      return (log1p(-w) + 2.0 * w * log(2.0 / x)) / s
   else
      s = sqrt(y)
      return atan(s) / s + log(0.5 * x)
   end
end


@inline function p_x(x::Real)
   if x < 1.0
      s = sqrt((1.0 - x) * (1.0 + x))
      w = x^2 / (2.0 * (1.0 + s))
      return log1p(-w) * log(w)
   else
      s = sqrt((x - 1.0) * (x + 1.0))
      return log(0.5 * x)^2 + atan(s)^2
   end
end


# --------------------------------------------------------------------------------------------------
# Main functions
# --------------------------------------------------------------------------------------------------
"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs^2 * 0.5

   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Potential vanishes at the center
   if dr == 0.0
      return ψ
   end

   ψ_up = ψ + κs * p_x(dr)
   return ψ_up
end

"""
    potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs^2 * 0.5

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

         ψ[i, j] = ψ[i, j] + κs * p_x(dr)
      end
   end
end


"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs

   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Deflection vanishes at the center
   if dr == 0.0
      return ψx, ψy
   end

   g = g_x(dr)
   α_r = g / dr

   ψx_up = ψx + κs * α_r * dx / dr
   ψy_up = ψy + κs * α_r * dy / dr
   return ψx_up, ψy_up
end

"""
    deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = 4.0 * k_s
   κs = κs * θs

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

         g = g_x(dr)
         α_r = g / dr

         ψx[i, j] = ψx[i, j] + κs * α_r * dx / dr
         ψy[i, j] = ψy[i, j] + κs * α_r * dy / dr
      end
   end
end


"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T) where {U<:Real, S<:Real, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T) where {U<:Real, S<:Real, T<:Real}
   κs = 4.0 * k_s
   
   dx = (θx - θxc) / θs
   dy = (θy - θyc) / θs
   dr = sqrt(dx^2 + dy^2)

   # Convergence diverges at the center
   if dr == 0.0
      return ψxx + Inf, ψyy + Inf, ψxy
   end

   _, h, g = F_h_g(dr)
   α_r = κs * g / dr
   κ_r = κs * 0.5 * h

   ψxx_up = ψxx + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
   ψyy_up = ψyy + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
   ψxy_up = ψxy + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
   return ψxx_up, ψyy_up, ψxy_up
end

"""
    jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
"""
function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
   κs = 4.0 * k_s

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

         _, h, g = F_h_g(dr)
         α_r = κs * g / dr
         κ_r = κs * 0.5 * h

         ψxx[i, j] = ψxx[i, j] + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
         ψyy[i, j] = ψyy[i, j] + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
         ψxy[i, j] = ψxy[i, j] + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
      end
   end
end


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
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
#    κs = 4.0 * k_s
#    κs = κs * θs^2 * 0.5

#    dx = (θx - θxc) / θs
#    dy = (θy - θyc) / θs
#    dr = sqrt(dx^2 + dy^2)

#    ψ_up = ψ + κs * ((dr^2 - 1.0) * F_x(dr)^2 + log(0.5 * dr)^2)
#    return ψ_up
# end

# """
#     potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function potential!(ψ::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = 4.0 * k_s
#    κs = κs * θs^2 * 0.5

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs
#          dy = (θy[i, j] - θyc) / θs
#          dr = sqrt(dx^2 + dy^2)
#          ψ[i, j] = ψ[i, j] + κs * ((dr^2 - 1.0) * F_x(dr)^2 + log(0.5 * dr)^2)
#       end
#    end
# end


# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:Real, S<:Real, T<:Real}
#    κs = 4.0 * k_s
#    κs = κs * θs

#    dx = (θx - θxc) / θs
#    dy = (θy - θyc) / θs
#    dr = sqrt(dx^2 + dy^2)

#    α_r = (F_x(dr) + log(0.5 * dr)) / dr

#    ψx_up = ψx + κs * α_r * dx / dr
#    ψy_up = ψy + κs * α_r * dy / dr
#    return ψx_up, ψy_up
# end

# """
#     deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function deflection!(ψx::U, ψy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = 4.0 * k_s
#    κs = κs * θs

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs
#          dy = (θy[i, j] - θyc) / θs
#          dr = sqrt(dx^2 + dy^2)
         
#          α_r = (F_x(dr) + log(0.5 * dr)) / dr

#          ψx[i, j] = ψx[i, j] + κs * α_r * dx / dr
#          ψy[i, j] = ψy[i, j] + κs * α_r * dy / dr
#       end
#    end
# end


# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T) where {U<:Real, S<:Real, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s:: T, θs::T) where {U<:Real, S<:Real, T<:Real}
#    κs = 4.0 * k_s
   
#    dx = (θx - θxc) / θs
#    dy = (θy - θyc) / θs
#    dr = sqrt(dx^2 + dy^2)

#    α_r = κs * (F_x(dr) + log(0.5 * dr)) / dr
#    κ_r = κs * 0.5 * (1.0 - F_x(dr)) / (dr^2 - 1.0)

#    ψxx_up = ψxx + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
#    ψyy_up = ψyy + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
#    ψxy_up = ψxy + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
#    return ψxx_up, ψyy_up, ψxy_up
# end

# """
#     jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
# """
# function jacobian!(ψxx::U, ψyy::U, ψxy::U, θx::S, θy::S, D_d::T, θxc::T, θyc::T, k_s::T, θs::T) where {U<:ROA, S<:ROA, T<:Real}
#    κs = 4.0 * k_s

#    ax1, ax2 = axes(θx, 1), axes(θx, 2)
#    @inbounds for j in ax2
#       @inbounds for i in ax1
#          dx = (θx[i, j] - θxc) / θs
#          dy = (θy[i, j] - θyc) / θs
#          dr = sqrt(dx^2 + dy^2)

#          α_r = κs * (F_x(dr) + log(0.5 * dr)) / dr
#          κ_r = κs * 0.5 * (1.0 - F_x(dr)) / (dr^2 - 1.0)

#          ψxx[i, j] = ψxx[i, j] + 2.0 * κ_r * dx^2 / dr^2 - α_r * (dx^2 - dy^2) / dr^3
#          ψyy[i, j] = ψyy[i, j] + 2.0 * κ_r * dy^2 / dr^2 + α_r * (dx^2 - dy^2) / dr^3
#          ψxy[i, j] = ψxy[i, j] + 2.0 * (κ_r - α_r / dr) * dx * dy / dr^2
#       end
#    end
# end

end