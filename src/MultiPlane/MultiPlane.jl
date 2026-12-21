module MultiPlane

# --------------------------------------------------------------------------------------------------
# Julia inbuilt functions to import
# --------------------------------------------------------------------------------------------------


# --------------------------------------------------------------------------------------------------
# LensFactory modules to use
# --------------------------------------------------------------------------------------------------
using ..Constants
using ..Cosmology
using ..Lenses
using ..LFUtils

import ..Lenses: get_potential
import ..Lenses: get_deflection
import ..Lenses: get_jacobian
import ..Lenses: get_time_delay
import ..Lenses: get_magnification_image
import ..Lenses: get_magnification_source
import ..Lenses: get_image
import ..Lenses: get_critical_curve
import ..Lenses: get_caustic
import ..Lenses: plot_image_plane

# --------------------------------------------------------------------------------------------------
# Function to export
# --------------------------------------------------------------------------------------------------
export get_potential
export get_deflection
export get_jacobian
export get_time_delay
export get_magnification_image
export get_magnification_source
export get_image
export get_critical_curve
export get_caustic


# --------------------------------------------------------------------------------------------------
# Helper functions
# --------------------------------------------------------------------------------------------------
function _distances(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, z_s::Real)
   if !(isfinite(z_s) && z_s > 0)
      throw(ArgumentError("Source redshift must be positive and finite, got z_s = $z_s."))
   end

   # Get number of lens planes and lens redshifts
   n_p = lens.n_p
   z_d = lens.z_d

   # Planes strictly in front of the source (z_d is sorted). Planes at or behind the source
   # do not deflect it: their weight adis_is is zero, as in the likelihood.
   n_f = count(<(z_s), z_d)

   # Observer-plane and plane-plane distances (index 1 = observer, 2..n_p+1 = planes)
   z_p = [0; z_d]
   D_p = zeros(n_p+1, n_p+1)
   for i in 1:n_p+1
      for j in i+1:n_p+1
         D_p[i, j] = Cosmology.angular_diameter_distance(cosmology, z_p[i], z_p[j])
      end
   end

   # Observer-source and plane-source distances (only planes in front of the source)
   D_os = Cosmology.angular_diameter_distance(cosmology, 0.0, z_s)
   D_ps = zeros(n_p)
   for ni in 1:n_f
      D_ps[ni] = Cosmology.angular_diameter_distance(cosmology, z_d[ni], z_s)
   end

   # Distance ratio matrix and vector (adis_is is zero for planes behind the source)
   adis_ij = zeros(n_p, n_p)
   adis_is = zeros(n_p)
   for ni in 1:n_p
      for nj in 1:ni-1
         adis_ij[nj, ni] = D_p[nj+1, ni+1] / D_p[1, ni+1]
      end
      adis_is[ni] = D_ps[ni] / D_os
   end

   # Distance matrix truncated to the observer, the n_f planes in front, and the source.
   # The time-delay code infers the number of planes from its size.
   D_ij = zeros(n_f+2, n_f+2)
   D_ij[1:n_f+1, 1:n_f+1] = D_p[1:n_f+1, 1:n_f+1]
   D_ij[1, n_f+2] = D_os
   for ni in 1:n_f
      D_ij[ni+1, n_f+2] = D_ps[ni]
   end

   return D_ij, adis_ij, adis_is
end

function _get_potential(lens::Lenses.AbstractLens, θx::Real, θy::Real, adis_ij::Matrix{<:Real}, adis_is::Vector{<:Real})
   # Initialize zero potential value
   ψ = 0.0

   # Get the number of lens planes
   n_p = lens.n_p

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)

   # Loop over all coordinates
   for ni in 1:n_p
      # Position vector in 1-st plane
      θx_i = θx
      θy_i = θy

      # Get the position vector in i-th plane
      for nj in 1:ni-1
         θx_i = θx_i - adis_ij[nj, ni] * ψ_vec[1, nj]
         θy_i = θy_i - adis_ij[nj, ni] * ψ_vec[2, nj]            
      end   

      # Potential value at (θ_xi, θ_yi) in i-th plane
      ψ_i = Lenses.get_potential(lens._plane_[ni], θx_i, θy_i)

      # Deflection vector at (θx_i, θy_i) in i-th plane
      ψ_vec[1, ni], ψ_vec[2, ni] = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)
      
      # Update potential
      ψ = ψ + adis_is[ni] * ψ_i
   end
   return ψ
end

function _get_deflection(lens::Lenses.AbstractLens, θx::Real, θy::Real, adis_ij::Matrix{<:Real}, adis_is::Vector{<:Real})
   # Initialize zero-valued deflection components
   ψx = 0.0
   ψy = 0.0

   # Get the number of lens planes
   n_p = lens.n_p

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)
   
   for ni in 1:n_p
      # Position vector in 1-st plane
      θx_i = θx
      θy_i = θy

      # Get the position vector in i-th plane
      for nj in 1:ni-1
         θx_i = θx_i - adis_ij[nj, ni] * ψ_vec[1, nj]
         θy_i = θy_i - adis_ij[nj, ni] * ψ_vec[2, nj]
      end

      # Deflection vector at (θx_i, θy_i) in i-th plane
      ψ_vec[1, ni], ψ_vec[2, ni] = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)

      # Final deflection vector
      ψx = ψx + adis_is[ni] * ψ_vec[1, ni]
      ψy = ψy + adis_is[ni] * ψ_vec[2, ni]
   end
   return ψx, ψy
end


function _get_jacobian(lens::Lenses.AbstractLens, θx::Real, θy::Real, adis_ij::Matrix{<:Real}, adis_is::Vector{<:Real})
   # Initialize zero valued deformation tensor components
   ψrr = zeros(2, 2)

   # Get the number of lens planes
   n_p = lens.n_p

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)
   U_vec = zeros(2, 2, n_p)
   A_vec = zeros(2, 2, n_p)

   for ni in 1:n_p
      # Initialize A matrix in 1-st lens plane
      A_vec[:, :, ni] = [1.0 0.0; 0.0 1.0]

      # Position in the 1-st lens plane
      θx_i = θx
      θy_i = θy

      for nj in 1:ni-1
         θx_i = θx_i - adis_ij[nj, ni] * ψ_vec[1, nj]
         θy_i = θy_i - adis_ij[nj, ni] * ψ_vec[2, nj]
         A_vec[:, :, ni] .-= adis_ij[nj, ni] .* (U_vec[:, :, nj] * A_vec[:, :, nj])
      end

      # Deflection vector at (θ_xi, θ_yi) in i-th plane
      ψ_vec[1, ni], ψ_vec[2, ni] = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)

      # U-matrix for i-th lens plane
      (U_vec[1, 1, ni],), (U_vec[2, 2, ni],), (U_vec[1, 2, ni],) = Lenses.get_jacobian(lens._plane_[ni], θx_i, θy_i)
      U_vec[2, 1, ni] = U_vec[1, 2, ni]

      ψrr .+= adis_is[ni] .* (U_vec[:, :, ni] * A_vec[:, :, ni])
   end
   return ψrr[1, 1], ψrr[2, 2], ψrr[1, 2], ψrr[2, 1]
end

function _get_time_delay(lens::Lenses.AbstractLens, θx::Real, θy::Real, β::NTuple{2, Real}, adis_ij::Matrix{<:Real}, D_ij::Matrix{<:Real})
   # Initialize zero-valued time delay function
   ϕ = 0.0

   # Number of planes covered by the distance matrix (allows truncation at the source)
   n_p = size(D_ij, 1) - 2

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)

   # Get constant factor array
   constant_factor = zeros(n_p)
   for ni in 1:n_p
      constant_factor[ni] = ( (1.0 + lens.z_d[ni]) / CONST_C ) * (D_ij[1, ni+1] * D_ij[1, ni+2] / D_ij[ni+1, ni+2]) * ANGLE_ARCSEC^2
   end

   # Loop over all planes
   for ni in 1:n_p
      # Position vector in 1-st plane
      θx_i = θx
      θy_i = θy
      θx_j = θx
      θy_j = θy

      # Get the position vector in i-th plane
      for nj in 1:ni-1
         θx_i = θx_i - adis_ij[nj, ni]   * ψ_vec[1, nj]
         θy_i = θy_i - adis_ij[nj, ni]   * ψ_vec[2, nj]
         if ni < n_p
            θx_j = θx_j - adis_ij[nj, ni+1] * ψ_vec[1, nj]
            θy_j = θy_j - adis_ij[nj, ni+1] * ψ_vec[2, nj]
         end
      end   

      # Potential and deflection at (θ_xi, θ_yi) in i-th plane
      ψ = Lenses.get_potential(lens._plane_[ni], θx_i, θy_i)
      ψ_vec[1, ni], ψ_vec[2, ni] = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)

      # Get the position vector in i+1-th plane
      if ni < n_p
         θx_j = θx_j - adis_ij[ni, ni+1] * ψ_vec[1, ni]
         θy_j = θy_j - adis_ij[ni, ni+1] * ψ_vec[2, ni]
      else
         θx_j = β[1]
         θy_j = β[2]
      end

      # Time delay factor (without a reference point)
      ϕ = ϕ + constant_factor[ni] * (0.5 * ((θx_i-θx_j)^2 + (θy_i-θy_j)^2) - (D_ij[ni+1, ni+2] / D_ij[1, ni+2]) * ψ[1])
   end
   return ϕ
end


# --------------------------------------------------------------------------------------------------
# Main functions
# --------------------------------------------------------------------------------------------------
"""
    get_potential(cosmology::Cosmology.AbstractCosmology, 
                  lens::Lenses.AbstractLens, 
                  θx::T, θy::T, z_s::Real) where T <: Real
"""
function get_potential(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::Real, θy::Real, z_s::Real)
   # Get distance and distance ratios
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)
   return _get_potential(lens, θx, θy, adis_ij, adis_is)
end

"""
    get_potential(cosmology::Cosmology.AbstractCosmology, 
                  lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: ROA
Calculate potential at the given angular coordinate(s) for a given multi-plane lens system with 
cosmology and source redshift. The function is designed to handle both single coordinate and array 
of coordinates as input via multiple dispatch, depending on the type of `T (ROA or Real)`. 

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Union{Real, ROA}`: The x-coordinate(s) (in arcseconds).
- `θy::Union{Real, ROA}`: The y-coordinate(s) (in arcseconds).
- `z_s::Real`: The redshift of the source plane.

# Returns
- `ψ`: The potential at the given coordinates.
"""
function get_potential(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: ROA
   # Initialize zero-valued potential 2D array
   ψ = zero(θx)

   # Get the number of lens planes
   n_p = lens.n_p

   # Get distance and distance ratios
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)

   # Loop over all coordinates
   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         for ni in 1:n_p
            # Position vector in 1-st plane
            θx_i = θx[i, j]
            θy_i = θy[i, j]

            # Get the position vector in i-th plane
            for nj in 1:ni-1
               θx_i = θx_i - adis_ij[nj, ni] * ψ_vec[1, nj]
               θy_i = θy_i - adis_ij[nj, ni] * ψ_vec[2, nj]            
            end   

            # Potential value at (θ_xi, θ_yi) in i-th plane
            ψ_i = Lenses.get_potential(lens._plane_[ni], θx_i, θy_i)

            # Deflection vector at (θx_i, θy_i) in i-th plane
            ψ_vec[1, ni], ψ_vec[2, ni] = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)

            # Update potential
            ψ[i, j] = ψ[i, j] + adis_is[ni] * ψ_i
         end
      end
   end
   return ψ
end


"""
    get_deflection(cosmology::Cosmology.AbstractCosmology, 
                   lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Real
"""
function get_deflection(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::Real, θy::Real, z_s::Real)
   # Get distance and distance ratios
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)
   return _get_deflection(lens, θx, θy, adis_ij, adis_is)
end

"""
    get_deflection(cosmology::Cosmology.AbstractCosmology, 
                   lens::Lenses.AbstractLens, 
                   θx::T, θy::T, z_s::Real) where T <: ROA
Calculate deflection angle at the given angular coordinate(s) for a given multi-plane lens system 
with cosmology and source redshift. The function is designed to handle both single coordinate and 
array of coordinates as input via multiple dispatch, depending on the type of `T (ROA or Real)`.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Union{Real, ROA}`: The x-coordinate(s) (in arcseconds).
- `θy::Union{Real, ROA}`: The y-coordinate(s) (in arcseconds).
- `z_s::Real`: The redshift of the source plane.

# Returns
- `ψx`: The x-component of the deflection angle at the given coordinates.
- `ψy`: The y-component of the deflection angle at the given coordinates.
"""
function get_deflection(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: ROA
   # Initialize zero-valued deflection components
   ψx = zero(θx)
   ψy = zero(θx)

   # Get the number of lens planes
   n_p = lens.n_p

   # Get distance and distance ratios
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)

   # Loop over all coordinates
   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         for ni in 1:n_p
            # Position vector in 1-st plane
            θx_i = θx[i, j]
            θy_i = θy[i, j]
            
            # Get the position vector in i-th plane
            for nj in 1:ni-1
               θx_i = θx_i - adis_ij[nj, ni] * ψ_vec[1, nj]
               θy_i = θy_i - adis_ij[nj, ni] * ψ_vec[2, nj]
            end

            # Deflection vector at (θx_i, θy_i) in i-th plane
            ψ_vec[1, ni], ψ_vec[2, ni] = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)

            # Final deflection vector
            ψx[i, j] = ψx[i, j] + adis_is[ni] * ψ_vec[1, ni]
            ψy[i, j] = ψy[i, j] + adis_is[ni] * ψ_vec[2, ni]
         end
      end
   end
   return ψx, ψy
end


"""
    get_jacobian(cosmology::Cosmology.AbstractCosmology, 
                 lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Real
"""
function get_jacobian(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::Real, θy::Real, z_s::Real)
   # Get distance and distance ratios
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)
   return _get_jacobian(lens, θx, θy, adis_ij, adis_is)
end


"""
    get_jacobian(cosmology::Cosmology.AbstractCosmology, 
                 lens::Lenses.AbstractLens, 
                 θx::T, θy::T, z_s::Real) where T <: ROA
Calculate jacobian (i.e., deformation tensor) of the lens mapping at the given angular coordinate(s)
for a given multi-plane lens system with cosmology and source redshift. The function is designed to 
handle both single coordinate and array of coordinates as input via multiple dispatch, depending on 
the type of `T (ROA or Real)`.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Union{Real, ROA}`: The x-coordinate(s) (in arcseconds).
- `θy::Union{Real, ROA}`: The y-coordinate(s) (in arcseconds).
- `z_s::Real`: The redshift of the source plane.

# Returns
- `ψxx`: xx-component of the jacobian.
- `ψyy`: yy-component of the jacobian.
- `ψxy`: xy-component of the jacobian.
- `ψyx`: yx-component of the jacobian.
"""
function get_jacobian(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: ROA
   # Initialize zero valued deformation tensor components
   ψrr = zeros(size(θx,1), size(θx,2), 4)

   # Get the number of lens planes
   n_p = lens.n_p

   # Get distance and distance ratios
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)
   U_vec = zeros(2, 2, n_p)
   A_vec = zeros(2, 2, n_p)
   ψrr_tmp = zeros(2, 2)

   # Loop over all coordinates
   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         ψrr_tmp .= 0.0
         for ni in 1:n_p
            # Initialize A matrix in 1-st lens plane
            A_vec[:, :, ni] = [1.0 0.0; 0.0 1.0]
      
            # Position in the 1-st lens plane
            θx_i = θx[i, j]
            θy_i = θy[i, j]

            for nj in 1:ni-1
               θx_i = θx_i - adis_ij[nj, ni] * ψ_vec[1, nj]
               θy_i = θy_i - adis_ij[nj, ni] * ψ_vec[2, nj]
               A_vec[:, :, ni] .-= adis_ij[nj, ni] .* (U_vec[:, :, nj] * A_vec[:, :, nj])
            end

            # Deflection vector at (θ_xi, θ_yi) in i-th plane
            (ψ_vec[1, ni],), (ψ_vec[2, ni],) = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)

            # U-matrix for i-th lens plane
            (U_vec[1, 1, ni],), (U_vec[2, 2, ni],), (U_vec[1, 2, ni],) = Lenses.get_jacobian(lens._plane_[ni], θx_i, θy_i)
            U_vec[2, 1, ni] = U_vec[1, 2, ni]

            ψrr_tmp .+= adis_is[ni] .* (U_vec[:, :, ni] * A_vec[:, :, ni])
         end
         ψrr[i, j, 1] = ψrr_tmp[1, 1]
         ψrr[i, j, 2] = ψrr_tmp[2, 2]
         ψrr[i, j, 3] = ψrr_tmp[1, 2]
         ψrr[i, j, 4] = ψrr_tmp[2, 1]
      end
   end
   return ψrr[:,:,1], ψrr[:,:,2], ψrr[:,:,3], ψrr[:,:,4]
end


"""
    get_time_delay(cosmology::Cosmology.AbstractCosmology, 
                   lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real, β::NTuple{2, <:Real}) where T <: Real
"""
function get_time_delay(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::Real, θy::Real, z_s::Real, β::NTuple{2, Real})
   # Get distance matrix
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)
   return _get_time_delay(lens, θx, θy, β, adis_ij, D_ij)
end


"""
    get_time_delay(cosmology::Cosmology.AbstractCosmology, 
                   lens::Lenses.AbstractLens, 
                   θx::T, θy::T, z_s::Real, 
                   β::NTuple{2, <:Real}) where T <: ROA
Calculate time delay at the given angular coordinate(s) for a given multi-plane lens system with 
cosmology and source redshift. The function is designed to handle both single coordinate and array
of coordinates as input via multiple dispatch, depending on the type of `T (ROA or Real)`.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Union{Real, ROA}`: The x-coordinate(s) (in arcseconds).
- `θy::Union{Real, ROA}`: The y-coordinate(s) (in arcseconds).
- `z_s::Real`: The redshift of the source plane.
- `β::NTuple{2, Real}`: The source plane position (in arcseconds) as a tuple (βx, βy).

# Returns
- `t_d`: The time delay at the given coordinates (in days).
"""
function get_time_delay(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real, β::NTuple{2, <:Real}) where T <: ROA
   # Initialize zero-valued time delay function
   ϕ = zero(θx)

   # Get distance matrix
   D_ij, adis_ij, adis_is = _distances(cosmology, lens, z_s)

   # Number of lens planes in front of the source
   n_p = size(D_ij, 1) - 2

   # Temporary deflection vector for each lens plane
   ψ_vec = zeros(2, n_p)
   ψ = 0.0

   # Get constant factor array
   constant_factor = zeros(n_p)
   for ni in 1:n_p
      constant_factor[ni] = ( (1.0 + lens.z_d[ni]) / CONST_C ) * (D_ij[1, ni+1] * D_ij[1, ni+2] / D_ij[ni+1, ni+2]) * ANGLE_ARCSEC^2
   end

   # Loop over all coordinates
   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for j in ax2
      @inbounds for i in ax1
         for ni in 1:n_p
            # Position vector in 1-st plane
            θx_i = θx[i, j]
            θy_i = θy[i, j]
            θx_j = θx[i, j]
            θy_j = θy[i, j]

            # Get the position vector in i-th plane
            for nj in 1:ni-1
               θx_i = θx_i - adis_ij[nj, ni]   * ψ_vec[1, nj]
               θy_i = θy_i - adis_ij[nj, ni]   * ψ_vec[2, nj]
               if ni < n_p
                  θx_j = θx_j - adis_ij[nj, ni+1] * ψ_vec[1, nj]
                  θy_j = θy_j - adis_ij[nj, ni+1] * ψ_vec[2, nj]
               end
            end   

            # Potential and deflection at (θ_xi, θ_yi) in i-th plane
            ψ = Lenses.get_potential(lens._plane_[ni], θx_i, θy_i)
            ψ_vec[1, ni], ψ_vec[2, ni] = Lenses.get_deflection(lens._plane_[ni], θx_i, θy_i)

            # Get the position vector in i+1-th plane
            if ni < n_p
               θx_j = θx_j - adis_ij[ni, ni+1] * ψ_vec[1, ni]
               θy_j = θy_j - adis_ij[ni, ni+1] * ψ_vec[2, ni]
            else
               θx_j = β[1]
               θy_j = β[2]
            end
            
            # Time delay factor (without a reference point)
            ϕ[i, j] += constant_factor[ni] * (0.5 * ((θx_i-θx_j)^2 + (θy_i-θy_j)^2) - (D_ij[ni+1, ni+2] / D_ij[1, ni+2]) * ψ[1])
         end
      end
   end
   return ϕ
end


"""
    get_magnification_image(cosmology::Cosmology.AbstractCosmology, 
                            lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Real
Calculate magnification at the given angular coordinate(s) in the image plane for a given 
multi-plane lens system with cosmology and source redshift. The function is designed to handle both 
single coordinate and array of coordinates as input via multiple dispatch, depending on the type 
of `T (ROA or Real)`.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Union{Real, ROA}`: The x-coordinate(s) (in arcseconds).
- `θy::Union{Real, ROA}`: The y-coordinate(s) (in arcseconds).
- `z_s::Real`: The redshift of the source plane.

# Returns
- `μ_image`: The magnification at the given coordinates.
"""
function get_magnification_image(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Union{Real, ROA}
   # Get the deformation tensor components
   ψxx, ψyy, ψxy, ψyx = get_jacobian(cosmology, lens, θx, θy, z_s)

   # μ = 1 / det(A)
   return @. 1.0 / (1.0 + ψxx * ψyy - ψxx - ψyy - ψxy * ψyx)
end


"""
    get_magnification_source(cosmology::Cosmology.AbstractCosmology, 
                             lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real; 
                             rays_per_pixel::Int64=1) where T <: Matrix{<:Real}
Calculate magnification map in the source plane for a given multi-plane lens system with cosmology 
and source redshift. The function uses a ray-shooting method to compute the magnification map in the
source plane. The `rays_per_pixel` parameter controls the number of rays to shoot per pixel in the 
image plane, which can be increased for higher accuracy at the cost of increased computation time.
Rays are drawn uniformly over the full footprint of the image-plane pixels; in the outer half pixel,
where the deflection is not sampled, it is taken from the nearest edge of the grid.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Matrix{<:Real}`: The x-coordinate grid (in arcseconds).
- `θy::Matrix{<:Real}`: The y-coordinate grid (in arcseconds).
- `z_s::Real`: The redshift of the source plane.

# Keyword Arguments
- `rays_per_pixel::Int64=1`: The average number of rays to shoot per pixel.

# Returns
- `μ_source`: The magnification map in the source plane.
"""
function get_magnification_source(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real; rays_per_pixel::Int64=1) where T <: Matrix{<:Real}
   # Deflection field
   ψx, ψy = get_deflection(cosmology, lens, θx, θy, z_s)

   # Pixel size
   nx, ny = size(θx)
   pixel_hx = abs(θx[2, 1] - θx[1, 1])
   pixel_hy = abs(θy[1, 2] - θy[1, 1])

   # Area per pixel in the image plane
   area_per_ray = 1.0 / rays_per_pixel

   # Rays are drawn over the full footprint of the nx × ny pixels, [0.5, nx + 0.5) × [0.5, ny + 0.5),
   # so that their total area (nx * ny pixels) matches area_per_ray. The deflection is only known
   # between the outermost nodes, so in the outer half pixel it is taken from the nearest edge.
   x_max = prevfloat(Float64(nx))
   y_max = prevfloat(Float64(ny))

   # Initialize an empty source plane magnification map
   μ_source = zero(θx)

   ax1, ax2 = axes(θx, 1), axes(θx, 2)
   @inbounds for _ in ax2
      @inbounds  for _ in ax1
         # Draw random pixel numbers equal to rays_per_pixel
         rand_x = 0.5 .+ rand(Float64, rays_per_pixel) .* nx
         rand_y = 0.5 .+ rand(Float64, rays_per_pixel) .* ny

         for k in 1:rays_per_pixel
            # Deflection interpolated at the position clamped to the node range
            xk = clamp(rand_x[k], 1.0, x_max)
            yk = clamp(rand_y[k], 1.0, y_max)

            # Get the source plane position (θ is linear on the grid, so it is exact everywhere)
            βx = θx[1, 1] + (rand_x[k] - 1.0) * pixel_hx - PolygonOps.bilinear_interpolation(xk, yk, ψx)
            βy = θy[1, 1] + (rand_y[k] - 1.0) * pixel_hy - PolygonOps.bilinear_interpolation(xk, yk, ψy)

            # Get the corresponding pixel values
            βx_p = Lenses._to_pixel((βx - θx[1, 1]) / pixel_hx + 1)
            βy_p = Lenses._to_pixel((βy - θy[1, 1]) / pixel_hy + 1)

            # make sure pixel position is within bounds
            if (1 <= βx_p <= nx) && (1 <= βy_p <= ny)
               μ_source[βx_p, βy_p] += area_per_ray
            end
         end
      end
   end
   return μ_source
end


"""
    get_image(cosmology::Cosmology.AbstractCosmology, 
              lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real, β::NTuple{2, Real};
              method::Symbol   = :contour,
              tol_images::Real = 1.0E-8,
              tol_refine::Real = 1.0E-3,
              tol_source::Real = 1.0E-6,
              max_levels::Int  = 20,
              max_newton::Int  = 20) where T <: Matrix{<:Real}
Calculate image positions for a given source position in the source plane for a given multi-plane 
lens system with cosmology and source redshift.

Currently, two methods are available:
- `:contour`: Contour method (default). This method uses contour finding and intersection finding 
   to locate the image positions. The accuracy is limited by the grid resolution and can be slow for
   large grids. See [`Lenses.ImageFinder.find_images_contour`](@ref).

- `:adaptive`: Adaptive method. This method splits every grid cell into two triangles and keeps only
   those that contains ``\\pmb{β}`` in the source plane until we reach `tol_refine`. After that 
   Newton-Raphson refine the image position until `tol_image`. The accuracy is independent of the 
   grid resolution. See [`Lenses.ImageFinder.find_images_adaptive`](@ref).

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Matrix{<:Real}`: The x-coordinate grid (in arcseconds).
- `θy::Matrix{<:Real}`: The y-coordinate grid (in arcseconds).
- `z_s::Real`: The redshift of the source plane.
- `β::NTuple{2, Real}`: The source plane position (in arcseconds) as a tuple (βx, βy).

# Keyword Arguments
- `method     = :contour`: Either `:contour` or `:adaptive`.
- `tol_images = 1.0E-8`  : (`:adaptive` only) Target size of refined triangles (in ``\\rm \\mathbf{arcseconds}``).
- `tol_refine = 1.0E-3`  : (`:adaptive` only) Target size at which Newton-Raphson takes over (in ``\\rm \\mathbf{arcseconds}``).
- `tol_source = 1.0E-6`  : (`:adaptive` only) Target source-plane residual (in ``\\rm \\mathbf{arcseconds}``).
- `max_levels = 20`      : (`:adaptive` only) Maximum allowed source-plane residual (in ``\\rm \\mathbf{arcseconds}``).
- `max_newton = 20`      : (`:adaptive` only) Maximum number of Newton iterations.

# Returns
- `image_position`: A vector of tuples containing the image positions (in arcseconds).
"""
function get_image(cosmology::Cosmology.AbstractCosmology, 
                   lens::Lenses.AbstractLens, 
                   θx::T, θy::T, z_s::Real, β::NTuple{2, <:Real};
                   method::Symbol      = :contour,
                   tol_images::Real    = 1.0E-8,
                   tol_refine::Real    = 1.0E-3,
                   tol_source::Real    = 1.0E-6,
                   max_levels::Int     = 20,
                   max_newton::Int     = 20,
                   pad::Real           = 0.1,
                   cfac::Real          = 1.0,
                   max_candidates::Int = 100_000) where T <: Matrix{<:Real}
   # Make sure the method is either :contour or :adaptive
   if !(method === :contour || method === :adaptive)
      throw(ArgumentError("Unknown method `:$method`; use `:contour` or `:adaptive`."))
   end

   # Lens mapping θ -> β on the full grid
   ψx, ψy = get_deflection(cosmology, lens, θx, θy, z_s)
   βx_grid = θx .- ψx
   βy_grid = θy .- ψy

   # Get images and return 
   if method === :contour
      return Lenses.ImageFinder.find_images_contour(θx, θy, βx_grid, βy_grid, β)
   else
      # Distance ratios are computed once and reused for every ray
      _, adis_ij, adis_is = _distances(cosmology, lens, z_s)

      # Lens equation, β = θ - α(θ), at a single point
      function lens_map(x, y)
         αx, αy = _get_deflection(lens, Float64(x), Float64(y), adis_ij, adis_is)
         return x - αx, y - αy
      end

      # Jacobian, A = ∂β/∂θ = I - ∂α/∂θ, as (A11, A12, A21, A22)
      function lens_jac(x, y)
         ψxx, ψyy, ψxy, ψyx = _get_jacobian(lens, Float64(x), Float64(y), adis_ij, adis_is)
         return 1.0 - ψxx, -ψxy, -ψyx, 1.0 - ψyy
      end

      return Lenses.ImageFinder.find_images_adaptive(lens_map, lens_jac, θx, θy, βx_grid, βy_grid, β; 
                                                     tol_images     = tol_images,
                                                     tol_refine     = tol_refine,
                                                     tol_source     = tol_source,
                                                     max_levels     = max_levels,
                                                     max_newton     = max_newton,
                                                     pad            = pad,
                                                     cfac           = cfac,
                                                     max_candidates = max_candidates)
   end
end



"""
    get_image(cosmology::Cosmology.AbstractCosmology, 
              lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real, β::T) where T <: Matrix{<:Real}
Calculate image plane map for a given extended source in the source plane for a given multi-plane lens 
system with cosmology and source redshift.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Matrix{<:Real}`: The x-coordinate grid (in arcseconds).
- `θy::Matrix{<:Real}`: The y-coordinate grid (in arcseconds).
- `z_s::Real`: The redshift of the source plane.
- `β::Matrix{<:Real}`: The source plane brightness distribution.

# Returns
- `image_map`: The image plane map corresponding to the given extended source.
"""
function get_image(cosmology::Cosmology.AbstractCosmology, 
                   lens::Lenses.AbstractLens, 
                   θx::T, θy::T, z_s::Real, β::T) where T <: Matrix{<:Real}
   # Get the potential gradient
   ψx, ψy = get_deflection(cosmology, lens, θx, θy, z_s)

   # Create an empty image map
   image_map = zero(θx)

   # Grid size
   nx, ny = size(θx)
   pixel_hx = abs(θx[2, 1] - θx[1, 1])
   pixel_hy = abs(θy[1, 2] - θy[1, 1])

   βx = 0.0
   βy = 0.0
   pixel_x::Int64 = 0
   pixel_y::Int64 = 0

   # Loop over the image plane and assign values from source
   ax1, ax2 = axes(θx, 1), axes(θx, 2)

   @inbounds for j in ax2
      @inbounds for i in ax1
         # Get source plane position in radians
         βx = θx[i, j] - ψx[i, j]
         βy = θy[i, j] - ψy[i, j]

         # Get pixel position from radians
         pixel_x = Lenses._to_pixel((βx - θx[1, 1]) / pixel_hx + 1)
         pixel_y = Lenses._to_pixel((βy - θy[1, 1]) / pixel_hy + 1)

         # make sure pixel position is within bounds
         if (1 <= pixel_x <= nx) && (1 <= pixel_y <= ny)
            image_map[i, j] = β[pixel_x, pixel_y]
         end
      end
   end
   return image_map
end


"""
    get_critical_curve(cosmology::Cosmology.AbstractCosmology, 
                       lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Matrix{<:Real}
Calculate critical curves in the image plane for a given multi-plane lens system with cosmology and
source redshift. The function uses a contour-finding method to compute the critical curves by 
finding ``det(A) = 0`` contours in the image plane, where ``A`` is the jacobian matrix of the lens 
mapping.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Matrix{<:Real}`: The x-coordinate grid (in arcseconds).
- `θy::Matrix{<:Real}`: The y-coordinate grid (in arcseconds).
- `z_s::Real`: The redshift of the source plane.

# Returns
- `critical_curve`: A vector of vectors containing the critical curve coordinates (in arcseconds).
"""
function get_critical_curve(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Matrix{<:Real}
   # Get the jacobian components
   ψxx, ψyy, ψxy, ψyx = get_jacobian(cosmology, lens, θx, θy, z_s)

   # μ det(A)
   detA = 1.0 .+ ψxx .* ψyy .- ψxx .- ψyy .- ψxy .* ψyx

   # Get the zero eigenvalue contours
   critical_curve = ContourFinder.get_contour(θx, θy, detA, 0)

   return critical_curve
end


"""
    get_caustic(cosmology::Cosmology.AbstractCosmology, 
                lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Matrix{<:Real}
Calculate caustics in the source plane for a given multi-plane lens system with cosmology and source
redshift. The function first computes the critical curves in the image plane and then maps them to 
the source plane using the lens equation to obtain the caustics.

# Arguments
- `cosmology::Cosmology.AbstractCosmology`: Cosmology model.
- `lens::Lenses.AbstractLens`: Multi-plane lens model.
- `θx::Matrix{<:Real}`: The x-coordinate grid (in arcseconds).
- `θy::Matrix{<:Real}`: The y-coordinate grid (in arcseconds).
- `z_s::Real`: The redshift of the source plane.

# Returns
- `caustics_curve`: A vector of vectors containing the caustic curve coordinates (in arcseconds).
"""
function get_caustic(cosmology::Cosmology.AbstractCosmology, lens::Lenses.AbstractLens, θx::T, θy::T, z_s::Real) where T <: Matrix{<:Real}
   # Generate critical curves
   critical_curve = get_critical_curve(cosmology, lens, θx, θy, z_s)

   # Get tangential caustics
   caustics_curve = Vector{Vector{Vector{Float64}}}()
   for curve in critical_curve
      ψx, ψy = get_deflection(cosmology, lens, first.(curve), last.(curve), z_s)
      src_x = first.(curve) .- ψx
      src_y =  last.(curve) .- ψy
      push!(caustics_curve, [[x, y] for (x, y) in zip(src_x, src_y)])
   end

   return caustics_curve
end

end