# --------------------------------------------------------------------------------------------------
# This function is an internal function to set plot keywords.
# --------------------------------------------------------------------------------------------------
function LensFactory.Lenses.set_plotKws!(ax)
   ax.xtickalign = 1
   ax.xticksmirrored = true
   ax.ytickalign = 1
   ax.yticksmirrored = true

   ax.xminorticksvisible = true
   ax.xminortickalign = 1
   ax.xminorticksize = 6
   ax.xminorgridwidth = 2
   ax.yminorticksvisible = true
   ax.yminortickalign = 1
   ax.yminorticksize = 6
   ax.yminorgridwidth = 2

   ax.xticksize = 10
   ax.xtickwidth = 2
   ax.yticksize = 10
   ax.ytickwidth = 2
end


"""
    LensFactory.Lenses.plot_sky(θx::Real, θy::Real;
                                figure_size:: NTuple{2, Real} = (500, 500),
                                figure_padding::Int64         = 15,
                                fontsize::Int64               = 20,
                                xlabel::String                = L"θ_x \\text{(in arcseconds)}",
                                ylabel::String                = L"θ_y \\text{(in arcseconds)}"
                                )
This function initializes a blank sky plot with specified axis labels and limits. The user can then 
add additional elements to the plot as needed. The function returns the `figure` and `axis` objects 
for further customization.

# Arguments
- `θx` -- x-coordinates half size
- `θy` -- y-coordinates half size

# Keyword Arguments
- `figure_size     = (500, 400)` -- Figure size
- `resolution      = 2` -- Resolution of the plot
- `figure_padding  = 15` -- Padding around the plot
- `fontsize        = 20` -- Font size for the plot
- `xlabel          = L"θ_x \\text{(in arcseconds)}"` -- X-axis label
- `ylabel          = L"θ_y \\text{(in arcseconds)}"` -- Y-axis label


# Returns
- `fig`: A Makie figure object containing the sky plot.
- `ax`: The axis object of the plot for further customization.
"""
function LensFactory.Lenses.plot_sky(θx::RV, θy::RV; 
                                     two_panel::Bool            = false,
                                     figure_size::NTuple{2, RV} = (500, 500), 
                                     figure_padding::Int64      = 15,
                                     fontsize::Int64            = 20,
                                     xlabel::AbstractString     = L"θ_x~\text{(in arcseconds)}",
                                     ylabel::AbstractString     = L"θ_y~\text{(in arcseconds)}")
   # Initialize empty figure
   fig = Figure(size=figure_size, figure_padding=figure_padding, fontsize=fontsize, fonts=(; regular="Times New Roman"))

   # Create axis
   if two_panel
      ax1 = Axis(fig[1, 1])
      ax2 = Axis(fig[1, 2])

      # Set plot keywords
      LensFactory.Lenses.set_plotKws!(ax1)
      LensFactory.Lenses.set_plotKws!(ax2)

      # Set axis labels and limits
      ax1.xlabel = xlabel
      ax1.ylabel = ylabel

      ax2.xlabel = xlabel
      ax2.ylabel = ylabel

      xlims!(ax1, -θx, +θx)
      ylims!(ax1, -θy, +θy)

      xlims!(ax2, -θx, +θx)
      ylims!(ax2, -θy, +θy)
      return fig, (ax1, ax2)
   else
      ax = Axis(fig[1, 1])
      
      # Set plot keywords
      LensFactory.Lenses.set_plotKws!(ax)

      # Set axis labels
      ax.xlabel = xlabel
      ax.ylabel = ylabel

      # Set axis limits
      xlims!(-θx, +θx)
      ylims!(-θy, +θy)
      return fig, ax
   end
end


"""
    LensFactory.Lenses.plot_image_plane(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real;
                                        two_panel::Bool               = false,
                                        plot_critical::Bool           = true,
                                        critical_tan_kws::NamedTuple  = (color=:red, linewidth=2, linestyle=:solid),
                                        critical_rad_kws::NamedTuple  = (color=:red, linewidth=2, linestyle=:dash),
                                        plot_caustic::Bool            = true,
                                        caustic_tan_kws::NamedTuple   = (color=:green, linewidth=2, linestyle=:solid),
                                        caustic_rad_kws::NamedTuple   = (color=:green, linewidth=2, linestyle=:dash),
                                        source::Union{Nothing, NTuple{2, RV}, Matrix{<:RV}} = nothing,
                                        source_kws::NamedTuple        = (color=:red, markersize=10, marker=:star5, heatmap=cgrad([:white, :blue])),
                                        image_kws::NamedTuple         = (color=:blue, markersize=10, marker=:star5, heatmap=cgrad([:white, :red])),
                                        save_plot::Bool               = false,
                                        plot_name::String             = "image_plane.png",
                                        resolution::Int64             = 2,
                                        fontsize::Int64               = 20,
                                        figure_size::NTuple{2, Int64} = (800, 400),
                                        figure_padding::Int64         = 15,
                                        xlabel::AbstractString        = L"θ_x~\text{(in arcseconds)}",
                                        ylabel::AbstractString        = L"θ_y~\text{(in arcseconds)}")

# Arguments
- `lens` -- The lens model to plot
- `θx`   -- x-coordinates grid
- `θy`   -- y-coordinates grid
- `adis` --  Distance ratio (``D_{ds}/D_s``) for the lens system

# Keyword arguments
- `two_panel     = false` -- Whether to create a two-panel plot with source plane on the left and image plane on the right
- `plot_critical = true`  -- Whether to plot the critical curves
   - `critical_tan_kws = (color=:red, linewidth=2, linestyle=:solid)` -- Keywords for tangential critical curve
   - `critical_rad_kws = (color=:red, linewidth=2, linestyle=:dash)`  -- Keywords for radial critical curve
- `plot_caustic = true`   -- Whether to plot the caustics
   - `caustic_tan_kws = (color=:green, linewidth=2, linestyle=:solid)` -- Keywords for tangential caustic
   - `caustic_rad_kws = (color=:green, linewidth=2, linestyle=:dash)`  -- Keywords for radial caustic
- `source = nothing` -- Whether to plot source.
   - `nothing` -- No source to plot
   - `(x, y)`  -- Postion of a point source (in arcseconds)
   - `Matrix`  -- Extendes source profile
   - `source_kws::NamedTuple = (color=:red, markersize=10, marker=:star5, heatmap=cgrad([:white, :blue]))` -- Keywords for source plot
   - `image_kws::NamedTuple = (color=:blue, markersize=10, marker=:star5, heatmap=cgrad([:white, :red]))` -- Keywords for image plot
- `save_plot::Bool = false`
   - `plot_name::String = "image_plane.png"`
   - `resolution::Int = 2`

# Returns
- `fig`: A Makie figure object containing the image plane plot.
- `ax`: The axis object of the plot for further customization.
"""
function LensFactory.Lenses.plot_image_plane(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real;
                           two_panel::Bool              = false,
                           figure_size::NTuple{2, Real} = (500, 500),
                           figure_padding::Int64        = 15,
                           fontsize::Int64              = 20,
                           plot_critical::Bool          = true,
                           critical_tan_kws::NamedTuple = (color=:red, linewidth=2, linestyle=:solid),
                           critical_rad_kws::NamedTuple = (color=:red, linewidth=2, linestyle=:dash),
                           plot_caustic::Bool           = true,
                           caustic_tan_kws::NamedTuple  = (color=:green, linewidth=2, linestyle=:solid),
                           caustic_rad_kws::NamedTuple  = (color=:green, linewidth=2, linestyle=:dash),
                           source::Union{Nothing, NTuple{2, Real}, Matrix{<:Real}} = nothing,
                           source_kws::NamedTuple       = (color=:red, markersize=10, marker=:star5, heatmap=cgrad([:white, :blue])),
                           image_kws::NamedTuple        = (color=:blue, markersize=10, marker=:star5, heatmap=cgrad([:white, :red])),
                           save_plot::Bool              = false,
                           plot_name::String            = "image_plane.png",
                           resolution::Int64            = 2)
   if two_panel
      # Get empty figure
      fig, (ax1, ax2) = Lenses.plot_sky(1, 1; two_panel=true, figure_size=figure_size, figure_padding=figure_padding, fontsize=fontsize)

      # Plot source and its images
      if source !== nothing
         if isa(source, NTuple{2, Real})
            scatter!(ax1, source[1], source[2], color=source_kws.color, markersize=source_kws.markersize, marker=source_kws.marker)
         elseif isa(source, Matrix{<:RV})
            heatmap!(ax1, θx[:,1], θy[1,:], source, colormap=source_kws.heatmap)
         else
            throw(ArgumentError("Invalid source type: $(typeof(source)). Must be NTuple{2, Real} or Matrix{<:Real}."))
         end
      end

      # Get caustics and plot
      if plot_caustic
         # Get caustics
         caustic_tan, caustic_rad = Lenses.get_caustic(lens, θx, θy, adis)

         # Plot tangential caustic
         for curve in caustic_tan
            lines!(ax1, first.(curve), last.(curve); caustic_tan_kws...)
         end

         # Plot radial caustic
         for curve in caustic_rad
            lines!(ax1, first.(curve), last.(curve); caustic_rad_kws...)
         end
      end
   
      # limits
      xlims!(ax1, minimum(θx), maximum(θx))
      ylims!(ax1, minimum(θy), maximum(θy))

      # Plot source and its images
      if source !== nothing
         # Get the image positions
         image = Lenses.get_image(lens, θx, θy, adis, source)
         if isa(source, NTuple{2, RV})
            scatter!(ax2, first.(image), last.(image), color=image_kws.color, markersize=image_kws.markersize, marker=image_kws.marker)
         elseif isa(source, Matrix{<:RV})
            heatmap!(ax2, θx[:,1], θy[1,:], image, colormap=image_kws.heatmap)
         else
            throw(ArgumentError("Invalid source type: $(typeof(source)). Must be NTuple{2, RV} or Matrix{<:RV}."))
         end
      end

      # Get critical curves
      if plot_critical
         # Get critical curves
         crit_tan, crit_rad = Lenses.get_critical_curve(lens, θx, θy, adis)

         # Plot tangential critical curve
         for curve in crit_tan
            lines!(ax2, first.(curve), last.(curve); critical_tan_kws...)
         end

         # Plot radial critical curve
         for curve in crit_rad
            lines!(ax2, first.(curve), last.(curve); critical_rad_kws...)
         end
      end

      # Set axis labels and limits
      xlims!(ax2, minimum(θx), maximum(θx))
      ylims!(ax2, minimum(θy), maximum(θy))

      # Save plot
      if save_plot
         save(plot_name, fig, px_per_unit=resolution)
      end
      return fig, (ax1, ax2)
   else
      # Initialize empty figure
      fig, ax = Lenses.plot_sky(1, 1; figure_size=figure_size, figure_padding=figure_padding, fontsize=fontsize)
      
      # Plot source + image plane
      if source !== nothing
         # Get the image positions
         image = Lenses.get_image(lens, θx, θy, adis, source)

         if isa(source, NTuple{2, RV})
            scatter!(ax, source[1], source[2], color=source_kws.color, markersize=source_kws.markersize, marker=source_kws.marker)
            scatter!(ax, first.(image), last.(image), color=image_kws.color, markersize=image_kws.markersize, marker=image_kws.marker)
         elseif isa(source, Matrix{<:RV})
            heatmap!(ax, θx[:,1], θy[1,:], source, colormap=source_kws.heatmap, alpha=1.0)                                       
            heatmap!(ax, θx[:,1], θy[1,:], image, colormap=image_kws.heatmap, alpha=0.8)
         else
            throw(ArgumentError("Invalid source type: $(typeof(source)). Must be NTuple{2, RV} or Matrix{<:RV}."))
         end
      end

      if plot_caustic
         # Get caustics
         caustic_tan, caustic_rad = Lenses.get_caustic(lens, θx, θy, adis)

         # Plot tangential caustic
         for curve in caustic_tan
            lines!(ax, first.(curve), last.(curve); caustic_tan_kws...)
         end

         # Plot radial caustic
         for curve in caustic_rad
            lines!(ax, first.(curve), last.(curve); caustic_rad_kws...)
         end
      end

      if plot_critical
         # Get critical curves
         crit_tan, crit_rad = Lenses.get_critical_curve(lens, θx, θy, adis)

         # Plot tangential critical curve
         for curve in crit_tan
            lines!(ax, first.(curve), last.(curve); critical_tan_kws...)
         end

         # Plot radial critical curve
         for curve in crit_rad
            lines!(ax, first.(curve), last.(curve); critical_rad_kws...)
         end
      end

      # Set axis labels and limits
      xlims!(minimum(θx), maximum(θx))
      ylims!(minimum(θy), maximum(θy))

      if save_plot
         save(plot_name, fig, px_per_unit=resolution)
      end
      return fig, ax
   end
end

"""
    LensFactory.Lenses.plot_surface_density(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real)

# Arguments
- `lens::Lenses.AbstractLens` -- The lens model to plot
- `θx::Matrix{<:RV}` -- x-coordinates grid
- `θy::Matrix{<:RV}` -- y-coordinates grid
- `adis::Real` -- Distance ratio ``(D_{ds}/D_s)`` for the lens system

# Keyword arguments
- `D_d::Union{Real, Nothing} = nothing` -- Angular diameter distance to the lens (required if `unit != :convergence`)
- `unit::Symbol = :kg_m2` -- Unit for surface density. Options are :convergence, :kg_m2, :msun_pc2, :msun_arcsec2
- `figure_size::NTuple{2, RV} = (500, 400)`
- `heatmap_kws::NamedTuple = (colormap=:cubehelix, colorrange=(0, 6))`
- `plot_contour::Bool = false`
   - `contour_kws::NamedTuple = (levels=0.5:0.2:1.5, labels=false)`
- `save_plot::Bool = false`
   - `plot_name::String = "surface_density.png"`
   - `resolution::Int = 2`

# Returns
- `fig`: A Makie figure object containing the surface density plot.
- `ax`: The axis object of the plot for further customization.
"""
function LensFactory.Lenses.plot_surface_density(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real; 
                              D_d::Union{Nothing, Real}  = nothing,
                              unit::Symbol               = :kg_m2,
                              figure_size::NTuple{2, RV} = (500, 400),
                              heatmap_kws::NamedTuple    = (colormap=:cubehelix, colorrange=(0, 6)),
                              plot_contour::Bool         = false,
                              contour_kws::NamedTuple    = (levels=0.5:0.2:1.5, labels=false),
                              save_plot::Bool            = false,
                              plot_name::String          = "surface_density.png",
                              resolution::Int            = 2)
   # Get jacobian and rescale according to adis
   ψxx, ψyy, _ = Lenses.get_jacobian(lens, θx, θy)
   ψxx .*= adis
   ψyy .*= adis

   if unit == :convergence
      cb_label = L"\kappa"
   elseif unit == :kg_m2
      cb_label = L"\text{Log_{10} Σ (in kg/m}^2\text{)}"
   elseif unit == :msun_pc2
      cb_label = L"\text{Log_{10} Σ (in M}_{\odot}\text{/pc}^2\text{)}"
   elseif unit == :msun_arcsec2
      cb_label = L"\text{Log_{10} Σ (in M}_{\odot}\text{/arcsec}^2\text{)}"
   else
      throw(ArgumentError("Invalid unit: $unit. Must be :convergence or :kg_m2 or :msun_pc2 or :msun_arcsec2."))
   end

   # Get critical density
   if unit == :convergence
      Σ_cr = 1.0
   else
      if D_d === nothing
         throw(ArgumentError("D_d is required for unit = :$unit."))
      end
      Σ_cr = Lenses.get_critical_density(D_d, adis; unit=unit)
   end

   # Get surface density
   Σ = 0.5 .* (ψxx .+ ψyy) .* Σ_cr

   # Initialize empty figure
   fig = Figure(size=figure_size, figure_padding=15, fontsize=20, fonts=(; regular="Times New Roman"))

   # Plot source + image plane
   ax = Axis(fig[1, 1])

   # Plot surface density
   if unit == :convergence
      hm = heatmap!(ax, θx[:,1], θy[1,:], Σ; heatmap_kws...)
   else
      hm = heatmap!(ax, θx[:,1], θy[1,:], log10.(Σ); heatmap_kws...)
   end

   # Colorbar specification
   cb = Colorbar(fig[1, 2], hm; label=cb_label, labelpadding=5, width=20, tickalign=1, ticksize=10, tickwidth=1.5, labelrotation=3*pi/2)
   colgap!(fig.layout, 5)
   
   # Plot contours
   if plot_contour
      contour!(ax, θx[:,1], θy[1,:], Σ; contour_kws...)
   end

   # Set plot keywords
   LensFactory.Lenses.set_plotKws!(ax)

   # Set axis labels and limits
   ax.xlabel = L"\theta_1 \text{(in arcseconds)}"
   ax.ylabel = L"\theta_2 \text{(in arcseconds)}"
   xlims!(minimum(θx), maximum(θx))
   ylims!(minimum(θy), maximum(θy))

   if save_plot
      save(plot_name, fig, px_per_unit=resolution)
   end
   return fig, ax
end


"""
    LensFactory.Lenses.plot_magnification_map(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real)

# Arguments
- `lens::Lenses.AbstractLens` -- The lens model to plot
- `θx::Matrix{<:RV}` -- x-coordinates grid
- `θy::Matrix{<:RV}` -- y-coordinates grid
- `adis::Real` -- Distance ratio ``(D_{ds}/D_s)`` for the lens system

# Keyword arguments
- `plane::Symbol = :image` -- Whether to plot |μ| map in `:image` or `:source` plane
- `rays_per_pixel::Int64 = 1` -- Only relevant if `plane = :source`
- `figure_size::NTuple{2, RV} = (500, 400)`
- `heatmap_kws::NamedTuple = (colormap=:binary, colorrange=(1, 100))`
- `save_plot::Bool = false`
   - `plot_name::String = "magnification_map.png"`
   - `resolution::Int = 2`

# Returns
- `fig`: A Makie figure object containing the magnification map.
- `ax`: The axis object of the plot for further customization.
"""
function LensFactory.Lenses.plot_magnification_map(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real;
                              plane::Symbol = :image,
                              rays_per_pixel::Int64 = 1,
                              figure_size::NTuple{2, RV} = (500, 400),
                              heatmap_kws::NamedTuple = (colormap=:binary, colorrange=(1, 100)),
                              save_plot::Bool = false,
                              plot_name::String = "magnification_map.png",
                              resolution::Int = 2)
   # Get the magnification map
   if plane == :image
      μ = Lenses.get_magnification_image(lens, θx, θy, adis)
   elseif plane == :source
      μ = Lenses.get_magnification_source(lens, θx, θy, adis, rays_per_pixel=rays_per_pixel)
   else
      throw(ArgumentError("Invalid plane: $plane. Must be :image or :source."))
   end

   # Initialize empty figure
   fig = Figure(size=figure_size, figure_padding=15, fontsize=20, fonts=(; regular="Times New Roman"))

   # Axis for the plot
   ax = Axis(fig[1, 1])

   # Plot the magnification map
   hm = heatmap!(ax, θx[:,1], θy[1,:], abs.(μ); heatmap_kws...)

   # Colorbar specification
   cb = Colorbar(fig[1, 2], hm; label=L"|μ|", labelpadding=5, width=20, tickalign=1, ticksize=10, tickwidth=1.5, labelrotation=3*pi/2)
   colgap!(fig.layout, 5)

   # Set plot keywords
   LensFactory.Lenses.set_plotKws!(ax)

   # Set axis labels and limits
   ax.xlabel = L"\theta_1 \text{(in arcseconds)}"
   ax.ylabel = L"\theta_2 \text{(in arcseconds)}"
   xlims!(minimum(θx), maximum(θx))
   ylims!(minimum(θy), maximum(θy))

   if save_plot
      save(plot_name, fig, px_per_unit=resolution)
   end
   return fig, ax
end


"""
    LensFactory.Lenses.plot_magnification_profile(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real)

# Arguments
- `lens::Lenses.AbstractLens` -- The lens model to plot
- `θx::Matrix{<:RV}` -- x-coordinates grid
- `θy::Matrix{<:RV}` -- y-coordinates grid
- `adis::Real` -- Distance ratio ``(D_{ds}/D_s)`` for the lens system

# Keyword arguments
- `plane::Symbol = :image` -- Whether to plot |μ| map in `:image` or `:source` plane
- `rays_per_pixel::Int64 = 1` -- Only relevant if `plane = :source`
- `mu_range::StepRange{<:RV, <:RV} = 1:5:500`
- `unit::Real = ANGLE_ARCMIN^2`
- `figure_size::NTuple{2, RV} = (500, 400)`
- `plot_kws::NamedTuple = (color=:black, linewidth=2, linestyle=:solid)`
- `save_plot::Bool = false`
   - `plot_name::String = "magnification_profile.png"`
   - `resolution::Int = 2`

# Returns
- `fig`: A Makie figure object containing the magnification profile plot.
- `ax`: The axis object of the plot for further customization.
"""
function LensFactory.Lenses.plot_magnification_profile(lens::Lenses.AbstractLens, θx::Matrix{<:RV}, θy::Matrix{<:RV}, adis::Real;
                              plane::Symbol = :image,
                              rays_per_pixel::Int64 = 1,
                              mu_range::StepRange{<:RV, <:RV} = 1:5:500,
                              unit::Real = ANGLE_ARCMIN^2,
                              figure_size::NTuple{2, RV} = (500, 400),
                              plot_kws::NamedTuple = (color=:black, linewidth=2, linestyle=:solid),
                              save_plot::Bool = false,
                              plot_name::String = "magnification_profile.png",
                              resolution::Int = 2)
   # Get the magnification map
   if plane == :image
      μ = Lenses.get_magnification_image(lens, θx, θy, adis)
   elseif plane == :source
      μ = Lenses.get_magnification_source(lens, θx, θy, adis, rays_per_pixel=rays_per_pixel)
   else
      throw(ArgumentError("Invalid plane: $plane. Must be :image or :source."))
   end

   # Pixel size
   pixel_h::Float64 = abs(θx[2, 1] - θx[1, 1])

   # Get the magnification bins
   μ_bins = collect(mu_range)

   # Flatten the magnification map and get the area for each bin
   μ_flatten = abs.(vec(μ))
   μ_area = [sum(μ_flatten .>= t) * pixel_h^2 for t in μ_bins]

   # Convert to proper units
   μ_area .*= (ANGLE_ARCSEC^2 / unit)

   # Initialize empty figure
   fig = Figure(size=figure_size, figure_padding=15, fontsize=20, fonts=(; regular="Times New Roman"))

   # Axis for the plot
   ax = Axis(fig[1, 1])

   lines!(ax, μ_bins, μ_area; plot_kws...)

   # Set plot keywords
   LensFactory.Lenses.set_plotKws!(ax)

   # Set axis labels and limits
   ax.xlabel = L"|\mu|"
   ax.ylabel = L"\text{Area ≥ |μ| [arcmin^2]}"
   xlims!(minimum(μ_bins), maximum(μ_bins))
   ylims!(1E-5, maximum(μ_area)*2)

   ax.xscale = log10
   ax.yscale = log10

   if save_plot
      save(plot_name, fig, px_per_unit=resolution)
   end
   return fig, ax
end