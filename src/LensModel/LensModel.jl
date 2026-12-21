module LensModel


# --------------------------------------------------------------------------------------------------
# Julia inbuilt functions to import
# --------------------------------------------------------------------------------------------------
using Printf
using StatsBase
using Statistics
using JLD2
using Dates
using FITSIO


# --------------------------------------------------------------------------------------------------
# LensFactory modules to use
# --------------------------------------------------------------------------------------------------
using ..Constants
using ..Cosmology
using ..Lenses
using ..LFUtils


# --------------------------------------------------------------------------------------------------
# Helper modules to use
# --------------------------------------------------------------------------------------------------
include("./LensModelIO.jl")
using .LensModelIO

include("./Likelihood.jl")
using .Likelihood

include("./LensModelUtils.jl")
using .LensModelUtils
using .LensModelUtils: _burn_in_start

include("./LensModelFit.jl")
using .LensModelFit

include("./Diagnostic.jl")
using .Diagnostic


# --------------------------------------------------------------------------------------------------
# Functions to export
# --------------------------------------------------------------------------------------------------
export read_input
export fit_model
export free_parameter_names
export get_best_fit_parameters
export print_best_fit_model
export get_logL
export get_best_fit_rms
export get_best_model
export get_cosmology
export get_adis
export get_potential
export get_deflection
export get_jacobian
export get_magnification_image
export get_source_position
export predict_image
export save_best_fits
export get_AIC
export get_BIC
export error_models

# --------------------------------------------------------------------------------------------------
# Plotting functions (see ../../ext folder for functions)
# --------------------------------------------------------------------------------------------------
export plot_corner
export plot_trace
export plot_best_model
export plot_image_scatter

function plot_corner end
function plot_trace end
function plot_best_model end
function plot_image_scatter end


# --------------------------------------------------------------------------------------------------
# Helper functions
# --------------------------------------------------------------------------------------------------
# Internal function: Build a lens model from a single parameter vector `θ` (i.e., a best-fit or 
# one posterior sample).
function _build_sample_model(model::ModelConfig, θ::AbstractVector{<:Real}, param_ref::Dict)
   # Replace free parameter values by the sample values
   pvals = LensModelUtils.param_dict(model, θ, param_ref)
 
   # Update cosmology
   cosmo = LensModelUtils.current_cosmology(model, pvals)
 
   # Build lens model
   lens = LensModelUtils.build_lens(model, pvals, cosmo)
 
   return lens, pvals, cosmo
end

# Internal function: Flatten the post-burn-in MCMC chains and locate the best-fit sample.
# The best-fit sample is determined on the unthinned post-burn-in chain, so `thin > 1` cannot
# skip the global best. `sample_idx` contains the (per-chain step) thinned row indices into 
# `flat_chains`, with the best-fit sample removed.
function _posterior_samples(chains::Array{Float64, 3}, logL::Matrix{Float64};
                            burn_in::Real = 0.2, 
                            thin::Int64      = 1)
   # Get chain details
   n_steps, n_chains, n_params = size(chains)
 
   # Remove burn-in
   start_idx     = _burn_in_start(n_steps, burn_in)
   burnin_chains = chains[start_idx:end, :, :]
   burnin_logL   = logL[start_idx:end, :]
   post_steps    = size(burnin_chains, 1)
 
   # Flatten across all chains
   flat_chains = reshape(burnin_chains, :, n_params)
   flat_logL   = vec(burnin_logL)
 
   # Get best-fit sample (global best over all post-burn-in samples)
   best_idx  = argmax(flat_logL)
   best_θ    = flat_chains[best_idx, :]
   best_logL = flat_logL[best_idx]
 
   # Thinned flat indices (per-chain step thinning), excluding the best-fit sample
   sample_idx = [s + (c - 1) * post_steps for c in 1:n_chains for s in 1:thin:post_steps]
   filter!(!=(best_idx), sample_idx)
 
   return best_θ, best_logL, flat_chains, sample_idx
end

# Internal function: Log-likelihood of the best-fit parameters `best_θ` in the requested `plane`
# (`:fit`, `:source`, or `:image`). If that is the plane used for the fit, the stored value 
# `best_logL` is returned as is, otherwise the log-likelihood is recomputed.
function _best_logL_in_plane(model::ModelConfig, best_θ::Vector{<:Real}, best_logL::Float64, plane::Symbol)
   # Stored value is already in the requested plane
   if LensModelFit._plane_scheme(model, plane) == model.sampler.scheme
      return best_logL
   end

   # Recompute in the requested plane
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   return LensModelFit.log_likelihood(model, best_θ, param_ref, plane)
end

# Internal function: Get source position from the lens model and distance ratio.
function _get_source_position(lens::Lenses.AbstractLens, knot::LensModelIO.Knot, adis::Real)
   # Knot positions and number of images
   x  = knot.x
   y  = knot.y
   σx = knot.σx
   σy = knot.σy
   σθ = knot.σθ
   n = length(x)

   # Deflection vector at the knot positions
   αx, αy = Lenses.get_deflection(lens, x, y)
   αx = @. adis * αx
   αy = @. adis * αy

   # Jacobian A = I - a_dis * ψ_ij at the knot positions
   ψxx, ψyy, ψxy = Lenses.get_jacobian(lens, x, y)
   A11 = @. 1.0 - adis * ψxx
   A12 = @.     - adis * ψxy
   A22 = @. 1.0 - adis * ψyy
   A   = (A11, A12, copy(A12), A22)

   # Individual source positions (paired)
   β_ind = @. tuple(x - αx, y - αy)

   # Weighted source position
   β, _, _ = Likelihood._weighted_position(β_ind, A, σx, σy, σθ, n)
   return β
end


# --------------------------------------------------------------------------------------------------
# Read input file and return model configuration
# --------------------------------------------------------------------------------------------------
"""
    read_input(input_filename::AbstractString)
Reads the input YAML file and constructs a `ModelConfig` struct containing all the necessary 
information for lens modeling and sampling. For details on the expected structure of the input YAML 
file, please refer to [Example - 2](https://github.com/akmeena766/LensFactory_Examples/blob/).

# Arguments
- `input_filename::AbstractString`: Path to the input YAML file.

# Returns
- `ModelConfig::ModelConfig`: A struct containing the observation details, cosmology, lens 
   configuration, source configuration, parameter definitions, and sampling configuration.
"""
function read_input(input_filename::String)
   return LensModelIO._read_input(input_filename)
end


# --------------------------------------------------------------------------------------------------
# Fit lens model
# --------------------------------------------------------------------------------------------------
"""
    fit_model(model::ModelConfig; 
              save::Bool = true, 
              file_name::Union{String, Nothing} = nothing) --> NamedTuple
Performs lens model fitting using the given `model`.

# Arguments
- `model`: The lens model configuration containing the observation, lens, source, and sampler details.

# Keyword Arguments
- `save      = true`   : Whether to save the MCMC results to a JLD2 file (default: true)
- `file_name = nothing`: The name of the JLD2 file to save results. If no  name is provided then a 
   name will be generated based on the lens name and current date (i.e., LensName_YYYYMMDD.jld2).

# Returns
A named tuple `(optimizer, chains, logL)`, with the same content as the saved file:
- `optimizer`: Optimizer results (`nothing` if the optimizer is disabled). 
   - For the parametric method, a vector of `(θ, f)` runs sorted by decreasing log-posterior
   - For MaxEnt, the named tuple with `kappa`, `prior`, `x`, `y`, `runs`, `converged`
- `chains`   : MCMC chains of shape `(n_steps, n_chains, n_params)` (`nothing` if MCMC is disabled).
- `logL`     : Log-posterior of every sample, of shape `(n_steps, n_chains)` (`nothing` if MCMC is disabled).
"""
function fit_model(model::ModelConfig; save::Bool = true, file_name::Union{String, Nothing}=nothing)
   return LensModelFit._fit_model(model, save=save, file_name=file_name)
end


# --------------------------------------------------------------------------------------------------
# Get free parameter names
# --------------------------------------------------------------------------------------------------
"""
    free_parameter_names(model::ModelConfig)
Get a vector of tuples containing the owner and name of each free parameter in the model.

# Arguments
- `model::ModelConfig`: The lens model configuration containing the observation, lens, source, and 
   sampler details.

# Returns
- `Vector{Tuple{Symbol, Symbol}}`: A vector of tuples containing the owner and name of each free 
   parameter.
"""
function free_parameter_names(model::ModelConfig)
   return [(p.owner, p.name) for p in model.parameters[model.free_param_idxs]]
end


# --------------------------------------------------------------------------------------------------
# Get best-fit parameters from the full optimization/MCMC results
# --------------------------------------------------------------------------------------------------
function _quantile_errors(chains::Array{Float64, 3}, best_θ::Vector{Float64}, q_lo::Float64, q_hi::Float64;
                          burn_in::Real = 0.2, 
                          thin::Int64      = 1)

   # Get the chain dimension
   n_steps, _, n_params = size(chains)
   start_idx  = _burn_in_start(n_steps, burn_in)
   flat_chain = reshape(chains[start_idx:thin:end, :, :], :, n_params)

   lower_err = zeros(n_params)
   upper_err = zeros(n_params)
   for i in 1:n_params
      q_low, q_high = Statistics.quantile(view(flat_chain, :, i), [q_lo, q_hi])
      lower_err[i]  = q_low  - best_θ[i]
      upper_err[i]  = q_high - best_θ[i]
   end
   return lower_err, upper_err
end

"""
    get_best_fit_parameters(chains::Array{Float64, 3}, logL::Matrix{Float64};
                            burn_in::Real  = 0.2, 
                            with_errors::Bool = false, 
                            thin::Int64       = 1) --> Vector{Float64}, Float64
Get the best-fit parameters from MCMC results.

# Arguments
- `chains`: The MCMC chains containing the sampled parameter values. The dimensions should be 
   (n_steps, n_chains, n_parameters).
- `logL`  : The logL values corresponding to each sample in the MCMC chains. The dimensions should 
   be (n_steps, n_chains).

# Keyword Arguments
- `burn_in     = 0.2`: The fraction of MCMC chains to discard as burn-in (default: 0.2).
- `with_errors = false`: If `true`, then also return 1-sigma uncertainties for best-fit parameters.
- `thin        = 1`: The thinning factor to apply to the MCMC chains while calculating parameter uncertainties.

# Returns
- `best_θ` : Best-fit parameter values.
- `logL`   : Log-posterior value corresponding to the best-fit parameters.
- `low_err`: Lower 1-sigma uncertainties (only if `with_errors = true`).
- `upp_err`: Upper 1-sigma uncertainties (only if `with_errors = true`).
"""
function get_best_fit_parameters(chains::Array{Float64, 3}, logL::Matrix{Float64};
                                 burn_in::Real  = 0.2,
                                 with_errors::Bool = false,
                                 thin::Int64       = 1)
   # Remove Burn-in only
   start_idx   = _burn_in_start(size(chains, 1), burn_in)
   burnin_logL = @view logL[start_idx:end, :]

   # Get (step, chain) of the best logL by finding the index of the maximum value in the logL matrix
   step, chain_num = Tuple(argmax(burnin_logL))
   best_θ          = chains[start_idx + step - 1, chain_num, :]
   best_logL       = burnin_logL[step, chain_num]

   if with_errors
      lower_err, upper_err = _quantile_errors(chains, best_θ, 0.1587, 0.8413; burn_in=burn_in, thin=thin)
      return best_θ, best_logL, lower_err, upper_err
   end
   return best_θ, best_logL
end


"""
    get_best_fit_parameters(optimizer::Vector{<:NamedTuple}) --> Vector{Float64}, Float64
Get the best-fit parameters from the optimization results. The best-fit run is the one with the 
maximum logL among all optimizer runs.

# Arguments
- `optimizer`: The optimization results, one `NamedTuple` per optimizer run, each with fields `θ` 
   (the optimized parameter values) and `f` (the logL value at `θ`).

# Returns
- `best_θ`: Best-fit parameter values.
- `logL`  : logL value corresponding to the best-fit parameters.

# Throws
- `ArgumentError`: If `optimizer` is empty.
"""
function get_best_fit_parameters(optimizer::Vector{<:NamedTuple})
   if isempty(optimizer)
      throw(ArgumentError("No optimizer runs in `optimizer`."))
   end
   best_run = optimizer[argmax([r.f for r in optimizer])]
   return best_run.θ, best_run.f
end


"""
    print_best_fit_model(chains::Array{Float64, 3}, logL::Matrix{Float64};
                         free_parameter_names::Vector{Tuple{Symbol, Symbol}},
                         burn_in::Real = 0.2,
                         thin::Int64      = 1,
                         io::IO           = stdout)
Print the best-fit parameters from the MCMC results along with their [-1σ, +1σ] and [-2σ, +2σ] 
ranges in a table. The ranges are given relative to the best-fit value.

# Arguments
- `chains`: The MCMC chains containing the sampled parameter values. The dimensions should be 
   (n_steps, n_chains, n_parameters).
- `logL`  : The logL values corresponding to each sample in the MCMC chains. The dimensions should 
   be (n_steps, n_chains).

# Keyword Arguments
- `free_parameter_names`: (Required) `(owner, parameter)` names of the free parameters, in the same 
   order as the chains, e.g. from [`free_parameter_names`](@ref)`(model)`.
- `burn_in = 0.2`       : The fraction of MCMC chains to discard as burn-in.
- `thin    = 1`         : The thinning factor to apply to the MCMC chains while calculating the ranges.
- `io      = stdout`    : Where to print the table.

# Returns
- `nothing`
"""
function print_best_fit_model(chains::Array{Float64, 3}, logL::Matrix{Float64};
                              free_parameter_names::Vector{Tuple{Symbol, Symbol}},
                              burn_in::Real = 0.2,
                              thin::Int64      = 1,
                              io::IO           = stdout)
   n_params = size(chains, 3)
   if length(free_parameter_names) != n_params
      throw(ArgumentError("got $(length(free_parameter_names)) parameter names for $n_params " *
                          "parameters in the chains"))
   end

   # Best-fit, 1σ and 2σ ranges
   best_θ, _ = get_best_fit_parameters(chains, logL; burn_in)
   lower_err,  upper_err  = _quantile_errors(chains, best_θ, 0.1587, 0.8413; burn_in, thin)
   lower_err2, upper_err2 = _quantile_errors(chains, best_θ, 0.0228, 0.9772; burn_in, thin)


   # Header
   header = @sprintf("| %-8s | %-10s | %-12s |   %-18s |   %-18s |", 
                     "Owner", "parameter", "Best-fit", "[-1σ, +1σ]", "[-2σ, +2σ]")
   rule = "-"^length(header)
   println(io, rule)
   println(io, header)
   println(io, rule)
   
   # One row per parameter
   for i in 1:n_params
      owner, child = string.(free_parameter_names[i])
      @printf(io, "| %-8s | %-10s | %-12.4f | [%+6.3f, %+6.3f]%-4s | [%+6.3f, %+6.3f]%-4s |\n", 
              owner, child, best_θ[i], lower_err[i], upper_err[i], "", lower_err2[i], upper_err2[i], "")
   end
   println(io, rule)
   return nothing
end


"""
    get_logL(model::ModelConfig, θ::Vector{<:Real}; 
             scheme::Symbol) --> Float64
Calculate the log-likelihood of the free-parameter values `θ` in a given plane, independently of
the plane (`model.sampler.scheme`) used for the fit. This makes it possible, e.g., to check how well
a source-plane best fit reproduces the observed image positions.

# Arguments
- `model`: The lens model configuration used for the fit (from [`read_input`](@ref)).
- `θ`    : Values of the free parameters, in the same order as the chains (e.g., the best-fit 
   parameters from [`get_best_fit_parameters`](@ref)).

# Keyword Arguments
- `scheme`: (Required) Sampling scheme used to compute the log-likelihood: `:SourcePlane`, 
   `:ImagePlane_fast`, or `:ImagePlane` (same names as `sampling.scheme` in the input YAML).

# Returns
- `logL`: Log-likelihood of `θ` in the requested plane.
"""
function get_logL(model::ModelConfig, θ::Vector{<:Real}; scheme::Symbol)
   # Number of free parameters must match
   n_free = length(free_parameter_names(model))
   if length(θ) != n_free
      throw(ArgumentError("got $(length(θ)) parameter values for $n_free free parameters"))
   end

   # Fixed parameter values
   param_ref = Dict(p.key => p.refer for p in model.parameters)

   return LensModelFit.log_likelihood(model, θ, param_ref, scheme)
end

# --------------------------------------------------------------------------------------------------
# Calculate RMS for the best-fit model
# --------------------------------------------------------------------------------------------------
function _best_rms(model::ModelConfig, lens::Lenses.AbstractLens, adis::Vector{<:Real}; method::Symbol = :contour)
   # Make sure the method is either :contour or :adaptive (before the costly deflection)
   if !(method === :contour || method === :adaptive)
      throw(ArgumentError("Unknown method `:$method`; use `:contour` or `:adaptive`."))
   end

   # Generate grid
   FOV = model.observation.FOV
   pixel_scale = model.observation.pixel_scale
   x_grid, y_grid = Lenses.get_meshgrid(0.5 * FOV[1], 0.5 * FOV[2], pixel_scale)

   # Deflection on the grid, computed once and used for every knot
   αx_grid, αy_grid = Lenses.get_deflection(lens, x_grid, y_grid)

   # Calculate deformation at all image positions
   αx_all, αy_all = LensModelUtils.lens_quantities_def(model, lens)
   A_all          = LensModelUtils.lens_quantities_jac(model, lens)

   # Identity tuple
   I4 = (1.0, 0.0, 0.0, 1.0)

   # Global RMS and image count variables
   global_sq_dist = 0.0
   global_count = 0
   n_missing = 0
   distances = Vector{Vector{Float64}}()

   # Helper for column padding
   col(txt, width) = rpad(string(txt), width)

   # Print Header
   # Table Header
   header_line = "-"^72
   knot_sep  = "             " * "-"^59
   println(header_line)
   println("| ", col("Source", 10), 
          " | ", col("Knot", 10), 
          " | ", col("Img", 6), 
          " | ", col("Image Dist (arcsec)", 20), 
          " | ", col("Knot RMS", 10), 
          " |")
   println(header_line)

   # Calculate RMS for each image
   sid = 1
   kid = 1
   for src in model.source_config.sources
      # Get angular-diameter distance ratio for this source
      adis_value = adis[sid]
         
      # Generate source id
      src_id = Symbol(:src, sid)
      src_knot = 0
      for knot in src.knots
         # Generate knot id
         knot_id = Symbol(:knot, kid)

         # Update knot counter
         src_knot = src_knot + 1

         # Knot positions and measurement errors
         x  = knot.x
         y  = knot.y
         σx = knot.σx
         σy = knot.σy
         σθ = knot.σθ
         
         # Number of images for this knot
         n = length(x)

         # Deflection vector at the knot positions
         αx = @. adis_value * αx_all[kid]
         αy = @. adis_value * αy_all[kid]

         # Deformation tensor at the knot positions
         A = @. adis_value * A_all[kid]
         for i in eachindex(A)
            @. A[i] = I4[i] - A[i]
         end

         # Individual source positions using broadcasting
         β_ind = @. tuple(x - αx, y - αy)

         # Get weighted source position (Section 4.1 in https://arxiv.org/pdf/astro-ph/0102340)
         β_model, _, _ = Likelihood._weighted_position(β_ind, A, σx, σy, σθ, n)
         βx_model, βy_model = β_model

         # Get image positions
         predicted_image = Lenses.get_image(lens, x_grid, y_grid, αx_grid, αy_grid, adis_value, (βx_model, βy_model);
                                            method = method)

         # Convert predicted to mutable arrays for iterative removal
         pred_x = Float64[p[1] for p in predicted_image]
         pred_y = Float64[p[2] for p in predicted_image]

         # Knot counters
         knot_sq_dist = 0.0
         knot_count = 0

         # Store distances to print after matching is done for the whole knot
         results = []
         knot_dist = fill(NaN, n)
         
         # Matching observed images to predicted images
         for i in 1:n
            if isempty(pred_x)
               push!(results, "MISSING")
               n_missing = n_missing + 1
               continue
            end

            # Calculate distances to all remaining candidates
            dx = @. pred_x .- x[i]
            dy = @. pred_y .- y[i]
            dist_sq = @. dx^2 + dy^2

            # Find the closest predicted image index
            best_idx = argmin(dist_sq)

            d2 = dist_sq[best_idx]
            dist = sqrt(d2)

            # Update global and knot totals
            global_sq_dist += d2
            global_count += 1
            knot_sq_dist += d2
            knot_count += 1

            knot_dist[i] = dist
            push!(results, round(dist, digits=6))

            # Remove this candidate so it can't be matched twice
            deleteat!(pred_x, best_idx)
            deleteat!(pred_y, best_idx)
         end
         
         push!(distances, knot_dist)

         # Calculate RMS for this specific knot
         k_rms = knot_count > 0 ? round(sqrt(knot_sq_dist / knot_count), digits=6) : "N/A"

         # Print image-by-image breakdown
         for (i, d_val) in enumerate(results)
            k_display = (i == 1) ? string(k_rms) : ""
            println("| ", col("src$sid", 10), 
                   " | ", col("knot$src_knot", 10), 
                   " | ", col(i, 6), 
                   " | ", col(d_val, 20), 
                   " | ", col(k_display, 10), 
                   " |"
            )
         end
         println("-"^72)
         kid = kid + 1
      end
      sid = sid + 1
   end

   final_rms = global_count > 0 ? sqrt(global_sq_dist / global_count) : 0.0
   println("| GLOBAL TOTAL RMS: ", col(round(final_rms, digits=6), 50), " |")
   println("-"^72)

   return (rms = final_rms, distances = distances, n_missing = n_missing)
end


"""
    get_best_fit_rms(model::ModelConfig, chains::Array{Float64, 3}, logL::Matrix{Float64}; 
                     burn_in::Real = 0.2)
Calculate the RMS of the best-fit model based on the MCMC results stored in `chains` and `logL`. 
The function prints a table showing the RMS for each knot image, as well as a global total RMS. If 

# Arguments
- `model` : The lens model configuration used for the MCMC fit.
- `chains`: The MCMC chains containing the sampled parameter values. The dimensions should be 
   (n_steps, n_chains, n_parameters).
- `logL`  : The logL values corresponding to each sample in the MCMC chains. The dimensions should 
   be (n_steps, n_chains).

# Keyword Arguments
- `burn_in = 0.2`: The fraction of MCMC chains to discard as burn-in while determining best-fit 
   lens model.

# Returns
- `nothing`: Prints a table to the console with the RMS for each knot image, as well as total RMS.
"""
function get_best_fit_rms(model::ModelConfig, chains::Array{Float64, 3}, logL::Matrix{Float64}; 
                          burn_in::Real = 0.2,
                          method::Symbol   = :contour)
   # Get the best parameters based on maximum logL
   best_θ, _ = get_best_fit_parameters(chains, logL; burn_in=burn_in)

   # Get best-fit model, parameter values and cosmology
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   best_model, pvals, cosmo = _build_sample_model(model, best_θ, param_ref)

   # Get angular-diameter distance ratios
   adis = LensModelUtils.adis_current(model, pvals, cosmo)

   return _best_rms(model, best_model, adis; method = method)
end


function get_best_fit_rms(model::ModelConfig, κ::Matrix{Float64}; method::Symbol = :contour)
   # Pixel lens with the fitted convergence map
   pixels = model.lens_config.pixels
   lens   = Lenses.init_MultiPixelLens(x_c        = pixels.x, 
                                       y_c        = pixels.y, 
                                       kappa      = κ, 
                                       pixel_size = pixels.pixel_scale)

   # Angular-diameter distance ratios at the reference parameters (as in the fit)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   cosmo     = LensModelUtils.current_cosmology(model, param_ref)
   adis      = LensModelUtils.adis_current(model, param_ref, cosmo)

   return _best_rms(model, lens, adis; method = method)
end



# --------------------------------------------------------------------------------------------------
# Get best-fit cosmology
# --------------------------------------------------------------------------------------------------
"""
    get_cosmology(data_jld2::JLD2.JLDFile; 
                  burn_in::Real  = 0.2, 
                  thin::Int64       = 1, 
                  with_errors::Bool = false) --> Cosmology, 
Extract the cosmology corresponding to the best-fit model. If `with_errors=true`, the cosmology is
also constructed for every post-burn-in (thinned) posterior sample, excluding the best-fit sample,
so that uncertainties on cosmology-dependent quantities can be derived from the sample
distribution. Note that the sampled cosmologies only differ from the best-fit one if cosmological
parameters are free in the fit.
 
# Arguments
- `data_jld2::JLD2.JLDFile`: JLD2 data file containing the fit results.
 
# Keyword Arguments
- `burn_in     = 0.2`: The fraction of MCMC chains to discard as burn-in. Set to 0.0 when the
   input file was produced by [`error_models`](@ref), as those samples are already post-burn-in.
- `thin        = 1`: The thinning factor applied (per chain) when selecting posterior samples. 
   Only used when `with_errors=true`.
- `with_errors = false`: If `true`, also return the cosmology for every posterior sample.
 
# Returns
- If `with_errors=false` then only `cosmology` corresponding to the best-fit parameters. However, 
   if `with_errors=true` then both best-fit cosmology and the errors.
"""
function get_cosmology(data_jld2::JLD2.JLDFile;
                       burn_in::Real  = 0.2,
                       thin::Int64       = 1,
                       with_errors::Bool = false)
   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]
 
   # Flatten chains and get best-fit sample
   best_θ, _, flat_chains, sample_idx = _posterior_samples(chains, logL; burn_in=burn_in, thin=thin)
 
   # Get list of parameters for the lens model (sample-independent, build once)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
 
   # Get best-fit cosmology (no lens model needed)
   pvals      = LensModelUtils.param_dict(model, best_θ, param_ref)
   cosmo_best = LensModelUtils.current_cosmology(model, pvals)
 
   if !with_errors
      return cosmo_best
   end
 
   # Construct the cosmology for every remaining posterior sample
   cosmo_samples = Vector{typeof(cosmo_best)}(undef, length(sample_idx))
 
   for (k, i) in enumerate(sample_idx)
      # Replace free parameter values by the i-th sample values
      pvals = LensModelUtils.param_dict(model, flat_chains[i, :], param_ref)
 
      # Construct cosmology for this sample
      cosmo_samples[k] = LensModelUtils.current_cosmology(model, pvals)
   end
 
   return cosmo_best, cosmo_samples
end


# --------------------------------------------------------------------------------------------------
# Get best-fit distance ratio for a source
# --------------------------------------------------------------------------------------------------
"""
    get_adis(data_jld2::JLD2.JLDFile, source_id::Int64; burn_in::Real=0.2)
Calculate the distance ratio a_dis = Dls/Dos of source `source_id` for the best-fit model stored 
in `data_jld2`. If the source redshift (or the distance ratio itself) is a free parameter of the 
fit, or if any cosmological parameter is free, the returned value corresponds to the best-fit 
sample. Otherwise, it is simply the fixed input value.
 
# Arguments
- `data_jld2::JLD2.JLDFile`: JLD2 data file containing the fit results.
- `source_id::Int64`: Index of the source, as ordered in the input file.
 
# Keyword Arguments
- `burn_in::Real=0.2`: The fraction of MCMC chains to discard as burn-in while determining the
   best-fit model. Set to 0.0 when the input file was produced by [`error_models`](@ref), as those
   samples are already post-burn-in.
 
# Returns
- `adis::Float64`: Distance ratio Dls/Dos of the requested source.
"""
function get_adis(data_jld2::JLD2.JLDFile; source_id::Union{Int64, Symbol} = :all,
                                           burn_in::Real                = 0.2)
   # Check if correct source id is given
   if source_id != :all && (typeof(source_id) != Int64)
      throw(ArgumentError("Invalid source_id. Must be :all or an Int64 > 0."))
   end

   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]
 
   # Check that the requested source exists
   n_src = length(model.source_config.sources)
   if source_id != :all && (typeof(source_id) != Int64 || source_id < 1 || source_id > n_src)
      throw(ArgumentError("Invalid source_id. Must be :all or an Int64 between 1 and $n_src."))
   end

   # Get the best parameters based on maximum log-likelihood
   best_θ, _ = get_best_fit_parameters(chains, logL; burn_in=burn_in)
 
   # Best-fit parameter values and cosmology (no lens model needed)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   pvals     = LensModelUtils.param_dict(model, best_θ, param_ref)
   cosmo     = LensModelUtils.current_cosmology(model, pvals)
 
   # Distance ratio for the requested source
   adis = LensModelUtils.adis_current(model, pvals, cosmo)
   if source_id == :all
      return adis
   end
   return [adis[source_id]]
end


# --------------------------------------------------------------------------------------------------
# Get best-fit lens model
# --------------------------------------------------------------------------------------------------
# Internal function: Check if we are using :MaxEnt modelling
function _is_maxent(model::ModelConfig)
   if model.lens_config isa LensModelIO.MaxEntLens
      return true
   end
   return false
end

# Internal function: MultiPixelLens for a convergence map κ on the pixel grid of the MaxEnt fit.
function _build_maxent_model(model::ModelConfig, κ::AbstractMatrix{<:Real})
   pixels = model.lens_config.pixels
   if size(κ) != size(pixels.κ)
      throw(ArgumentError("κ map has size $(size(κ)), but the MaxEnt pixel grid has size $(size(pixels.κ))."))
   end
   return Lenses.init_MultiPixelLens(x_c        = pixels.x,
                                     y_c        = pixels.y,
                                     kappa      = κ,
                                     pixel_size = pixels.pixel_scale)
end

function _maxent_logL(model::ModelConfig, lens::Lenses.AbstractLens)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   cosmo     = LensModelUtils.current_cosmology(model, param_ref)
   adis      = LensModelUtils.adis_current(model, param_ref, cosmo)
 
   αx_all = Vector{Vector{Float64}}()
   αy_all = Vector{Vector{Float64}}()
   A_all  = Vector{NTuple{4, Vector{Float64}}}()
   for src in model.source_config.sources
      for knot in src.knots
         αx, αy        = Lenses.get_deflection(lens, knot.x, knot.y)
         ψxx, ψyy, ψxy = Lenses.get_jacobian(lens, knot.x, knot.y)
         push!(αx_all, αx)
         push!(αy_all, αy)
         push!(A_all, (ψxx, ψxy, ψxy, ψyy))
      end
   end
 
   logL, _, _ = Likelihood.logL_sourceplane(model, adis, αx_all, αy_all, A_all)
   return logL
end

function _maxent_map(model::ModelConfig, optimizer::NamedTuple, run::Union{Symbol, Integer}, run_path::Union{Nothing, String})
   runs   = optimizer.runs
   n_runs = length(runs)
 
   if run === :last
      run_id = n_runs
   elseif run === :best
      run_id = argmax([r.log_likelihood for r in runs])
   elseif run isa Integer
      if !(1 <= run <= n_runs)
         throw(ArgumentError("run = $run is outside the $n_runs MaxEnt runs in this result."))
      end
      run_id = Int64(run)
   else
      throw(ArgumentError("run must be :last, :best or a run number; got $(repr(run))."))
   end
 
   # The final map is stored with the result itself
   if run_id == n_runs
      return optimizer.kappa, run_id
   end
 
   # Earlier runs: per-run files
   if run_path === nothing
      run_path = model.sampler.optimizer.MethodConfig.save_path
   end
   file = joinpath(run_path, "$(model.observation.lens)_MaxEnt_run$(run_id).jld2")
   if !isfile(file)
      throw(ArgumentError("Map of MaxEnt run $run_id not found at $file. Runs other than the last " *
                          "need `save_runs: true`; pass `run_path` if the run files were moved."))
   end
   return JLD2.load(file, "kappa"), run_id
end


"""
    get_best_model(model::ModelConfig, chains::Array{Float64, 3}, logL::Matrix{Float64};
                   burn_in::Real = 0.2)
Get the best-fit lens model based on the MCMC results stored in `chains` and `logL`. The best-fit 
parameters are determined by the maximum log-likelihood in `logL`.

# Arguments
- `model::ModelConfig`: The lens model configuration used for the MCMC fit.
- `chains::Array{Float64, 3}`: The MCMC chains containing the sampled parameter values. The 
   dimensions should be (n_steps, n_chains, n_parameters).
- `logL::Matrix{Float64}`: The log-likelihood values corresponding to each sample in the MCMC chains.
   The dimensions should be (n_steps, n_chains).

# Returns
- `best_model`: Best-fit lens model constructed using the best-fit parameters.
- `logL`: Log-likelihoohood correspodning to best-fit lens model.
"""
function get_best_model(model::ModelConfig, chains::Array{Float64, 3}, logL::Matrix{Float64};
                        burn_in::Real = 0.2)
   # Get best-fit model
   best_θ, best_logL = get_best_fit_parameters(chains, logL; burn_in=burn_in)
   
   # Build best-fit lens model
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   best_model, _, _ = _build_sample_model(model, best_θ, param_ref)
   return best_model, best_logL
end


function get_best_model(model::ModelConfig, optimizer::Vector{@NamedTuple{θ::Vector{Float64}, f::Float64}})
   if isempty(optimizer)
      throw(ArgumentError("No optimizer runs in `optimizer`."))
   end

   # Best converged run (results are stored best-first, but do not rely on the order)
   best_run = optimizer[argmax([r.f for r in optimizer])]

   # Build best-fit lens model
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   best_model, _, _ = _build_sample_model(model, best_run.θ, param_ref)
   return best_model, best_run.f
end

function get_best_model(model::ModelConfig, optimizer::NamedTuple;
                        run::Union{Symbol, Integer}      = :last,
                        run_path::Union{Nothing, String} = nothing)
   # Check of the relevant key exist
   if !haskey(optimizer, :kappa)
      throw(ArgumentError("`optimizer` is not a MaxEnt result (no `kappa` field)."))
   end
   
   κ, _      = _maxent_map(model, optimizer, run, run_path)
   best_model = _build_maxent_model(model, κ)
   return best_model, _maxent_logL(model, best_model)
end

function get_best_model(data_jld2::JLD2.JLDFile; burn_in::Real = 0.2, kwargs...)
   model = data_jld2["model"]
   if _is_maxent(model)
      return get_best_model(model, data_jld2["optimizer"]; kwargs...)
   end
 
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]
   if chains !== nothing && logL !== nothing
      return get_best_model(model, chains, logL; burn_in=burn_in)
   end
 
   optimizer = data_jld2["optimizer"]
   if optimizer === nothing
      error("Neither MCMC chains nor optimizer results in this file.")
   end
   return get_best_model(model, optimizer)
end

function get_best_model(file_name::AbstractString; kwargs...)
   return JLD2.jldopen(file_name, "r") do data_jld2
      get_best_model(data_jld2; kwargs...)
   end
end


# --------------------------------------------------------------------------------------------------
# Get lensing quantities for the best-fit model
# --------------------------------------------------------------------------------------------------
"""
    get_potential(best_model::Lenses.AbstractLens, θx::T, θy::T;
                  reference::NTuple{2, Real} = (0.0, 0.0)) where T <: Union{Real, ROA}
"""
function get_potential(lens_model::Lenses.AbstractLens, θx::T, θy::T; 
                       reference::NTuple{2, Real} = (0.0, 0.0)) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end
   
   if reference[1] == 0.0 && reference[2] == 0.0
      return Lenses.get_potential(lens_model, θx, θy)
   else
      θx_arcsec, θy_arcsec = AstrometricOps.gnomonic_offsets_arcsec(reference[1], reference[2], θx, θy)
      return Lenses.get_potential(lens_model, θx_arcsec, θy_arcsec)
   end
end


"""
    get_potential(data_jld2::JLD2.JLDFile, θx::T, θy::T; 
                  burn_in::Real  = 0.2, 
                  thin::Int64       = 1, 
                  with_errors::Bool = false) where T <: Union{Real, ROA}
Calculate the lensing potential at the given coordinates `(θx, θy)` for the best-fit model. If
`with_errors=true`, the potential is also calculated for every post-burn-in (thinned) posterior
sample, excluding the best-fit sample, so that uncertainties can be derived from the sample
distribution.

# Arguments
- `data_jld2`: JLD2 data file containing the fit results or the best-fit lens model.
- `θx`: x-coordinates (RA in degrees).
- `θy`: y-coordinates (DEC in degrees).

# Keyword Arguments
- `burn_in = 0.2`: The fraction of MCMC chains to discard as burn-in. Set to 0.0 when the
   input file was produced by [`error_models`](@ref), as those samples are already post-burn-in.
- `thin = 1`: The thinning factor applied (per chain) when selecting posterior samples. Only
   used when `with_errors = true`.
- `with_errors = false`: If `true`, also return the potential for every posterior sample.
 
# Returns
- If `with_errors=false`:
   - `ψ_best`: Lensing potential at the input coordinates for the best-fit model.
- If `with_errors=true`:
   - `ψ_best`: Lensing potential at the input coordinates for the best-fit model.
   - `ψ_samples::Vector`: Lensing potential for each posterior sample (best fit excluded), where
      each element has the same shape as `θx`.
"""
function get_potential(data_jld2::JLD2.JLDFile, θx::T, θy::T;
                       burn_in::Real  = 0.2, 
                       thin::Int64       = 1, 
                       with_errors::Bool = false) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end

   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]

   # Get reference position
   RA_REF  = model.observation.reference[1]
   DEC_REF = model.observation.reference[2]

   # Flatten chains and get best-fit sample
   best_θ, _, flat_chains, sample_idx = _posterior_samples(chains, logL; burn_in=burn_in, thin=thin)
 
   # Get list of parameters for the lens model (sample-independent, build once)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
 
   # Build best-fit lens model and calculate its potential
   best_model, _, _ = _build_sample_model(model, best_θ, param_ref)
   ψ_best = get_potential(best_model, θx, θy; reference=(RA_REF, DEC_REF))
 
   if !with_errors
      return ψ_best
   end

   # Calculate the potential for every remaining posterior sample
   ψ_samples = Vector{typeof(ψ_best)}(undef, length(sample_idx))
 
   for (k, i) in enumerate(sample_idx)
      # Build lens model for this sample
      sample_model, _, _ = _build_sample_model(model, flat_chains[i, :], param_ref)
 
      # Calculate potential for this sample
      ψ_samples[k] = get_potential(sample_model, θx, θy; reference=(RA_REF, DEC_REF))
   end
 
   return ψ_best, ψ_samples
end


"""
    get_deflection(best_model::Lenses.AbstractLens, θx::T, θy::T; 
                   reference::NTuple{2, Real}=(0.0, 0.0)) where T <: Union{Real, ROA}
"""
function get_deflection(best_model::Lenses.AbstractLens, θx::T, θy::T; 
                        reference::NTuple{2, Real} = (0.0, 0.0)) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end

   # Convert input coordinates to arcseconds if they are in RA/DEC
   if reference[1] == 0.0 && reference[2] == 0.0
      return Lenses.get_deflection(best_model, θx, θy)
   else
      θx_arcsec, θy_arcsec = AstrometricOps.gnomonic_offsets_arcsec(reference[1], reference[2], θx, θy)
      return Lenses.get_deflection(best_model, θx_arcsec, θy_arcsec)
   end
end


"""
    get_deflection(data_jld2::JLD2.JLDFile, θx::T, θy::T; 
                   burn_in::Real  = 0.2, 
                   thin::Int64       = 1, 
                   with_errors::Bool = false) where T <: Union{Real, ROA}
Calculate the lensing deflection at the given coordinates `(θx, θy)` for the best-fit model. If
`with_errors=true`, the deflection is also calculated for every post-burn-in (thinned) posterior
sample, excluding the best-fit sample, so that uncertainties can be derived from the sample
distribution.
 
# Arguments
- `data_jld2`: JLD2 data file containing the fit results.
- `θx`: x-coordinates (RA in degrees).
- `θy`: y-coordinates (DEC in degrees).
 
# Keyword Arguments
- `burn_in=0.2`: The fraction of MCMC chains to discard as burn-in. Set to 0.0 when the
   input file was produced by [`error_models`](@ref), as those samples are already post-burn-in.
- `thin=1`: The thinning factor applied (per chain) when selecting posterior samples. Only
   used when `with_errors=true`.
- `with_errors=false`: If `true`, also return the deflection for every posterior sample.
 
# Returns
- If `with_errors=false`:
   - `αx`: x-component of the deflection angle (in arcseconds).
   - `αy`: y-component of the deflection angle (in arcseconds).
- If `with_errors=true`:
   - `(αx_best, αy_best)`: Deflection components for the best-fit model.
   - `(αx_samples, αy_samples)`: Vectors with deflection components for each posterior sample
      (best fit excluded), where each element has the same shape as `θx`.
"""
function get_deflection(data_jld2::JLD2.JLDFile, θx::T, θy::T;
                        burn_in::Real  = 0.2, 
                        thin::Int64       = 1, 
                        with_errors::Bool = false) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end

   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]

   # Get reference position
   RA_REF  = model.observation.reference[1]
   DEC_REF = model.observation.reference[2]
 
   # Flatten chains and get best-fit sample
   best_θ, _, flat_chains, sample_idx = _posterior_samples(chains, logL; burn_in=burn_in, thin=thin)
 
   # Get list of parameters for the lens model (sample-independent, build once)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
 
   # Build best-fit lens model and calculate its deflection
   best_model, _, _ = _build_sample_model(model, best_θ, param_ref)
   αx_best, αy_best = get_deflection(best_model, θx, θy; reference=(RA_REF, DEC_REF))
 
   if !with_errors
      return αx_best, αy_best
   end
 
   # Calculate the deflection for every remaining posterior sample
   αx_samples = Vector{typeof(αx_best)}(undef, length(sample_idx))
   αy_samples = Vector{typeof(αy_best)}(undef, length(sample_idx))
 
   for (k, i) in enumerate(sample_idx)
      # Build lens model for this sample
      sample_model, _, _ = _build_sample_model(model, flat_chains[i, :], param_ref)
 
      # Calculate deflection for this sample
      αx_samples[k], αy_samples[k] = get_deflection(sample_model, θx, θy; reference=(RA_REF, DEC_REF))
   end
 
   return (αx_best, αy_best), (αx_samples, αy_samples)
end

"""
    get_jacobian(best_model::Lenses.AbstractLens, θx::T, θy::T; unit::Symbol=:RA_DEC) where T <: Union{Real, ROA}
"""
function get_jacobian(best_model::Lenses.AbstractLens, θx::T, θy::T; 
                      reference::NTuple{2, Real} = (0.0, 0.0)) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end

   # Convert input coordinates to arcseconds if they are in RA/DEC
   if reference[1] == 0.0 && reference[2] == 0.0
      return Lenses.get_jacobian(best_model, θx, θy)
   else
      # Convert RA/DEC to arcseconds relative to the reference position
      θx_arcsec, θy_arcsec = AstrometricOps.gnomonic_offsets_arcsec(reference[1], reference[2], θx, θy)
      return Lenses.get_jacobian(best_model, θx_arcsec, θy_arcsec)
   end
end


"""
    get_jacobian(data_jld2::JLD2.JLDFile, θx::T, θy::T; 
                 burn_in::Real  = 0.2, 
                 thin::Int64       = 1, 
                 with_errors::Bool = false) where T <: Union{Real, ROA}
Calculate the Jacobian (i.e., deformation tensor) at the given coordinates `(θx, θy)` for the
best-fit model. If `with_errors=true`, the Jacobian is also calculated for every post-burn-in
(thinned) posterior sample, excluding the best-fit sample, so that uncertainties can be derived
from the sample distribution.
 
# Arguments
- `data_jld2::JLD2.JLDFile`: JLD2 data file containing the fit results.
- `θx`: x-coordinates (RA in degrees).
- `θy`: y-coordinates (DEC in degrees).
 
# Keyword Arguments
- `burn_in::Real=0.2`: The fraction of MCMC chains to discard as burn-in. Set to 0.0 when the
   input file was produced by [`error_models`](@ref), as those samples are already post-burn-in.
- `thin::Int64=1`: The thinning factor applied (per chain) when selecting posterior samples. Only
   used when `with_errors=true`.
- `with_errors::Bool=false`: If `true`, also return the Jacobian for every posterior sample.
 
# Returns
- If `with_errors=false`:
   - `ψxx`: xx-component of the jacobian.
   - `ψyy`: yy-component of the jacobian.
   - `ψxy`: xy-component of the jacobian.
- If `with_errors=true`:
   - `(ψxx_best, ψyy_best, ψxy_best)`: Jacobian components for the best-fit model.
   - `(ψxx_samples, ψyy_samples, ψxy_samples)`: Vectors with Jacobian components for each
      posterior sample (best fit excluded), where each element has the same shape as `θx`.
"""
function get_jacobian(data_jld2::JLD2.JLDFile, θx::T, θy::T; 
                      burn_in::Real  = 0.2,
                      thin::Int64       = 1,
                      with_errors::Bool = false) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end

   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]

   # Get reference position
   RA_REF  = model.observation.reference[1]
   DEC_REF = model.observation.reference[2]
 
   # Flatten chains and get best-fit sample
   best_θ, _, flat_chains, sample_idx = _posterior_samples(chains, logL; burn_in=burn_in, thin=thin)
 
   # Get list of parameters for the lens model (sample-independent, build once)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
 
   # Build best-fit lens model and calculate its Jacobian
   best_model, _, _ = _build_sample_model(model, best_θ, param_ref)
   ψxx_best, ψyy_best, ψxy_best = get_jacobian(best_model, θx, θy; reference=(RA_REF, DEC_REF))
 
   if !with_errors
      return ψxx_best, ψyy_best, ψxy_best
   end
 
   # Calculate the Jacobian for every remaining posterior sample
   ψxx_samples = Vector{typeof(ψxx_best)}(undef, length(sample_idx))
   ψyy_samples = Vector{typeof(ψyy_best)}(undef, length(sample_idx))
   ψxy_samples = Vector{typeof(ψxy_best)}(undef, length(sample_idx))
 
   for (k, i) in enumerate(sample_idx)
      # Build lens model for this sample
      sample_model, _, _ = _build_sample_model(model, flat_chains[i, :], param_ref)
 
      # Calculate Jacobian for this sample
      ψxx_samples[k], ψyy_samples[k], ψxy_samples[k] = get_jacobian(sample_model, θx, θy; reference=(RA_REF, DEC_REF))
   end
 
   return (ψxx_best, ψyy_best, ψxy_best), (ψxx_samples, ψyy_samples, ψxy_samples)
end


"""
    get_magnification_image(best_model::Lenses.AbstractLens, θx::T, θy::T, adis::Real; 
                            reference::NTuple{2, Real} = (0.0, 0.0)) where T <: Union{Real, ROA}
"""
function get_magnification_image(best_model::Lenses.AbstractLens, θx::T, θy::T, adis::Real; 
                                 reference::NTuple{2, Real} = (0.0, 0.0)) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end

   # Convert input coordinates to arcseconds if they are in RA/DEC
   if reference[1] == 0.0 && reference[2] == 0.0
      return Lenses.get_magnification_image(best_model, θx, θy, adis)
   else
      # Convert RA/DEC to arcseconds relative to the reference position
      θx_arcsec, θy_arcsec = AstrometricOps.gnomonic_offsets_arcsec(reference[1], reference[2], θx, θy)
      return Lenses.get_magnification_image(best_model, θx_arcsec, θy_arcsec, adis)
   end
end


"""
    get_magnification_image(data_jld2::JLD2.JLDFile, θx::T, θy::T, z_s::Real; 
                            burn_in::Real  = 0.2, 
                            thin::Int64       = 1, 
                            with_errors::Bool = false) where T <: Union{RV, ROA}
Calculate the magnification at the given coordinates `(θx, θy)` for a source at redshift `z_s`
using the best-fit model. If `with_errors=true`, the magnification is also calculated for every
post-burn-in (thinned) posterior sample, excluding the best-fit sample, so that uncertainties can
be derived from the sample distribution.
 
Since the magnification depends on the angular-diameter distance ratio `D_ls/D_os`, both the lens
model and the cosmology are rebuilt from the same parameter vector for every posterior sample.
This preserves the correlations between lens and cosmological parameters in the posterior.
 
# Arguments
- `data_jld2::JLD2.JLDFile`: JLD2 data file containing the fit results.
- `θx`: x-coordinates (RA in degrees).
- `θy`: y-coordinates (DEC in degrees).
- `z_s::Float64`: Source redshift.
 
# Keyword Arguments
- `burn_in::Real=0.2`: The fraction of MCMC chains to discard as burn-in. Set to 0.0 when the
   input file was produced by [`error_models`](@ref), as those samples are already post-burn-in.
- `thin::Int64=1`: The thinning factor applied (per chain) when selecting posterior samples. Only
   used when `with_errors=true`.
- `with_errors::Bool=false`: If `true`, also return the magnification for every posterior sample.
 
# Returns
- If `with_errors=false`:
   - `μ_best`: Magnification at the input coordinates for the best-fit model.
- If `with_errors=true`:
   - `μ_best`: Magnification at the input coordinates for the best-fit model.
   - `μ_samples::Vector`: Magnification for each posterior sample (best fit excluded), where each
      element has the same shape as `θx`.
"""
function get_magnification_image(data_jld2::JLD2.JLDFile, θx::T, θy::T, z_s::Real;
                                 burn_in::Real  = 0.2,
                                 thin::Int64       = 1,
                                 with_errors::Bool = false) where T <: Union{Real, ROA}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end
 
   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]
 
   # Get lens redshift and reference position
   z_d     = model.observation.z_d
   RA_REF  = model.observation.reference[1]
   DEC_REF = model.observation.reference[2]
 
   # Flatten chains and get best-fit sample
   best_θ, _, flat_chains, sample_idx = _posterior_samples(chains, logL; burn_in=burn_in, thin=thin)
 
   # Get list of parameters for the lens model (sample-independent, build once)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
 
   # Build best-fit lens model and cosmology from the same parameter vector
   best_model, _, cosmo = _build_sample_model(model, best_θ, param_ref)
 
   # Angular-diameter distance ratio for the best-fit cosmology
   Dls  = Cosmology.angular_diameter_distance(cosmo, z_d, z_s)
   Dos  = Cosmology.angular_diameter_distance(cosmo, 0.0, z_s)
   adis = Dls / Dos
 
   # Calculate magnification for the best-fit model
   μ_best = get_magnification_image(best_model, θx, θy, adis; reference=(RA_REF, DEC_REF))
 
   if !with_errors
      return μ_best
   end
 
   # Calculate the magnification for every remaining posterior sample
   μ_samples = Vector{typeof(μ_best)}(undef, length(sample_idx))
 
   for (k, i) in enumerate(sample_idx)
      # Build lens model and cosmology for this sample (from the same parameter vector)
      sample_model, _, cosmo_i = _build_sample_model(model, flat_chains[i, :], param_ref)
 
      # Angular-diameter distance ratio for this sample's cosmology
      Dls_i  = Cosmology.angular_diameter_distance(cosmo_i, z_d, z_s)
      Dos_i  = Cosmology.angular_diameter_distance(cosmo_i, 0.0, z_s)
      adis_i = Dls_i / Dos_i
 
      # Calculate magnification for this sample
      μ_samples[k] = get_magnification_image(sample_model, θx, θy, adis_i; reference=(RA_REF, DEC_REF))
   end
 
   return μ_best, μ_samples
end


"""
    get_source_position(data_jld2::JLD2.JLDFile, source_id::Int64, knot_id; 
                        burn_in::Real = 0.2, 
                        unit::Symbol     = :arcsec)
Calculate the weighted source position of knot `knot_id` of source `source_id` for the best-fit 
lens model stored in `data_jld2`.

# Arguments
- `data_jld2::JLD2.JLDFile`: JLD2 data file containing the fit results.
- `source_id::Int64`: Index of the source, as ordered in the input file.
- `knot_id::Int64`: Index of the knot within that source, as ordered in the input file.

# Keyword Arguments
- `burn_in::Real=0.2`: The fraction of MCMC chains to discard as burn-in while determining the
   best-fit lens model. Set to 0.0 when the input file was produced by [`error_models`](@ref), as
   those samples are already post-burn-in.
- `unit::Symbol=:arcsec`: Unit of the returned source position.
   - `:arcsec`: Arcseconds relative to the reference position of the model.
   - `:RA_DEC`: RA/Dec in degrees.

# Returns
- `β::NTuple{2, Float64}`: Weighted source position of the requested knot.
"""
function get_source_position(data_jld2::JLD2.JLDFile; source_id::Union{Symbol, Int64} = :all, 
                                                      knot_id::Union{Symbol, Int64}   = :all, 
                                                      burn_in::Real                = 0.2, 
                                                      unit::Symbol                    = :arcsec)
   # Everything that can be checked without the file is checked before the file is opened, so that
   # a mistyped argument does not cost a model build first
   if unit != :arcsec && unit != :RA_DEC
      throw(ArgumentError("Invalid unit. Supported units are :arcsec and :RA_DEC."))
   end

   if source_id isa Symbol && source_id !== :all
      throw(ArgumentError("Invalid source_id. Must be :all or an Int64; got :$(source_id)."))
   end
 
   if knot_id isa Symbol && knot_id !== :all
      throw(ArgumentError("Invalid knot_id. Must be :all or an Int64; got :$(knot_id)."))
   end

   if source_id === :all && knot_id isa Int64
      throw(ArgumentError("knot_id must be :all when source_id is :all, since knot indices are " *
                          "local to a source and knot $(knot_id) on its own identifies nothing."))
   end

   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]

   # Check that the requested source and knot exist
   sources = model.source_config.sources
   if source_id isa Int64 && (source_id < 1 || source_id > length(sources))
      throw(ArgumentError("Invalid source_id. The model has $(length(sources)) source(s)."))
   end

   if source_id isa Int64 && knot_id isa Int64
      n_knot = length(sources[source_id].knots)
      if knot_id < 1 || knot_id > n_knot
         throw(ArgumentError("Invalid knot_id. Source $source_id has $(n_knot) knot(s)."))
      end
   end

   # Reference position (RA, Dec): needed for sky coordinate conversion
   if unit == :RA_DEC
      RA_REF  = model.observation.reference[1]
      DEC_REF = model.observation.reference[2]
   end

   # Get the best parameters based on maximum log-likelihood
   best_θ, _ = get_best_fit_parameters(chains, logL; burn_in=burn_in)
 
   # Build the best-fit lens model, parameter values and cosmology
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   best_model, pvals, cosmo = _build_sample_model(model, best_θ, param_ref)

   # Angular-diameter distance ratio for the all sources
   adis = LensModelUtils.adis_current(model, pvals, cosmo)

   # Walk the requested (source, knot) pairs once, collecting a flat table.  Every return shape is
   # built from this, so the positions themselves are computed in exactly one place
   src_range = source_id === :all ? (1:length(sources)) : (source_id:source_id)
   n_row = sum(knot_id === :all ? length(sources[s].knots) : 1 for s in src_range)
   
   β_table = Matrix{Float64}(undef, n_row, 4)
   row = 1
   for s in src_range
      knots   = sources[s].knots
      if knot_id === :all
         k_range = (1:length(knots))
      else
         k_range = (knot_id:knot_id)
      end

      for k in k_range
         β_knot = _get_source_position(best_model, knots[k], adis[s])
         if unit == :RA_DEC
            β_knot = AstrometricOps.gnomonic_offsets_radec(RA_REF, DEC_REF, β_knot[1], β_knot[2])
         end
         β_table[row, 1] = s
         β_table[row, 2] = k
         β_table[row, 3] = β_knot[1]
         β_table[row, 4] = β_knot[2]
         row = row + 1
      end
   end
   return β_table
end


"""
    predict_image(jld2_file::JLD2.JLDFile, θx::Union{Real, Vector{<:Real}}, θy::Union{Real, Vector{<:Real}}, z_s::Real; 
                  unit::Symbol  = :RA_DEC,
                  burn_in::Real = 0.2)
Predict counter-image positions, magnifications and time delays based on the best-fit lens model.
The function can take either a single observed image or multiple observed images of the same system.
If multiple images are provided then the function will calculate the barycentric source position and
then predict the counter-image positions, magnifications and time delays.

# Arguments
- `data_jld2::JLD2.JLDFile`: JLD2 data file containing the fit results.
- `θx`: x-coordinate(s) of the observed image position(s).
- `θy`: y-coordinate(s) of the observed image position(s).
- `z_s::Real`: Source redshift.

# Keyword Arguments
- `unit = :RA_DEC`: Unit of the input coordinates. 
   - `:RA_DEC`: (θx, θy) are assumed to be in RA/DEC (in degrees).
   - `:arcsec`: (θx, θy) are assumed to be in arcseconds.
- `burn_in = 0.2` : The fraction of MCMC chains to discard as burn-in (default: 0.2). 

# Returns
- `nothing`: Prints the counter-image positions, magnifications and time delays in a table format.
   The table is sorted based on the time delay and at the end also contains the best-fit model 
   predicted source position.
"""
function predict_image(data_jld2::JLD2.JLDFile, θx::Union{Real, Vector{<:Real}}, θy::Union{Real, Vector{<:Real}}, z_s::Real; 
                       unit::Symbol  = :RA_DEC,
                       burn_in::Real = 0.2) where T <: Union{Real, Vector{<:Real}}
   # Check if the input coordinates are of the same size
   if size(θx) != size(θy)
      throw(ArgumentError("Input coordinates must be of the same size."))
   end

   # Load the model, chains and logL from the input file
   model  = data_jld2["model"]
   chains = data_jld2["chains"]
   logL   = data_jld2["logL"]

   # Get best-fit lens model
   best_model, _ = get_best_model(model, chains, logL; burn_in=burn_in)

   # Construct grid
   FOV = model.observation.FOV
   pixel_scale = model.observation.pixel_scale
   x_grid, y_grid = Lenses.get_meshgrid(0.5 * FOV[1], 0.5 * FOV[2], pixel_scale)

   # Get (best-fit) cosmology
   best_θ, _ = get_best_fit_parameters(chains, logL; burn_in=burn_in)
   param_ref = Dict(p.key => p.refer for p in model.parameters)
   pvals     = LensModelUtils.param_dict(model, best_θ, param_ref)
   cosmo     = LensModelUtils.current_cosmology(model, pvals)
      
   # ADDs
   z_d = model.observation.z_d
   Dol = Cosmology.angular_diameter_distance(cosmo, 0.0, z_d)
   Dls = Cosmology.angular_diameter_distance(cosmo, z_d, z_s)
   Dos = Cosmology.angular_diameter_distance(cosmo, 0.0, z_s)
   adis = Dls / Dos

   # Get reference position and pixel scale from the model
   RA_REF  = model.observation.reference[1]
   DEC_REF = model.observation.reference[2]

   # Convert input coordinates to arcseconds if they are in RA/DEC
   if unit == :RA_DEC
      # Convert RA/DEC to arcseconds relative to the reference position
      θx_arcsec, θy_arcsec = AstrometricOps.gnomonic_offsets_arcsec(RA_REF, DEC_REF, θx, θy)
   elseif unit == :arcsec
      θx_arcsec, θy_arcsec = Float64.(θx), Float64.(θy)
   else
      throw(ArgumentError("Invalid unit. Supported units are :RA_DEC and :arcsec."))
   end

   # Number of observed images
   n_obs = length(θx_arcsec)
   if n_obs > 1
      # Get deflection at the image positions
      αx, αy        = Lenses.get_deflection(best_model, θx_arcsec, θy_arcsec)
      ψxx, ψyy, ψxy = Lenses.get_jacobian(best_model, θx_arcsec, θy_arcsec)
      
      # Individual image source positions
      β_ind = @. tuple(θx_arcsec - adis * αx, θy_arcsec - adis * αy)

      # Jacobian of the lens mapping, A = I - adis * ψ_ij (ordered as xx, xy, yx, yy)
      A = (1.0 .- adis .* ψxx, -adis .* ψxy, -adis .* ψxy, 1.0 .- adis .* ψyy)

      # Weighted source position (same weights as the fit, with equal circular errors)
      β_model, _, _ = Likelihood._weighted_position(β_ind, A, ones(n_obs), ones(n_obs), zeros(n_obs), n_obs)
      βx_model, βy_model = β_model
   else
      αx, αy = Lenses.get_deflection(best_model, θx_arcsec[1], θy_arcsec[1])
      βx_model = θx_arcsec[1] - adis * αx
      βy_model = θy_arcsec[1] - adis * αy
   end

   # Get predicted image positions
   pred_image = Lenses.get_image(best_model, x_grid, y_grid, adis, (βx_model, βy_model))

   # No image inside the field of view
   if isempty(pred_image)
      @warn "predict_image: no image found for source position ($βx_model, $βy_model) inside the field of view."
      return nothing
   end

   # Convert predicted image positions in (RA, DEC) if input is in (RA, DEC)
   if unit == :RA_DEC
      pred_image_RADEC = AstrometricOps.gnomonic_offsets_radec(RA_REF, DEC_REF, first.(pred_image), last.(pred_image))
   end

   # Get magnification at image positions
   mu = Lenses.get_magnification_image(best_model, first.(pred_image), last.(pred_image), adis)

   # Get time delay for image positions (in days)
   td = Lenses.get_time_delay(best_model, first.(pred_image), last.(pred_image), adis, z_d, Dol, (βx_model, βy_model))
   td .= (td .- minimum(td)) ./ DAY2SECOND

   # Stack image position, mu and time delay and sort based on time delay
   if unit == :RA_DEC
      sorted_images = sortslices([pred_image_RADEC pred_image_RADEC mu td], dims=1, by=x->x[4])
   elseif unit == :arcsec
      sorted_images = sortslices([first.(pred_image) last.(pred_image) mu td], dims=1, by=x->x[4])
   end

   # Define and print table Header
   if unit == :RA_DEC
      header = @sprintf("| %-5s | %-12s | %-12s | %-10s | %-10s", "Img", "RA", "Dec", "mu (μ)", "Time delay (days) |")
   elseif unit == :arcsec
      header = @sprintf("| %-5s | %-12s | %-12s | %-10s | %-10s", "Img", "x", "y", "mu (μ)", "Time delay (days) |")
   end
   println("-"^length(header))
   println(header)
   println("-"^length(header))

   # Print images and their details
   for i in 1:length(pred_image)
      @printf("| %-5d | %-12.6f | %-12.6f | %-10.4f | %-17.4f |\n", 
              i, sorted_images[i, 1], sorted_images[i, 2], sorted_images[i, 3], sorted_images[i, 4])
   end
   
   # Print model predicted source position
   if unit == :RA_DEC
      # Convert arcseconds to RA/DEC
      βx_model, βy_model = AstrometricOps.gnomonic_offsets_radec(RA_REF, DEC_REF, βx_model, βy_model)
   end
   println("-"^length(header))
   content = @sprintf("(βx_model, βy_model) = (%3.6f, %3.6f)", βx_model, βy_model)
   @printf("| %-68s |\n", content)
   println("-"^length(header))

   return nothing
end


# --------------------------------------------------------------------------------------------------
# Save best-fit lensing quantities to FITS files
# --------------------------------------------------------------------------------------------------
function _write_fits_header!(header::ImageHDU, model::ModelConfig;
                             date::Union{Nothing, Date} = nothing, time::Union{Nothing, Time} = nothing)
   # Add coordinate projection type
   write_key(header, "CTYPE1", "RA---TAN", "RA coordinate type")
   write_key(header, "CTYPE2", "DEC--TAN", "DEC coordinate type")

   # Add reference position
   RA_REF = model.observation.reference[1]
   DEC_REF = model.observation.reference[2]
   if RA_REF == 0.0 && DEC_REF == 0.0
      @warn "Reference position is (0.0, 0.0). Are you sure?"
   end
   write_key(header, "CRVAL1",  RA_REF, "RA reference value")
   write_key(header, "CRVAL2", DEC_REF, "DEC reference value")
   
   # Add reference pixel
   PIXEL_SCALE = model.observation.pixel_scale
   CRPIX1 = 0.5 * model.observation.FOV[1] / PIXEL_SCALE + 1.0
   CRPIX2 = 0.5 * model.observation.FOV[2] / PIXEL_SCALE + 1.0
   write_key(header, "CRPIX1", CRPIX1, "Reference pixel in x-direction")
   write_key(header, "CRPIX2", CRPIX2, "Reference pixel in y-direction")
   
   # Add pixel scale
   write_key(header, "CDELT1", -PIXEL_SCALE / 3600.0, "Pixel scale in RA (degrees)")
   write_key(header, "CDELT2", +PIXEL_SCALE / 3600.0, "Pixel scale in DEC (degrees)")
   
   # Comments
   write_key(header, "MODELER", model.observation.modeler, "Modeler name")
   write_key(header, "LENS", model.observation.lens, "Lens name")
   write_key(header, "Z_D", model.observation.z_d, "Lens redshift")
   if date !== nothing
      write_key(header, "DATE", string(date), "Date of fit (UTC)")
   end
   if time !== nothing
      write_key(header, "TIME", string(time), "Time of fit (UTC)")
   end
   return nothing
end

# FITS files written by `save_best_fits`, per lensing quantity
const BEST_FIT_FILES = (potential  = ["potential.fits"],
                        deflection = ["alpha_x.fits", "alpha_y.fits"],
                        kappa      = ["kappa.fits"],
                        gamma      = ["gamma1.fits", "gamma2.fits"])

# Write a single FITS image with the standard LensFactory header
function _write_best_fit_fits(path::String, data::AbstractMatrix, model::ModelConfig; date, time)
   f = FITS(path, "w")
   try
      write(f, data)
      _write_fits_header!(f[1], model; date, time)
   finally
      close(f)
   end
   return path
end

"""
    save_best_fits(file_name::String; 
                   out_dir::String       = ".",
                   burn_in::Real      = 0.2,
                   save_potential::Bool  = true, 
                   save_deflection::Bool = true, 
                   save_kappa::Bool      = true, 
                   save_gamma::Bool      = true)
Save fits files for the best-fit model stored in `file_name`. The best fit is taken from the MaxEnt
map for a MaxEnt fit, otherwise from the MCMC chains if present, otherwise from the best optimizer
run. The user can choose which lensing quantities to save by setting the corresponding boolean flags.

# Arguments
- `file_name`: Path to the JLD2 file containing the MCMC results

# Keyword Arguments
- `out_dir          = . ` : Directory to write the FITS files to
- `burn_in         = 0.2` : Fraction of MCMC steps to discard (ignored without chains)
- `save_potential  = true`: Whether to save the lensing potential as **potential.fits**
- `save_deflection = true`: Whether to save the deflection angles as **alpha\\_x.fits** and **alpha\\_y.fits**
- `save_kappa      = true`: Whether to save the convergence map as **kappa.fits**
- `save_gamma      = true`: Whether to save the shear maps as **gamma1.fits** and **gamma2.fits**

# Returns
- `Vector{String}`: Paths of the FITS files written to disk
"""
function save_best_fits(data_jld2::JLD2.JLDFile;
                        out_dir::String       = ".",
                        burn_in::Real      = 0.2,
                        save_potential::Bool  = true,
                        save_deflection::Bool = true, 
                        save_kappa::Bool      = true, 
                        save_gamma::Bool      = true)

   # Load the chains and logL from the file
   model  = data_jld2["model"]
   date   = data_jld2["Date"]
   time   = data_jld2["Time"]

   # Get best-fit model
   best_model, _ = get_best_model(data_jld2; burn_in=burn_in)

   # Generate grid
   FOV = model.observation.FOV
   pixel_scale = model.observation.pixel_scale
   x_grid, y_grid = Lenses.get_meshgrid(0.5 * FOV[1], 0.5 * FOV[2], pixel_scale)

   # Output directory
   mkpath(out_dir)
   out(name) = joinpath(out_dir, name)
   written = String[]
   
   # Lensing potential
   if save_potential
      ψ = Lenses.get_potential(best_model, x_grid, y_grid)
      push!(written, _write_best_fit_fits(out("potential.fits"), ψ, model; date, time))
   end
   
   # Deflection vector
   if save_deflection
      ψx, ψy = Lenses.get_deflection(best_model, x_grid, y_grid)
      push!(written, _write_best_fit_fits(out("alpha_x.fits"), ψx, model; date, time))
      push!(written, _write_best_fit_fits(out("alpha_y.fits"), ψy, model; date, time))
   end

   # Convergence and shear
   if save_kappa || save_gamma
      ψxx, ψyy, ψxy = Lenses.get_jacobian(best_model, x_grid, y_grid)

      if save_kappa
         κ = @. 0.5 * (ψxx + ψyy)
         push!(written, _write_best_fit_fits(out("kappa.fits"), κ, model; date, time))
      end

      if save_gamma
         γ1 = @. 0.5 * (ψxx - ψyy)
         push!(written, _write_best_fit_fits(out("gamma1.fits"), γ1,  model; date, time))
         push!(written, _write_best_fit_fits(out("gamma2.fits"), ψxy, model; date, time))
      end
   end
   return written
end

function save_best_fits(file_name::String; kwargs...)
   jldopen(file_name, "r") do data_jld2
      save_best_fits(data_jld2; kwargs...)
   end
end


# --------------------------------------------------------------------------------------------------
# Extract posterior samples and best-fit from MCMC chain → JLD2
# --------------------------------------------------------------------------------------------------
"""
    error_models(data_jld2::JLD2.JLDFile; 
                 n_samples:: Int64 = 1000,
                 burn_in::Real  = 0.2,
                 out_file::String  = "")
Extracts posterior samples and best-fit values from the MCMC chains stored in a JLD2 file.

# Arguments
- `data_jld2::JLD2.JLDFile`: Path to the JLD2 file containing the MCMC results.

# Keyword Arguments
- `n_samples = 1000`: The number of posterior samples to extract.
- `burn_in   = 0.2`: The fraction of MCMC steps to discard as burn-in (default: 20%).
- `out_file  = ""`: Optional path to save the extracted posterior samples and best-fit values 
                           to a new JLD2 file. If empty, the file will be named 
                           `"err_post_<Date>_<Time>.jld2"`.

# Returns
- `nothing`: Saves error models in a JLD2 file.
"""
function error_models(data_jld2::JLD2.JLDFile; 
                      n_samples:: Int64 = 1000,
                      burn_in::Real  = 0.2,
                      out_file::String  = "")
   # Load data from the JLD2 file
   Date   = data_jld2["Date"]
   Time   = data_jld2["Time"]
   model  = data_jld2["model"]
   chains = data_jld2["chains"]  # (n_steps, n_chains, n_params)
   logL   = data_jld2["logL"]    # (n_steps, n_chains)

   n_steps, n_chains, n_params = size(chains)

   # Discard burn-in
   start_idx     = _burn_in_start(n_steps, burn_in)
   post_chains = chains[start_idx:end, :, :]   # (post_steps, n_chains, n_params)
   post_logL   = logL[start_idx:end, :]        # (post_steps, n_chains)

   # Flatten across all chains
   flat_chains = reshape(post_chains, :, n_params)
   flat_logL   = vec(post_logL)
   total_draws = size(flat_chains, 1)

   # Unlikely but warn if the asked samples is larger than chain size
   if n_samples > total_draws - 1
      @warn "Requested $n_samples samples but only $total_draws post-burn-in samples " *
            "are available. Saving all $total_draws."
      n_samples = total_draws - 1
   end

   # Best-fit
   best_idx = argmax(flat_logL)
   best_fit = flat_chains[best_idx, :]

   # Random draw without replacement
   other_idx = setdiff(1:total_draws, best_idx)
   draw_idx = sort(vcat(best_idx, StatsBase.sample(other_idx, n_samples; replace=false)))
   
   # Keep the same layout as the input: a single chain
   out_chains = reshape(flat_chains[draw_idx, :], n_samples + 1, 1, n_params)  # (n_samples + 1, 1, n_params)
   out_logL   = reshape(flat_logL[draw_idx],      n_samples + 1, 1)            # (n_samples + 1, 1)

   # Default output file
   if isempty(out_file)
      out_file = "$(model.observation.lens)_$(data_jld2["Date"])_samples.jld2"
   end
 
   # Save to JLD2 
   jldsave(out_file;
           Date   = Date,
           Time   = Time,
           model  = model,
           chains = out_chains,
           logL   = out_logL)
   return nothing
end


# --------------------------------------------------------------------------------------------------
# Model comparison diagnostics
# --------------------------------------------------------------------------------------------------
"""
    get_AIC(model::ModelConfig, chains::Array{Float64,3}, logL::Matrix{Float64};
            burn_in::Real = 0.2)
Compute the Akaike Information Criterion (AIC) for a fitted LensFactory model.
```math
   \\rm{AIC} = -2 \\ln L + 2 k
```
# Arguments
- `model`   : ModelConfig from `read_input`
- `logL`    : Log-likelihood matrix of shape (n_steps, n_chains) from `fit_model`

# Keyword Arguments
- `burn_in` : Fraction of chain to discard as burn-in

# Returns
- `Float64`: The AIC value for the model.
"""
function get_AIC(model::ModelConfig, logL::Matrix{Float64}; burn_in::Real = 0.2)
   # Get total number of free parameters
   k = length(free_parameter_names(model))

   n_steps     = size(logL, 1)
   start_idx   = _burn_in_start(n_steps, burn_in)
   burnin_logL = logL[start_idx:end, :]
   best_logL   = maximum(burnin_logL)

   return -2.0 * best_logL + 2.0 * k
end

"""
    get_BIC(model::ModelConfig, chains::Array{Float64,3}, logL::Matrix{Float64}, n_data::Int; 
            burn_in::Real = 0.2)
Compute the Bayesian Information Criterion (BIC) for a fitted LensFactory model.
```math
   \\rm{BIC} = -2 \\ln L + k \\ln(n)
```

# Arguments
- `model`   : ModelConfig from `read_input`
- `logL`    : Log-likelihood matrix of shape (n_steps, n_chains) from `fit_model`
- `n_data`  : Total number of observed constraints
- `burn_in` : Fraction of chain to discard as burn-in (default 0.2)
"""
function get_BIC(model::ModelConfig, logL::Matrix{Float64}, n_data::Int; burn_in::Real = 0.2)
   # Get total number of free parameters
   k = length(free_parameter_names(model))

   n_steps     = size(logL, 1)
   start_idx   = _burn_in_start(n_steps, burn_in)
   burnin_logL = logL[start_idx:end, :]
   best_logL   = maximum(burnin_logL)

   return -2.0 * best_logL + k * log(n_data)
end

end