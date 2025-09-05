#=
Reproduce results from Good et al. 2014 (doi:10.1371/journal.pgen.1004222).
Importantly, we want to understand the numerical mechanics of computing the
variance in fitness, since we'll be deriving a PDE for our model. Ultimately,
we're interested in the quantities Nσ and Nσ₀, which represent the variance in
fitness for non-neutral and neutral variation, respectively. The trickiest
part about this procedure is that we have to solve a system of second order
ODEs that represent the relationship between the two mentioned quantities.
Below, I will describe the procedure for computing β, which is (Nσ₀)^2/3, given
a range of α values (Nσ₀)²/(Nσ₀)^(4/3).

We'll begin by solving the second order ODE

∂ᵪ²w = 2 α ∂w - 2χ w + 2w^2

with the boundary conditions

lhs: w(χ)→0 as χ→-∞
rhs: w(χ)→χ as χ→∞

Using a two-point second order bvp solver. This solver will find a solution
at the two endpoints, then minimize our differential equation on a manifold
where two points define the extrema of the solution.

In spirit, this is similar to shooting, except that we're fixing the solution
at two points instead of just one. Since our boundary conditions are only
valid at -∞ and ∞, we're picking boundaries where our function w demonstrates
asymptotic behavior, [-L, L]. This result is sensitive to the initial
conditions (w₀), which should be set to L. The optimization routine behaves well
when we start with w₀=L since it can push the function downwards easily. Things
are not so simple if we start from 0. (I know this is a bit hand-wavey, these
are empirical observations with some layered speculation).

Since we've picked some range, [-L, L] over which to solve the function. We will
want to rewrite our boundary conditions in terms of L, in this case:

lhs: w(χ)→0 as χ→-L
rhs: w(χ)→L as χ→L

# We also constrain the first derivative, producing the conditions

# lhs: ∂ᵪw(χ)→0 as χ→-L
# rhs: ∂ᵪw(χ)→1 as χ→L

# NB: the constraints on the second derivative are not necessary and we should
#     consider whether or not to remove.
# !! We do not use this constraint anymore, though I think it'd be fine now !!

Boundary conditions below (bcₗ, bcᵣ) are expressed in terms of residuals. The
nonlinear optimization routine seeks to minimize them to 0. If we want a value
to be 0, we simply provide the value. If we want it to be L, we'll do `v - L`
for a residual that minimizes to `v` being L.

In addition, the two-point boundary condition solver passes the last and first
value to the boundary conditions by default, no need to select them from a
vector of values. We index `w[1]` because it corresponds to the first (and only)
element in our system of equations to solve.
=#

import ArgParse
import CSV

using ArgParse: @add_arg_table, ArgParseSettings, parse_args
using BoundaryValueDiffEq: MIRKN6, TwoPointSecondOrderBVProblem, solve
using CairoMakie
using DataFrames: DataFrame, insertcols!, rename
using NonlinearSolve: NewtonRaphson
using Printf: @printf
using QuadGK
using SciMLBase: ODESolution
using SixelTerm

let inch = 96, pt = inch / 72  # 1pt = 1px when dpi=72
    set_theme!(theme_latexfonts(); size=(6.4inch, 4.8inch), fontsize=11pt)
    CairoMakie.activate!(; px_per_unit=isinteractive() ? pt : 1)
end

# good et al results from solving ODE
const GOOD_CSV = joinpath(@__DIR__, "good-et-al.csv")

∂ᵪ²w(∂ᵪw, w, p, χ) = [2 * p.α * ∂ᵪw[1] - 2χ * w[1] + 2w[1]^2]  # sys of 1 eqn
bcₗ(_, w, _) = [w[1]]        # left boundary cond residuals
bcᵣ(_, w, p) = [w[1] - p.L]  # right boundary cond residuals
# bcₗ(∂ᵪw, w, _) = [w[1], ∂ᵪw[1]]              # left boundary cond residuals
# bcᵣ(∂ᵪw, w, p) = [w[1] - p.L, ∂ᵪw[1] - 1.0]  # right boundary cond residuals

"Solve ∂ᵪ²w, given a specific value of `α` and `L`."
function solve_with_params(α::Float64, L::Float64)::ODESolution
    bvp = TwoPointSecondOrderBVProblem{false}(
        ∂ᵪ²w,
        (bcₗ, bcᵣ),
        [L],      # initial guess
        (-L, L),  # span over which we are solving
        (; α, L); # parameters to diffeq/boundary functions
        # initialize residuals
        # bcresid_prototype=(zeros(2), zeros(2)),
        bcresid_prototype=(zeros(1), zeros(1)),
        # we want a nonlinear least squares minimization
        nlls=Val(true),
    )
    # Perhaps a much higher degree than needed, MRKN4 will be faster
    solver = MIRKN6(; nlsolve=NewtonRaphson())
    solve(bvp, solver; dt=0.05)
end

Nσ₀(β) = β .^ (3 / 2)
Nσ(α, β) = sqrt.(α .* β .^ 2)

struct Result
    α::AbstractRange
    β::Vector{Float64}
    L::Float64
    solns::Vector{ODESolution}
    sol_time::Float64

    "Given the input parameters, solve ODE and compute β."
    Result(αs::AbstractRange, L::Float64) = begin
        t, solns = solve_α_range(αs, L)
        β_df = β_dataframe(solns, αs, L)
        # only store β for the 0th order solution
        new(αs, β_df.β1, L, solns, t)
    end
end
Base.show(io::IO, r::Result) = print(io, "Result(α=$(r.α), L=$(r.L))")

"""
Solve ∂²w over a range of `α` values and a single value of `L`.
Performed in parallel up to nthreads (can be changed with JULIA_NUM_THREADS
environment variable).
"""
function solve_α_range(
    αs::AbstractRange,
    L::Float64;
)::Tuple{Float64,Vector{ODESolution}}
    solns = Vector{ODESolution}(undef, length(αs))
    t = time()
    Threads.@threads for i in Base.OneTo(length(αs))
        solns[i] = solve_with_params(αs[i], L)
    end
    time() - t, solns
end

"""
Uses 7th order Gauss-Kronad integration to integrate over our solution
with the `α` and `L` values that were used to solve the diffeq.

The `idx` argument addresses each solution within the solution type.
"""
function β(sol::ODESolution, α::Float64, L::Float64, idxs::Any)
    quadgk(χ -> exp(-2 * α * χ) * sol(χ; idxs), -L, L)[1] ./
    quadgk(χ -> exp(-2 * α * χ) * sol(χ; idxs) .^ 2, -L, L)[1]
end

"Produce a dataframe containing β for each value of α."
function β_dataframe(solns::Vector{ODESolution}, αs::AbstractRange, L::Float64)
    rename(
        DataFrame(
            reduce(hcat, map((sol, α) -> β(sol, α, L, [1, 2]), solns, αs))',
            :auto,
        ),
        :x1 => :β1,
        :x2 => :β2,
    )
end

"Produce a dataframe containing interpolaion points for solutions."
function solns_dataframe(res::Result)
    to_df(sol, α) = insertcols!(
        rename(DataFrame(sol), :value1 => :w1, :value2 => :w2, :timestamp => :χ),
        :α => α,
    )
    vcat(map(to_df, res.solns, res.α)...)
end

"Plot each solution for every n α values (default 10) of α in the range."
function plot_solns(
    res::Result;
    n::Int=10,
    idxs::Union{Any,Nothing}=nothing,
    ax::Union{Axis,Nothing}=nothing,
    plotkws...,
)
    fig = nothing
    ax = isnothing(ax) ? (fig = Figure(); Axis(fig[1, 1])) : ax
    slice = 1:n:length(res.solns)
    solns, α = res.solns[slice], res.α[slice]
    kw = (
        colormap=cgrad(:cool, length(slice); categorical=true),
        colorrange=(minimum(α), maximum(α)),
    )
    ax.xlabel, ax.ylabel = "χ", "w(χ)"
    for (α, sol) in zip(α, solns)
        x = -res.L:0.05:res.L
        y = sol(x; idxs).u
        lines!(ax, x, y; color=α, merge(kw, plotkws)...)
    end
    gc = Makie.GridLayoutBase.gridcontent(ax)
    gp = GridPosition(gc.parent, gc.span, gc.side)
    gsp = GridSubposition(gp, 1, 2, Makie.GridLayoutBase.Inner())
    Colorbar(gsp; merge(kw, (label="α",))...)
    isnothing(fig) ? ax : fig
end

function plot_solns_and_β(
    res::Result;
    axes::Union{Tuple{Axis,Axis},Nothing}=nothing,
    good_res::Union{DataFrame,Nothing}=nothing,
)
    figdim = maximum(CairoMakie.Makie.current_default_theme()[:size].val)
    fig = nothing
    ax1, ax2 = if isnothing(axes)
        fig = Figure(; size=(figdim, figdim))
        (Axis(fig[1, 1]), Axis(fig[2, 1]))
    else
        axes
    end
    ax2.xlabel, ax2.ylabel = "β", "α"
    plot_solns(res; ax=ax1, idxs=1)
    lines!(ax2, res.β, res.α; label="L=$(res.L)")
    !isnothing(good_res) &&
        lines!(ax2, good_res.β, good_res.α; label="Good et al. 2014")
    axislegend(ax2; position=:lt)
    ax2.xscale = log10
    xlims!(ax2, (10^-1, 10^6))
    isnothing(fig) ? (ax1, ax2) : fig
end

load_good_2014_result(f::AbstractString=GOOD_CSV) = CSV.read(f, DataFrame)

ArgParse.parse_item(::Type{AbstractRange}, x::AbstractString) = eval(Meta.parse(x))

function parse_cli_args(args)
    s = ArgParseSettings()
    @add_arg_table s begin
        "α-range"
        help = "Range of α values in the format start:step:stop (inclusive)"
        arg_type = AbstractRange
        required = true
        "L"
        help = "Value of L (scalar)"
        arg_type = Float64
        required = true
        "out-sols"
        help = "Path to output solutions csv"
        required = true
        "--out-beta"
        help = "Path to output beta csv"
        "--out-plot"
        help = "Path to plot (svg,png,pdf)"
    end
    parse_args(args, s)
end

function (@main)(argv)
    args = parse_cli_args(argv)
    res = Result(args["α-range"], args["L"])
    CSV.write(args["out-sols"], solns_dataframe(res))
    !isnothing(args["out-plot"]) && save(
        args["out-plot"],
        plot_solns_and_β(res; good_res=load_good_2014_result()),
    )
    !isnothing(args["out-beta"]) &&
        CSV.write(args["out-beta"], β_dataframe(res.solns, res.α, res.L))

    @printf "Solving took %.2f seconds" res.sol_time
end
