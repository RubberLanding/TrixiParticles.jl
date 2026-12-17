# Reproduce Figure 6 of Haftu et al. (2023): vorticity distribution for flow past two
# stationary cylinders at Re = 100 with gap spacing ratios S = 1.2D, 1.5D, 4.0D.
#
# Usage:
#   julia --project=run validation/vortex_street_two_cylinders_2d_refinement/plot_vorticity.jl
#
# Or pass custom directories/time:
#   julia --project=run -e '
#       using Plots, CSV, DataFrames
#       include("validation/vortex_street_two_cylinders_2d_refinement/plot_vorticity.jl")
#   '

using CSV
using DataFrames
using Plots

const D = 1.0
const DOMAIN_HEIGHT = 60.0 * D
const CYLINDER_X = 25.0 * D
const SNAPSHOT_TIME = 250.0

cases = [
    (; label="(a)", gap_ratio=1.2, dir="out_two_cylinders_S1.2"),
    (; label="(b)", gap_ratio=1.5, dir="out_two_cylinders_S1.5"),
    (; label="(c)", gap_ratio=4.0, dir="out_two_cylinders_S4.0"),
]

function cylinder_shape(cx, cy, r; n=120)
    theta = range(0, 2pi; length=n)
    return Shape(cx .+ r .* cos.(theta), cy .+ r .* sin.(theta))
end

function make_panel(case; snapshot_time=SNAPSHOT_TIME, D=D,
                    domain_height=DOMAIN_HEIGHT, cylinder_x=CYLINDER_X)
    csv_path = joinpath(case.dir, "particles_t$(round(snapshot_time, digits=4)).csv")
    if !isfile(csv_path)
        @warn "Missing snapshot $csv_path; creating placeholder panel"
        p = plot(; xlims=(23, 60), ylims=(-6, 6), aspect_ratio=:equal,
                 xlabel="x/D", ylabel="y/D", title="$(case.label) S = $(case.gap_ratio)D (missing)",
                 framestyle=:box)
        return p
    end

    df = CSV.read(csv_path, DataFrame)
    x_rel = df.x ./ D
    y_rel = (df.y .- domain_height / 2) ./ D

    # Filter to the plot window (+ small margin) for fast rendering
    mask = (22.5 .<= x_rel .<= 60.5) .& (-6.5 .<= y_rel .<= 6.5)
    x_p = x_rel[mask]
    y_p = y_rel[mask]
    vor_p = clamp.(df.vorticity[mask], -0.5, 0.5)
    mass_p = df.mass[mask]

    max_mass = maximum(mass_p)
    # Marker area proportional to particle mass (radius ~ sqrt(mass))
    msizes = clamp.(3.5 .* sqrt.(mass_p ./ max_mass), 0.5, 4.0)

    p = scatter(x_p, y_p;
                zcolor=vor_p,
                clims=(-0.5, 0.5),
                c=cgrad(:turbo),
                markersize=msizes,
                markerstrokewidth=0,
                label=false,
                colorbar_title="vor",
                xlims=(23, 60),
                ylims=(-6, 6),
                aspect_ratio=:equal,
                xlabel=case.label == "(c)" ? "x/D" : "",
                ylabel="y/D",
                framestyle=:box,
                title="$(case.label) S = $(case.gap_ratio)D")

    cx = cylinder_x / D
    plot!(p, cylinder_shape(cx, case.gap_ratio / 2, 0.5);
          color=:indigo, linecolor=:black, linewidth=0.5, label=false)
    plot!(p, cylinder_shape(cx, -case.gap_ratio / 2, 0.5);
          color=:indigo, linecolor=:black, linewidth=0.5, label=false)

    annotate!(p, 28.0, 4.8, text("T = $(snapshot_time)", 9, :black,
                                   box=true))

    return p
end

panels = [make_panel(c) for c in cases]
fig = plot(panels...; layout=(3, 1), size=(900, 950), margin=4Plots.mm)

out_png = joinpath(@__DIR__, "figure6_vorticity.png")
savefig(fig, out_png)
println("Saved ", out_png)

