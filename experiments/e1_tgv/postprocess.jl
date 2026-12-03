# E1: postprocessing of the Taylor-Green vortex runs.
#
#   julia --project=run experiments/e1_tgv/postprocess.jl [--full]
#
# Only the samples from t = 0 on are used. Before, the runs relax the particle positions
# (see `run.jl`).
#
# Writes to `figure_data_directory("e1_tgv")`:
#   runs.csv                    all runs with cost and errors at `t_eval`, and the errors
#                               averaged over t in [`t_average`, `t_eval`] (`_mean`)
#   refined_vs_uniform.csv      each refined run against the uniform run with the same
#                               outside spacing (coarse) and with its inside spacing
#                               (fine), with the ratio refined / coarse and the stop rule
#                               (ratio > 1.1 at `t_eval` or on average)
#   convergence_uniform.csv     errors at `t_eval` and observed orders, uniform runs
#   convergence_refined.csv     the same for the refined runs; both tables have `dx`
#                               (= `min_spacing`) and the measured `dx_effective`, with
#                               the orders over both
#   time_series_<run>.csv       errors and kinetic energy (with the exact one) over time
#   error_map_uniform.png       |u - u_exact| on the grid at `t_eval` for the finest
#   error_map_refined.png       refined run that has both uniform partners, its uniform
#   error_map_uniform_coarse.png  run with the inside spacing (`uniform`) and with the
#                               outside spacing (`uniform_coarse`)
#   error_map_clims.csv         the color limits of these images
# and a quick-look plot of the errors over time (not for the thesis) to
#   results/<profile>/overview.png

include(joinpath(@__DIR__, "..", "common", "postprocess_util.jl"))

runs = load_runs(@__DIR__)
output = figure_data_directory("e1_tgv")

# Time at which the errors are evaluated, and start of the time average. Before
# t = 0.25, refined runs look much better than the coarse uniform runs, at t = 1 about
# equal, so the average starts at 0.25.
t_eval = is_full_profile() ? 1.0 : 0.25
t_average = is_full_profile() ? 0.25 : 0.1

error_columns = [:v_l1, :v_l2, :p_l1, :p_l2, :v_l1_box, :v_l2_box, :p_l1_box, :p_l2_box]

# The samples after the reset to the exact solution at t = 0
after_start(metrics) = metrics[metrics.time .> -1e-8, :]

function mean_over_time(metrics, column)
    samples = metrics[(metrics.time .> t_average - 1e-8) .& (metrics.time .< t_eval + 1e-8),
                      column]

    return sum(samples) / length(samples)
end

# ==========================================================================================
# ==== Table of all runs
rows = map(runs) do run
    p = run.parameters
    metrics = after_start(run.metrics)
    m = metrics_at(metrics, t_eval)

    (; name=run.name, refined=p["refined"], min_spacing=p["min_spacing"],
     max_spacing=p["max_spacing"], resolution_ratio=p["resolution_ratio"],
     dx_effective=effective_spacing(run),
     n_particles_mean=sum(metrics.n_particles) / nrow(metrics),
     n_particles_max=maximum(metrics.n_particles),
     wall_time_total=run.summary["wall_time"],
     wall_time_stepping=run.metrics.wall_time[end],
     n_steps=run.summary["n_steps_accepted"], max_rss_mb=run.summary["max_rss_mb"],
     n_threads=run.summary["n_threads"],
     kinetic_energy_error=m[:kinetic_energy] / m[:kinetic_energy_exact] - 1,
     (column => m[column] for column in error_columns)...,
     (Symbol(column, :_mean) => mean_over_time(metrics, column)
      for column in error_columns)...)
end

table = DataFrame(rows)
sort!(table, [:refined, :max_spacing, :min_spacing], rev=[false, true, true])
CSV.write(joinpath(output, "runs.csv"), table)

uniform = table[.!table.refined, :]
refined = table[table.refined, :]

# ==========================================================================================
# ==== Refined against uniform
uniform_with_spacing(dx) = findfirst(row -> isapprox(row.max_spacing, dx), eachrow(uniform))

comparison = map(eachrow(refined)) do row
    coarse = uniform_with_spacing(row.max_spacing)
    fine = uniform_with_spacing(row.min_spacing)
    value(index, column) = isnothing(index) ? NaN : uniform[index, column]

    columns = Pair{Symbol, Float64}[]
    for column in (:v_l2, :v_l2_box, :v_l2_mean, :v_l2_box_mean)
        push!(columns, Symbol(column, :_refined) => row[column],
              Symbol(column, :_coarse) => value(coarse, column),
              Symbol(column, :_fine) => value(fine, column),
              Symbol(column, :_ratio) => row[column] / value(coarse, column))
    end

    ratios = [last(c) for c in columns if endswith(string(first(c)), "_ratio")]
    (; name=row.name, max_spacing=row.max_spacing, min_spacing=row.min_spacing,
     n_particles_refined=row.n_particles_mean,
     n_particles_coarse=value(coarse, :n_particles_mean),
     n_particles_fine=value(fine, :n_particles_mean), columns...,
     # Stop rule of the plan: refined more than 10% above uniform coarse
     stop=any(ratio -> ratio > 1.1, ratios))
end

comparison_table = DataFrame(comparison)
CSV.write(joinpath(output, "refined_vs_uniform.csv"), comparison_table)

# ==========================================================================================
# ==== Convergence tables
function convergence_table(rows)
    rows = sort(rows, :min_spacing, rev=true)
    # `dx` is the `min_spacing` parameter, `dx_effective` the measured smallest spacing
    # (see `effective_spacing`), and the orders are computed over both
    result = DataFrame(dx=rows.min_spacing, dx_effective=rows.dx_effective)
    for column in error_columns
        result[!, column] = rows[!, column]
        result[!, Symbol(column, :_order)] = observed_order(rows.min_spacing, rows[!, column])
        result[!, Symbol(column, :_order_effective)] = observed_order(rows.dx_effective,
                                                                      rows[!, column])
    end

    return result
end

CSV.write(joinpath(output, "convergence_uniform.csv"), convergence_table(uniform))
CSV.write(joinpath(output, "convergence_refined.csv"), convergence_table(refined))

# ==========================================================================================
# ==== Time series
for run in runs
    metrics = after_start(run.metrics)
    series = DataFrame(time=metrics.time, kinetic_energy=metrics.kinetic_energy,
                       kinetic_energy_exact=metrics.kinetic_energy_exact,
                       v_l2=metrics.v_l2, v_l2_box=metrics.v_l2_box, p_l2=metrics.p_l2,
                       p_l2_box=metrics.p_l2_box, n_particles=metrics.n_particles)
    series.kinetic_energy_error = series.kinetic_energy ./ series.kinetic_energy_exact .- 1
    CSV.write(joinpath(output, "time_series_$(run.name).csv"), series)
end

# ==========================================================================================
# ==== Error maps: the finest refined run that has both uniform partners
grid_file(run) = joinpath(run.directory, "grid_t$(round(t_eval, digits=4)).csv")

function velocity_error(grid)
    return sqrt.((grid.vx .- grid.vx_exact) .^ 2 .+ (grid.vy .- grid.vy_exact) .^ 2)
end

complete = filter(row -> !isnan(row.v_l2_coarse) && !isnan(row.v_l2_fine),
                  eachrow(comparison_table))
if isempty(complete)
    println("No refined run with both uniform partners, no error maps")
else
    map_row = complete[argmin([row.min_spacing for row in complete])]
    map_runs = Dict("refined" => map_row.name,
                    "uniform" => uniform.name[uniform_with_spacing(map_row.min_spacing)],
                    "uniform_coarse" => uniform.name[uniform_with_spacing(map_row.max_spacing)])
    run_by_name = Dict(run.name => run for run in runs)
    grids = Dict(kind => CSV.read(grid_file(run_by_name[name]), DataFrame)
                 for (kind, name) in map_runs)

    # Shared color limits, so that the images can be compared
    clims = (0.0, maximum(maximum(velocity_error(grid)) for grid in values(grids)))

    # Fixed file names, so that the figure works with the debug and the full data
    for (kind, grid) in grids
        write_image(joinpath(output, "error_map_$kind.png"), grid.x, grid.y,
                    velocity_error(grid); clims)
    end

    CSV.write(joinpath(output, "error_map_clims.csv"),
              DataFrame(refined=map_runs["refined"], uniform=map_runs["uniform"],
                        uniform_coarse=map_runs["uniform_coarse"], t=t_eval,
                        min=clims[1], max=clims[2]))
end

# ==========================================================================================
# ==== Quick-look plot (not for the thesis)
panels = map([(:v_l2, "velocity L2 error, domain"), (:v_l2_box, "velocity L2 error, box"),
              (:kinetic_energy_error, "kinetic energy / exact - 1")]) do (column, title)
    panel = plot(; title, xlabel="t", titlefontsize=10, legend=:topleft,
                 legendfontsize=7)
    for run in runs
        metrics = after_start(run.metrics)
        values = column == :kinetic_energy_error ?
                 metrics.kinetic_energy ./ metrics.kinetic_energy_exact .- 1 :
                 metrics[!, column]
        plot!(panel, metrics.time, 100 .* values; label=run.name,
              linestyle=run.parameters["refined"] ? :solid : :dash, linewidth=2)
    end
    ylabel!(panel, "%")

    panel
end
overview = joinpath(@__DIR__, "results", experiment_profile(), "overview.png")
savefig(plot(panels...; layout=(1, 3), size=(1500, 450), margin=5Plots.mm), overview)

println("E1 postprocessing ($(experiment_profile())) written to ", abspath(output))
println("Quick-look plot: ", abspath(overview))
show(stdout, MIME("text/plain"),
     table[:, [:name, :n_particles_mean, :wall_time_total, :v_l2, :v_l2_box, :v_l2_mean,
               :v_l2_box_mean, :kinetic_energy_error]]; allcols=true)
println()
show(stdout, MIME("text/plain"),
     comparison_table[:, [:name, :v_l2_ratio, :v_l2_box_ratio, :v_l2_mean_ratio,
                          :v_l2_box_mean_ratio, :stop]]; allcols=true)
println()
