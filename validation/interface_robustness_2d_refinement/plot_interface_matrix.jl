# Plot R1-R5 Interface Robustness matrix figures.
#
# Generates 4 figures (PNG + PDF in `plots/`):
#   1. interface_robustness_overview[_quick] : v_l2 (%) & wall_depth / h_max_ratio
#   2. interface_target_spacing[_quick]      : 2x2 target spacing heatmaps (C, P, A1, F1)
#   3. interface_x_bias[_quick]              : streamwise v_bias(x) along channel
#   4. interface_inflow_mass[_quick]         : channel mass_ratio(t) for C vs R4/R3
#
# Usage:
#   julia --project=run validation/interface_robustness_2d_refinement/plot_interface_matrix.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
opts = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/interface_robustness_2d_refinement/variation_interface_matrix.jl" *
       (opts.quick ? " --quick" : "")

summary_path = joinpath(opts.in_dir, "summary_interface_matrix$(opts.suffix).json")
summary_data = load_json_or_hint(summary_path, hint)
rows = summary_data["rows"]

# Prefer screening level for the overview/diagnostic plots when both are present,
# or use whichever level is available.
has_screen = any(r -> r["level"] == "screen", rows)
primary_level = has_screen ? "screen" : rows[1]["level"]
primary_rows = filter(r -> r["level"] == primary_level, rows)

function _load_run(run_name)
    p = joinpath(opts.in_dir, "$(run_name).json")
    return isfile(p) ? JSON.parsefile(p) : nothing
end

function _category_color(cat)
    cat == "Ref" && return COL_GRAY
    cat == "R1" && return COL_BLUE
    cat == "R2" && return COL_ORANGE
    cat == "R3" && return COL_VERMILLION
    cat == "R4" && return COL_GREEN
    cat == "R5" && return COL_PURPLE
    return COL_BLACK
end

# ------------------------------------------------------------------------------
# Figure 1: Robustness & Accuracy Overview
# ------------------------------------------------------------------------------
xs = collect(1:length(primary_rows))
xlabels = [r["variant_id"] for r in primary_rows]
colors = [_category_color(r["category"]) for r in primary_rows]

v_l2_pct = Float64[]
wall_depths = Float64[]
h_ratios = Float64[]
err_flags = Bool[]

c_row_idx = findfirst(r -> r["variant_id"] == "C" &&
                           r["summary"]["status"] == "completed" &&
                           !isnothing(r["summary"]["v_l2"]), primary_rows)
c_vl2_pct = isnothing(c_row_idx) ? nothing :
            100 * primary_rows[c_row_idx]["summary"]["v_l2"]

for r in primary_rows
    s = r["summary"]
    is_ok = s["status"] == "completed" && !isnothing(s["v_l2"])
    push!(err_flags, !is_ok)
    push!(v_l2_pct, is_ok ? 100 * s["v_l2"] : 0.0)
    push!(wall_depths, isnothing(s["wall_depth_max"]) ? 0.0 : Float64(s["wall_depth_max"]))
    push!(h_ratios, isnothing(s["h_max_ratio"]) ? 0.0 : Float64(s["h_max_ratio"]))
end

p1a = bar(xs, v_l2_pct;
          color=colors,
          fillalpha=[e ? 0.25 : 0.9 for e in err_flags],
          linecolor=colors,
          xticks=(xs, xlabels),
          ylabel="Velocity L2 error (%)",
          title="(a) Accuracy ($primary_level, t_end=$(summary_data["t_end"]))",
          legend=false)

if !isnothing(c_vl2_pct)
    hline!(p1a, [c_vl2_pct]; color=COL_BLUE, linestyle=:dash, linewidth=1.2)
end

ymax_a = max(1e-3, maximum(v_l2_pct))
for (x, y, e) in zip(xs, v_l2_pct, err_flags)
    if e
        annotate!(p1a, x, 0.04 * ymax_a, text("ERR", 7, :bottom, COL_VERMILLION))
    elseif y > 0
        annotate!(p1a, x, y, text(@sprintf("%.2f", y), 6.5, :bottom, COL_BLACK))
    end
end

p1b = plot(; xticks=(xs, xlabels),
           ylabel="Depth (dx_min) / h_ratio",
           title="(b) Wall penetration & h_max / h_search",
           legend=:topleft)
grouped_bars!(p1b, Float64.(xs), [wall_depths, h_ratios],
              ["max wall depth (dx_min)", "h_max / h_search"],
              [COL_VERMILLION, COL_SKY])
hline!(p1b, [1.0]; color=COL_GRAY, linestyle=:dash, linewidth=1.1, label="h_search limit (1.0)")

fig1 = plot(p1a, p1b; layout=(2, 1), size=(920, 620), margin=4Plots.mm)
save_figure(fig1, opts.out_dir, "interface_robustness_overview$(opts.suffix)"; dpi=opts.dpi)

# ------------------------------------------------------------------------------
# Figure 2: Target Spacing Field after Startup (2x2: C, P, A1, F1)
# ------------------------------------------------------------------------------
hm_ids = ["C", "P", "A1", "F1"]
hm_titles = ["C (R1: 2/2, box)", "P (R2: 1/1, box)",
             "A1 (R4: 1/2, box)", "F1 (R5: 2/2, full height)"]
hm_plots = Plots.Plot[]

for (vid, ttl) in zip(hm_ids, hm_titles)
    idx = findfirst(r -> r["variant_id"] == vid, primary_rows)
    run_data = isnothing(idx) ? nothing : _load_run(primary_rows[idx]["run_name"])
    sg = isnothing(run_data) ? nothing : get(run_data, "spacing_t0", nothing)
    if isnothing(sg)
        push!(hm_plots, plot(; title="$ttl (no data)", framestyle=:box))
        continue
    end
    xc = Float64.(sg["x_centers"])
    yc = Float64.(sg["y_centers"])
    # JSON parses 2D arrays as Vector{Vector} (outer = columns/rows depending on serialization).
    # In Julia JSON.print of a Matrix(nx, ny), each inner vector is a column (length nx),
    # and heatmap(x, y, Z) expects size(Z) == (length(y), length(x)).
    raw_mat = sg["target_mean"]
    nx = length(xc)
    ny = length(yc)
    Z = fill(NaN, ny, nx)
    for i in 1:nx, j in 1:ny
        v = raw_mat[i][j]
        Z[j, i] = isnothing(v) ? NaN : Float64(v)
    end
    p_hm = heatmap(xc, yc, Z;
                   clims=(1.0, 2.0),
                   c=:viridis,
                   aspect_ratio=:equal,
                   xlims=(0.0, 1.0),
                   ylims=(0.0, 0.4),
                   xlabel="x",
                   ylabel="y",
                   title=ttl,
                   colorbar_title="target / dx_min")
    push!(hm_plots, p_hm)
end

fig2 = plot(hm_plots...; layout=(2, 2), size=(980, 520), margin=3Plots.mm)
save_figure(fig2, opts.out_dir, "interface_target_spacing$(opts.suffix)"; dpi=opts.dpi)

# ------------------------------------------------------------------------------
# Figure 3: Streamwise Velocity Bias along x
# ------------------------------------------------------------------------------
bias_specs = [("U_coarse", "U_coarse (uniform)", COL_GRAY, :dash),
              ("C",        "C (R1: 2/2, box)",   COL_BLUE, :solid),
              ("P",        "P (R2: 1/1, box)",   COL_ORANGE, :solid),
              ("F2",       "F2 (R2: 1/1, full)", COL_SKY, :solid),
              ("F1",       "F1 (R5: 2/2, full)", COL_PURPLE, :solid)]

p3 = plot(; xlabel="x / L",
          ylabel="Streamwise velocity bias (% U_max)",
          title="Streamwise Velocity Bias ($primary_level)",
          legend=:topleft)
vspan!(p3, [0.3, 0.7]; color=COL_SKY, alpha=0.12, label="Box region [0.3, 0.7]")
hline!(p3, [0.0]; color=COL_BLACK, linestyle=:dot, linewidth=0.9, label="")

for (vid, lbl, col, ls) in bias_specs
    idx = findfirst(r -> r["variant_id"] == vid &&
                         r["summary"]["status"] == "completed", primary_rows)
    isnothing(idx) && continue
    run_data = _load_run(primary_rows[idx]["run_name"])
    isnothing(run_data) && continue
    xp = get(run_data, "x_profile", Any[])
    isempty(xp) && continue
    xs_prof = [Float64(row["x"]) for row in xp]
    vb_prof = [isnothing(row["v_bias"]) ? NaN : 100 * Float64(row["v_bias"]) for row in xp]
    plot!(p3, xs_prof, vb_prof; color=col, linestyle=ls, label=lbl)
end

fig3 = plot(p3; size=(760, 400), margin=4Plots.mm)
save_figure(fig3, opts.out_dir, "interface_x_bias$(opts.suffix)"; dpi=opts.dpi)

# ------------------------------------------------------------------------------
# Figure 4: Channel Mass Ratio over Time (R4 Inflow Excess / R3 B5)
# ------------------------------------------------------------------------------
mass_specs = [("C",  "C (R1: 2/2)",  COL_BLUE, :solid),
              ("A3", "A3 (R4: 1.25/2)", COL_SKY, :solid),
              ("A1", "A1 (R4: 1/2)", COL_GREEN, :solid),
              ("B1", "B1 (R4: 2/1)", COL_PURPLE, :dash),
              ("B5", "B5 (R3: 2/4)", COL_VERMILLION, :dot)]

p4 = plot(; xlabel="t",
          ylabel="Channel mass / (rho_0 L H)",
          title="Channel Mass Evolution ($primary_level)",
          legend=:topleft)
hline!(p4, [1.0]; color=COL_GRAY, linestyle=:dash, linewidth=1.0, label="Exact (1.0)")

for (vid, lbl, col, ls) in mass_specs
    idx = findfirst(r -> r["variant_id"] == vid, primary_rows)
    isnothing(idx) && continue
    run_data = _load_run(primary_rows[idx]["run_name"])
    isnothing(run_data) && continue
    ts = get(run_data, "time_series", Any[])
    isempty(ts) && continue
    t_vals = [Float64(row["t"]) for row in ts]
    m_vals = [isnothing(row["mass_ratio"]) ? NaN : Float64(row["mass_ratio"]) for row in ts]
    plot!(p4, t_vals, m_vals; color=col, linestyle=ls, label=lbl)
end

fig4 = plot(p4; size=(760, 400), margin=4Plots.mm)
save_figure(fig4, opts.out_dir, "interface_inflow_mass$(opts.suffix)"; dpi=opts.dpi)
