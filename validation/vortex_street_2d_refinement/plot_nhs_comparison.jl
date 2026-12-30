# Plot Study N: Tree NHS vs. Grid NHS & Timing Breakdown at fixed D/dx_min (E3, Setting I).
#
# Usage:
#   julia --project=run validation/vortex_street_2d_refinement/plot_nhs_comparison.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_nhs_comparison.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir, "summary_nhs_comparison$(cfg.suffix).json"),
                            hint)
resolution = Int(summary["resolution"])
ratios = [Int(r) for r in summary["ratios"]]
rows = summary["rows"]

_f(x) = isnothing(x) ? NaN : Float64(x)
_find_row(r, nhs) = first(filter(row -> Int(row["ratio"]) == r && row["nhs_type"] == nhs, rows))

uni_row = _find_row(1, "grid")

# ------------------------------------------------------------------------------------------
# Figure 1: Particle count, wall-clock cost, and accuracy (Uniform vs. Grid NHS vs. Tree NHS)
# ------------------------------------------------------------------------------------------
x_groups = 1:(1 + length(ratios))
x_labels = vcat(["uni\n(r=1)"], ["r=$r" for r in ratios])

# (a) Active particle count [k]
n_uni = [_f(uni_row["n_particles_mean"]) / 1e3; fill(NaN, length(ratios))]
n_grid = [NaN; [_f(_find_row(r, "grid")["n_particles_mean"]) / 1e3 for r in ratios]]
n_tree = [NaN; [_f(_find_row(r, "tree")["n_particles_mean"]) / 1e3 for r in ratios]]

p1 = plot(; title="(a) Active fluid particles",
          titlelocation=:left, xlabel="spacing ratio r", ylabel="mean fluid particles [k]",
          xticks=(x_groups, x_labels), ylims=(0, _f(uni_row["n_particles_mean"]) / 1e3 * 1.22),
          legend=:topright)
bar!(p1, [1], [n_uni[1]]; bar_width=0.45, color=COL_BLUE, linecolor=COL_BLUE,
     fillalpha=0.9, label="Uniform + Grid")
annotate!(p1, 1, n_uni[1], text(@sprintf("%.1fk\n(1.0x)", n_uni[1]), 7, :bottom, COL_BLACK))
grouped_bars!(p1, 2:(1 + length(ratios)),
              [n_grid[2:end], n_tree[2:end]],
              ["Refined + Grid", "Refined + Tree"],
              [COL_VERMILLION, COL_ORANGE];
              group_width=0.65,
              annots=[[@sprintf("%.1fk\n(%.1fx)", _f(_find_row(r, "grid")["n_particles_mean"]) / 1e3,
                                _f(_find_row(r, "grid")["n_reduction"])) for r in ratios],
                      [@sprintf("%.1fk\n(%.1fx)", _f(_find_row(r, "tree")["n_particles_mean"]) / 1e3,
                                _f(_find_row(r, "tree")["n_reduction"])) for r in ratios]])

# (b) Wall-clock time per simulated second [s/sim-s]
s_uni = _f(uni_row["wall_s_per_sim_s"])
s_grid = [_f(_find_row(r, "grid")["wall_s_per_sim_s"]) for r in ratios]
s_tree = [_f(_find_row(r, "tree")["wall_s_per_sim_s"]) for r in ratios]
s_max = max(s_uni, maximum(s_grid), maximum(s_tree))

p2 = plot(; title="(b) Wall-clock cost per simulated second",
          titlelocation=:left, xlabel="spacing ratio r", ylabel="wall time / sim s [s]",
          xticks=(x_groups, x_labels), ylims=(0, s_max * 1.24), legend=:topright)
bar!(p2, [1], [s_uni]; bar_width=0.45, color=COL_BLUE, linecolor=COL_BLUE,
     fillalpha=0.9, label="Uniform + Grid")
annotate!(p2, 1, s_uni, text(@sprintf("%.1fs\n(1.00x)", s_uni), 7, :bottom, COL_BLACK))
grouped_bars!(p2, 2:(1 + length(ratios)),
              [s_grid, s_tree],
              ["Refined + Grid", "Refined + Tree"],
              [COL_VERMILLION, COL_ORANGE];
              group_width=0.65,
              annots=[[@sprintf("%.1fs\n(%.2fx)", _f(_find_row(r, "grid")["wall_s_per_sim_s"]),
                                _f(_find_row(r, "grid")["speedup"])) for r in ratios],
                      [@sprintf("%.1fs\n(%.2fx)", _f(_find_row(r, "tree")["wall_s_per_sim_s"]),
                                _f(_find_row(r, "tree")["speedup"])) for r in ratios]])

# (c) Accuracy (|Cd err|, |Cl_amp err|, |St err| vs d/200 ref)
x_case = 1:length(rows)
lbl_case = [row["ratio"] == 1 ? "uni\nGrid" :
            "r=$(row["ratio"])\n$(row["nhs_type"] == "grid" ? "Grid" : "Tree")"
            for row in rows]
cd_err = [abs(_f(row["cd_err_pct"])) for row in rows]
cl_err = [abs(_f(row["cl_err_pct"])) for row in rows]
st_err = [abs(_f(row["st_err_pct"])) for row in rows]
err_vals = filter(!isnan, vcat(cd_err, cl_err, st_err))
err_max = isempty(err_vals) ? 10.0 : maximum(err_vals)

p3 = plot(; title="(c) Force & Strouhal error vs. d/200 ref",
          titlelocation=:left, xlabel="configuration", ylabel="|relative error| [%]",
          xticks=(x_case, lbl_case), ylims=(0, max(1.0, err_max * 1.25)), legend=:topleft)
if !isempty(err_vals)
    plot!(p3, x_case, cd_err; color=COL_BLUE, marker=:circle, label="|Cd err|")
    plot!(p3, x_case, cl_err; color=COL_VERMILLION, marker=:square, label="|Cl_amp err|")
    plot!(p3, x_case, st_err; color=COL_GREEN, marker=:diamond, label="|St err|")
else
    annotate!(p3, mean(x_case), 0.5, text("Metrics unavailable\n(quick t_end too short)", 8, COL_GRAY))
end

plt_nhs = plot(p1, p2, p3; layout=(1, 3), size=(1440, 450),
               plot_title="E3 NHS Comparison: Uniform vs. Refined Grid NHS vs. Refined Tree NHS (D/dx_min = $resolution)")
save_figure(plt_nhs, cfg.out_dir, "e3_nhs_comparison$(cfg.suffix)"; dpi=cfg.dpi)

# ------------------------------------------------------------------------------------------
# Helper for stacked bars
# ------------------------------------------------------------------------------------------
function _stacked_bars!(p, xs, layers, labels, colors; bar_width=0.58)
    tops = Vector{Vector{Float64}}(undef, length(layers))
    tops[1] = Float64.(layers[1])
    for k in 2:length(layers)
        tops[k] = tops[k - 1] .+ Float64.(layers[k])
    end
    for k in length(layers):-1:1
        bar!(p, xs, tops[k]; bar_width, color=colors[k], linecolor=colors[k],
             fillalpha=0.92, label=labels[k])
    end
    return tops[end]
end

# ------------------------------------------------------------------------------------------
# Figure 2: Timing breakdown (absolute s/sim-s, per-particle ns/(p*stage), and % share)
# ------------------------------------------------------------------------------------------
rhs_int_s = [_f(row["timing_breakdown"]["rhs_interaction_s_per_sim_s"]) for row in rows]
rhs_upd_s = [_f(row["timing_breakdown"]["rhs_system_update_s_per_sim_s"]) +
             _f(row["timing_breakdown"]["drift_s_per_sim_s"]) for row in rows]
nhs_s = [_f(row["timing_breakdown"]["nhs_s_per_sim_s"]) for row in rows]
ref_s = [_f(row["timing_breakdown"]["refinement_s_per_sim_s"]) for row in rows]
oth_s = [_f(row["timing_breakdown"]["other_s_per_sim_s"]) for row in rows]

rhs_int_ns = [_f(row["timing_breakdown"]["rhs_interaction_ns_per_particle_stage"]) for row in rows]
rhs_upd_ns = [_f(row["timing_breakdown"]["rhs_system_update_ns_per_particle_stage"]) +
              _f(row["timing_breakdown"]["drift_ns_per_particle_stage"]) for row in rows]
nhs_ns = [_f(row["timing_breakdown"]["nhs_ns_per_particle_stage"]) for row in rows]
ref_ns = [_f(row["timing_breakdown"]["refinement_ns_per_particle_stage"]) for row in rows]
oth_ns = [_f(row["timing_breakdown"]["other_ns_per_particle_stage"]) for row in rows]

tot_s_all = rhs_int_s .+ rhs_upd_s .+ nhs_s .+ ref_s .+ oth_s
_pct_vec(v) = [t > 0 ? 100.0 * x / t : 0.0 for (x, t) in zip(v, tot_s_all)]

layer_labels = ["RHS interaction", "RHS sys-update + drift", "NHS update", "Refinement", "Other (sort + postproc)"]
layer_colors = [COL_BLUE, COL_SKY, COL_ORANGE, COL_VERMILLION, COL_GRAY]

pt1 = plot(; title="(a) Absolute wall-clock breakdown",
           titlelocation=:left, xlabel="configuration", ylabel="timed wall time / sim s [s]",
           xticks=(x_case, lbl_case), legend=false)
tot_abs = _stacked_bars!(pt1, x_case, [rhs_int_s, rhs_upd_s, nhs_s, ref_s, oth_s],
                         layer_labels, layer_colors)
plot!(pt1; ylims=(0, maximum(tot_abs) * 1.24))
for (x, t) in zip(x_case, tot_abs)
    annotate!(pt1, x, t, text(@sprintf("%.1fs", t), 7, :bottom, COL_BLACK))
end

pt2 = plot(; title="(b) Per-particle per-stage cost",
           titlelocation=:left, xlabel="configuration", ylabel="time [ns / (particle · stage)]",
           xticks=(x_case, lbl_case), legend=false)
tot_ns = _stacked_bars!(pt2, x_case, [rhs_int_ns, rhs_upd_ns, nhs_ns, ref_ns, oth_ns],
                        layer_labels, layer_colors)
plot!(pt2; ylims=(0, maximum(tot_ns) * 1.24))
for (x, t) in zip(x_case, tot_ns)
    annotate!(pt2, x, t, text(@sprintf("%.0fns", t), 7, :bottom, COL_BLACK))
end

pt3 = plot(; title="(c) Relative share of timed wall time",
           titlelocation=:left, xlabel="configuration", ylabel="share [%]",
           xticks=(x_case, lbl_case), ylims=(0, 114), legend=:outerright)
_stacked_bars!(pt3, x_case,
               [_pct_vec(rhs_int_s), _pct_vec(rhs_upd_s), _pct_vec(nhs_s),
                _pct_vec(ref_s), _pct_vec(oth_s)],
               layer_labels, layer_colors)

plt_time = plot(pt1, pt2, pt3; layout=(1, 3), size=(1580, 460),
                left_margin=6Plots.mm, bottom_margin=4Plots.mm,
                plot_title="E3 Per-Component & Per-Particle Timing Breakdown (D/dx_min = $resolution)")
save_figure(plt_time, cfg.out_dir, "e3_timing_breakdown$(cfg.suffix)"; dpi=cfg.dpi)

# ------------------------------------------------------------------------------------------
# Figure 3: Detailed Refinement Phase & Substep Breakdown (refined runs only)
# ------------------------------------------------------------------------------------------
ref_rows = filter(r -> Int(r["ratio"]) > 1 && !isempty(r["timing_breakdown"]["refinement_breakdown"]), rows)
if !isempty(ref_rows)
    x_ref = 1:length(ref_rows)
    lbl_ref = ["r=$(r["ratio"])\n$(r["nhs_type"] == "grid" ? "Grid" : "Tree")" for r in ref_rows]

    # (a) Top-level refinement phases
    ph_keys = ["shift", "update_systems", "update_shifting", "criteria",
               "target_spacing", "merge", "split", "other"]
    ph_labels = ["shift", "update systems (before+after)", "update shifting", "criteria",
                 "target spacing", "merge (before+after)", "split", "other"]
    ph_colors = [COL_VERMILLION, COL_BLUE, COL_SKY, COL_GREEN,
                 COL_ORANGE, COL_PURPLE, RGB(240 / 255, 228 / 255, 66 / 255), COL_GRAY]
    ph_layers = [[_f(r["timing_breakdown"]["refinement_breakdown"]["phases"][k]["pct_of_refinement"])
                  for r in ref_rows] for k in ph_keys]

    pr1 = plot(; title="(a) Refinement phases (% of refinement time)",
               titlelocation=:left, xlabel="configuration", ylabel="share [%]",
               xticks=(x_ref, lbl_ref), ylims=(0, 126), legend=:outerright)
    _stacked_bars!(pr1, x_ref, ph_layers, ph_labels, ph_colors; bar_width=0.55)
    for (x, r) in zip(x_ref, ref_rows)
        rb = r["timing_breakdown"]["refinement_breakdown"]
        annotate!(pr1, x, 101.0,
                  text(@sprintf("%.0fms\n%.1fμs/p", rb["ms_per_call"], rb["us_per_particle_call"]),
                       7, :bottom, COL_BLACK))
    end

    # (b) Shifting substeps
    sh_keys = ["compute_shift", "apply_shift_update_self_nhs", "apply_shift_other",
               "correct_properties", "smoothing_lengths", "update_nhs_and_radii", "other"]
    sh_labels = ["compute shift", "apply shift: update self nhs", "apply shift: other",
                 "correct properties", "smoothing lengths (before+after)",
                 "update nhs + search radii", "other"]
    sh_colors = [COL_VERMILLION, COL_ORANGE, COL_SKY, COL_GREEN, COL_BLUE, COL_PURPLE, COL_GRAY]
    sh_layers = [[_f(r["timing_breakdown"]["refinement_breakdown"]["shift_substeps"][k]["pct_of_parent"])
                  for r in ref_rows] for k in sh_keys]

    pr2 = plot(; title="(b) Shifting substeps (% of shift time; ms/call)",
               titlelocation=:left, xlabel="configuration", ylabel="share [%]",
               xticks=(x_ref, lbl_ref), ylims=(0, 118), legend=:outerright)
    _stacked_bars!(pr2, x_ref, sh_layers, sh_labels, sh_colors; bar_width=0.55)
    for (x, r) in zip(x_ref, ref_rows)
        ms = r["timing_breakdown"]["refinement_breakdown"]["phases"]["shift"]["ms_per_call"]
        annotate!(pr2, x, 101.0, text(@sprintf("%.0fms", ms), 7, :bottom, COL_BLACK))
    end

    # (c) Merging substeps
    mg_keys = ["merge_partners", "update_self_nhs", "update_nhs", "apply_merging_and_count", "other"]
    mg_labels = ["merge partners", "update self nhs", "update nhs", "apply merging + count", "other"]
    mg_colors = [COL_PURPLE, COL_ORANGE, COL_BLUE, COL_GREEN, COL_GRAY]
    mg_layers = [[_f(r["timing_breakdown"]["refinement_breakdown"]["merge_substeps"][k]["pct_of_parent"])
                  for r in ref_rows] for k in mg_keys]

    pr3 = plot(; title="(c) Merging substeps (% of merge time; ms/call)",
               titlelocation=:left, xlabel="configuration", ylabel="share [%]",
               xticks=(x_ref, lbl_ref), ylims=(0, 118), legend=:outerright)
    _stacked_bars!(pr3, x_ref, mg_layers, mg_labels, mg_colors; bar_width=0.55)
    for (x, r) in zip(x_ref, ref_rows)
        ms = r["timing_breakdown"]["refinement_breakdown"]["phases"]["merge"]["ms_per_call"]
        annotate!(pr3, x, 101.0, text(@sprintf("%.1fms", ms), 7, :bottom, COL_BLACK))
    end

    # (d) Splitting substeps
    sp_keys = ["candidates", "apply_splitting", "update_nhs", "resize_systems", "other"]
    sp_labels = ["candidates", "apply splitting", "update nhs", "resize systems", "other"]
    sp_colors = [COL_SKY, COL_VERMILLION, COL_BLUE, COL_ORANGE, COL_GRAY]
    sp_layers = [[_f(r["timing_breakdown"]["refinement_breakdown"]["split_substeps"][k]["pct_of_parent"])
                  for r in ref_rows] for k in sp_keys]

    pr4 = plot(; title="(d) Splitting substeps (% of split time; ms/call)",
               titlelocation=:left, xlabel="configuration", ylabel="share [%]",
               xticks=(x_ref, lbl_ref), ylims=(0, 118), legend=:outerright)
    _stacked_bars!(pr4, x_ref, sp_layers, sp_labels, sp_colors; bar_width=0.55)
    for (x, r) in zip(x_ref, ref_rows)
        ms = r["timing_breakdown"]["refinement_breakdown"]["phases"]["split"]["ms_per_call"]
        annotate!(pr4, x, 101.0, text(@sprintf("%.1fms", ms), 7, :bottom, COL_BLACK))
    end

    plt_ref = plot(pr1, pr2, pr3, pr4; layout=(2, 2), size=(1360, 860),
                   left_margin=6Plots.mm, bottom_margin=4Plots.mm,
                   plot_title="E3 Detailed Refinement Phase & Substep Breakdown (D/dx_min = $resolution)")
    save_figure(plt_ref, cfg.out_dir, "e3_refinement_breakdown$(cfg.suffix)"; dpi=cfg.dpi)
end
