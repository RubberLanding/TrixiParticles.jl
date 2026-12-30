# Plot Kernel Derivative Formulation Comparison in the Taylor-Green Vortex (E1, Setting I).
#
# Usage:
#   julia --project=run validation/taylor_green_vortex_2d_refinement/plot_kernel_grad.jl [--quick]

include(joinpath(@__DIR__, "plot_common.jl"))

apply_plot_defaults!()
cfg = parse_plot_args(ARGS, @__DIR__)
hint = "julia --project=run -t 4 validation/taylor_green_vortex_2d_refinement/variation_kernel_grad.jl" *
       (cfg.quick ? " --quick" : "")

summary = load_json_or_hint(joinpath(cfg.in_dir, "summary_kernel_grad$(cfg.suffix).json"),
                            hint)
n = Int(summary["n"])
ratios = [Int(r) for r in summary["ratios"]]
rows = summary["rows"]

_find(r, tag) = first(filter(row -> Int(row["ratio"]) == r && row["tag"] == tag, rows))

x_pos = 1:length(ratios)
x_lbl = ["r=$r" for r in ratios]

v_avg_grad = [100 * Float64(_find(r, "avg_grad")["v_l2"]) for r in ratios]
v_avg_h = [100 * Float64(_find(r, "avg_h")["v_l2"]) for r in ratios]
vb_avg_grad = [100 * Float64(_find(r, "avg_grad")["v_l2_box"]) for r in ratios]
vb_avg_h = [100 * Float64(_find(r, "avg_h")["v_l2_box"]) for r in ratios]

p_avg_grad = [100 * Float64(_find(r, "avg_grad")["p_l2"]) for r in ratios]
p_avg_h = [100 * Float64(_find(r, "avg_h")["p_l2"]) for r in ratios]
pb_avg_grad = [100 * Float64(_find(r, "avg_grad")["p_l2_box"]) for r in ratios]
pb_avg_h = [100 * Float64(_find(r, "avg_h")["p_l2_box"]) for r in ratios]

int_avg_grad = [Float64(_find(r, "avg_grad")["rhs_interaction_s"]) for r in ratios]
int_avg_h = [Float64(_find(r, "avg_h")["rhs_interaction_s"]) for r in ratios]
spd_int = [Float64(_find(r, "avg_h")["speedup_rhs_interaction"]) for r in ratios]
spd_wall = [Float64(_find(r, "avg_h")["speedup_wall"]) for r in ratios]

p1 = plot(; title="(a) Velocity L2 error", titlelocation=:left,
          xlabel="spacing ratio r", ylabel="velocity L2 error [%]",
          xticks=(x_pos, x_lbl), ylims=(0, max(maximum(v_avg_grad), maximum(v_avg_h),
                                               maximum(vb_avg_grad), maximum(vb_avg_h)) * 1.28),
          legend=:topleft)
grouped_bars!(p1, x_pos,
              [v_avg_grad, v_avg_h, vb_avg_grad, vb_avg_h],
              ["(∇W(h_i)+∇W(h_j))/2 (dom)", "∇W(r, h_ij) (dom)",
               "(∇W(h_i)+∇W(h_j))/2 (box)", "∇W(r, h_ij) (box)"],
              [COL_BLUE, COL_VERMILLION, COL_SKY, COL_ORANGE];
              group_width=0.76,
              annots=[[@sprintf("%.2f", x) for x in v_avg_grad],
                      [@sprintf("%.2f", x) for x in v_avg_h],
                      [@sprintf("%.2f", x) for x in vb_avg_grad],
                      [@sprintf("%.2f", x) for x in vb_avg_h]],
              annot_fontsize=6)

p2 = plot(; title="(b) Pressure L2 error", titlelocation=:left,
          xlabel="spacing ratio r", ylabel="pressure L2 error [%]",
          xticks=(x_pos, x_lbl), ylims=(0, max(maximum(p_avg_grad), maximum(p_avg_h),
                                               maximum(pb_avg_grad), maximum(pb_avg_h)) * 1.28),
          legend=:topleft)
grouped_bars!(p2, x_pos,
              [p_avg_grad, p_avg_h, pb_avg_grad, pb_avg_h],
              ["(∇W(h_i)+∇W(h_j))/2 (dom)", "∇W(r, h_ij) (dom)",
               "(∇W(h_i)+∇W(h_j))/2 (box)", "∇W(r, h_ij) (box)"],
              [COL_BLUE, COL_VERMILLION, COL_SKY, COL_ORANGE];
              group_width=0.76,
              annots=[[@sprintf("%.1f", x) for x in p_avg_grad],
                      [@sprintf("%.1f", x) for x in p_avg_h],
                      [@sprintf("%.1f", x) for x in pb_avg_grad],
                      [@sprintf("%.1f", x) for x in pb_avg_h]],
              annot_fontsize=6)

p3 = plot(; title="(c) RHS interaction time", titlelocation=:left,
          xlabel="spacing ratio r", ylabel="RHS interaction time [s]",
          xticks=(x_pos, x_lbl),
          ylims=(0, max(maximum(int_avg_grad), maximum(int_avg_h)) * 1.28),
          legend=:topright)
grouped_bars!(p3, x_pos,
              [int_avg_grad, int_avg_h],
              ["(∇W(h_i)+∇W(h_j))/2", "∇W(r, h_ij)"],
              [COL_BLUE, COL_VERMILLION];
              group_width=0.62,
              annots=[[@sprintf("%.2fs", x) for x in int_avg_grad],
                      [@sprintf("%.2fs\n(%.2fx int\n%.2fx all)", x, si, sw)
                       for (x, si, sw) in zip(int_avg_h, spd_int, spd_wall)]],
              annot_fontsize=6)

plt = plot(p1, p2, p3; layout=(1, 3), size=(1440, 450),
           plot_title="E1 Kernel Derivative Check: (∇W(h_i)+∇W(h_j))/2 vs. ∇W(r, h_ij) (n = $n)")
save_figure(plt, cfg.out_dir, "tgv_kernel_grad$(cfg.suffix)"; dpi=cfg.dpi)
