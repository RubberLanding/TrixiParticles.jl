# Shared plotting helpers and thesis Okabe-Ito styling for E2 Poiseuille validation figures.

ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")

using Plots
using JSON
using Printf

# Okabe-Ito palette matching thesis/figures/plotstyle.tex
const COL_BLUE = RGB(0 / 255, 114 / 255, 178 / 255)        # uniform
const COL_VERMILLION = RGB(213 / 255, 94 / 255, 0 / 255)   # refined / Setting I
const COL_SKY = RGB(86 / 255, 180 / 255, 233 / 255)        # secondary
const COL_GREEN = RGB(0 / 255, 158 / 255, 115 / 255)       # Setting F / Morris eps=1e-2 / grad
const COL_PURPLE = RGB(204 / 255, 121 / 255, 167 / 255)    # psteq / Adami
const COL_ORANGE = RGB(230 / 255, 159 / 255, 0 / 255)      # eq15_default_pst / box
const COL_GRAY = RGB(102 / 255, 102 / 255, 102 / 255)
const COL_BLACK = RGB(0, 0, 0)

function apply_plot_defaults!()
    default(;
            fontfamily="sans-serif",
            titlefontsize=10,
            guidefontsize=9,
            tickfontsize=8,
            legendfontsize=8,
            linewidth=1.8,
            markersize=4.5,
            grid=true,
            gridalpha=0.25,
            framestyle=:box,
            legend_background_color=nothing,
            legend_foreground_color=nothing)
end

function parse_plot_args(args, script_dir)
    quick = false
    in_dir = joinpath(script_dir, "out")
    out_dir = joinpath(script_dir, "plots")
    dpi = 200

    for a in args
        if a == "--quick"
            quick = true
        elseif startswith(a, "--in-dir=")
            in_dir = split(a, "="; limit=2)[2]
        elseif startswith(a, "--out-dir=")
            out_dir = split(a, "="; limit=2)[2]
        elseif startswith(a, "--dpi=")
            dpi = parse(Int, split(a, "="; limit=2)[2])
        end
    end

    return (; quick, in_dir, out_dir, dpi, suffix=quick ? "_quick" : "")
end

function load_json_or_hint(path, hint)
    if !isfile(path)
        error("Missing data file: $path\nRun `$hint` first to generate it.")
    end
    return JSON.parsefile(path)
end

function save_figure(plt, out_dir, stem; dpi=200)
    mkpath(out_dir)
    png_path = joinpath(out_dir, "$(stem).png")
    pdf_path = joinpath(out_dir, "$(stem).pdf")
    plot!(plt; dpi)
    savefig(plt, png_path)
    savefig(plt, pdf_path)
    println("Saved: ", png_path)
    println("Saved: ", pdf_path)
    return png_path, pdf_path
end

function add_reference_slopes!(p, x_ref, y_ref, x_min, x_max)
    xs = [x_min, x_max]
    y1 = [y_ref * (x / x_ref) for x in xs]
    y2 = [y_ref * (x / x_ref)^2 for x in xs]
    plot!(p, xs, y1; color=COL_GRAY, linestyle=:dash, linewidth=1.0, label="1st order")
    plot!(p, xs, y2; color=COL_GRAY, linestyle=:dot, linewidth=1.0, label="2nd order")
end

function grouped_bars!(p, x_centers, series_vals, labels, colors;
                       group_width=0.78, annots=nothing, alphas=nothing,
                       annot_fontsize=7)
    n_series = length(series_vals)
    w = group_width / n_series
    for s in 1:n_series
        xs = [xc + (s - (n_series + 1) / 2) * w for xc in x_centers]
        ys = series_vals[s]
        alpha = isnothing(alphas) ? 0.92 : alphas[s]
        bar!(p, xs, ys; bar_width=w * 0.92, color=colors[s], fillalpha=alpha,
             linecolor=colors[s], label=labels[s])
        if !isnothing(annots)
            for (x, y, txt) in zip(xs, ys, annots[s])
                annotate!(p, x, y, text(txt, annot_fontsize, :bottom, COL_BLACK))
            end
        end
    end
end
