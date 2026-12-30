# Shared metrics, reference loader, and Okabe-Ito plotting helpers for E3 Vortex Street.

ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")

using Plots
using JSON
using Printf
using Statistics: mean, median

# Okabe-Ito palette matching thesis/figures/plotstyle.tex
const COL_BLUE = RGB(0 / 255, 114 / 255, 178 / 255)        # uniform
const COL_VERMILLION = RGB(213 / 255, 94 / 255, 0 / 255)   # refined / vorticity
const COL_SKY = RGB(86 / 255, 180 / 255, 233 / 255)        # spatial / secondary
const COL_GREEN = RGB(0 / 255, 158 / 255, 115 / 255)       # reference d/200
const COL_PURPLE = RGB(204 / 255, 121 / 255, 167 / 255)    # reference d/100
const COL_ORANGE = RGB(230 / 255, 159 / 255, 0 / 255)      # tree NHS / highlight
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

function _peak_strouhal_dft(tw, yw, D, U)
    n = length(yw)
    n < 6 && return NaN
    dt_med = median(diff(tw))
    yc = yw .- mean(yw)
    all(iszero, yc) && return NaN
    k_max = div(n, 2)
    best_k = 1
    best_mag = -1.0
    for k in 1:k_max
        omega = 2.0 * pi * k / n
        re = 0.0
        im = 0.0
        @inbounds for j in 1:n
            ang = omega * (j - 1)
            re += yc[j] * cos(ang)
            im -= yc[j] * sin(ang)
        end
        mag = re * re + im * im
        if mag > best_mag
            best_mag = mag
            best_k = k
        end
    end
    freq = best_k / (n * dt_med)
    return freq * D / U
end

function compute_ref_shedding_metrics(t, cd, cl, vy; t_start=10.0, t_end=20.0,
                                      D=0.1, U=1.0, smooth_window=0.05, hysteresis=0.5)
    mask = (t .>= t_start - 1e-10) .& (t .<= t_end + 1e-10)
    tw = t[mask]
    cdw = cd[mask]
    clw = cl[mask]
    vyw = vy[mask]

    dt_med = median(diff(tw))
    half_k = max(0, floor(Int, 0.5 * smooth_window / dt_med))
    n = length(clw)
    cl_s = similar(clw)
    for i in 1:n
        lo = max(1, i - half_k)
        hi = min(n, i + half_k)
        cl_s[i] = mean(@view clw[lo:hi])
    end

    cl_c = cl_s .- mean(cl_s)
    rms = sqrt(mean(abs2, cl_c))
    cl_rms2 = sqrt(2.0) * rms

    armed = false
    crossings = Float64[]
    for i in 2:n
        if cl_c[i - 1] < -hysteresis * rms
            armed = true
        end
        if armed && cl_c[i - 1] <= 0.0 && cl_c[i] > 0.0
            frac = -cl_c[i - 1] / (cl_c[i] - cl_c[i - 1])
            push!(crossings, tw[i - 1] + frac * (tw[i] - tw[i - 1]))
            armed = false
        end
    end

    st_vy_fft = _peak_strouhal_dft(tw, vyw, D, U)

    n_periods = max(0, length(crossings) - 1)
    if n_periods >= 1
        mean_T = (crossings[end] - crossings[1]) / n_periods
        strouhal = D / (U * mean_T)
        mp = (tw .>= crossings[1]) .& (tw .<= crossings[end])
        cd_mean = mean(cdw[mp])
        amps = [0.5 * (maximum(cl_s[(tw .>= crossings[j]) .& (tw .<= crossings[j + 1])]) -
                       minimum(cl_s[(tw .>= crossings[j]) .& (tw .<= crossings[j + 1])]))
                for j in 1:n_periods]
        cl_amp = mean(amps)
    else
        strouhal = NaN
        cd_mean = mean(cdw)
        cl_amp = NaN
    end

    return Dict{String, Any}("t_start" => tw[1], "t_end" => tw[end],
                             "n_periods" => n_periods, "cd_mean" => cd_mean,
                             "cl_amp" => cl_amp, "cl_rms2" => cl_rms2,
                             "strouhal" => strouhal, "strouhal_vy_fft" => st_vy_fft,
                             "t" => tw, "cd" => cdw, "cl" => clw, "wake_vy" => vyw)
end

function load_reference_metrics(in_dir; t_start=10.0, t_end=20.0)
    refs = Dict{String, Any}()
    for (key, fname) in (("d200", "validation_result_vortex_street_edac_200.json"),
                         ("d100", "validation_result_vortex_street_edac_100.json"))
        path = joinpath(in_dir, fname)
        isfile(path) || continue
        d = JSON.parsefile(path)
        t = Float64.(d["drag_coefficient_fluid_1"]["time"])
        cd = Float64.(d["drag_coefficient_fluid_1"]["values"])
        cl = Float64.(d["lift_coefficient_fluid_1"]["values"])
        vy = Float64.(d["wake_velocity_y_fluid_1"]["values"])
        n_mean = mean(Float64.(d["n_fluid_particles_fluid_1"]["values"]))
        m = compute_ref_shedding_metrics(t, cd, cl, vy; t_start, t_end)
        m["n_particles_mean"] = n_mean
        refs[key] = m
    end
    return refs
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
