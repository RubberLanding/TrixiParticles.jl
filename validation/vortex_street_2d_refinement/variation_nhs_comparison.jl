# Study N: Tree NHS vs. Grid NHS & Timing Breakdown at fixed D/dx_min (E3, Setting I).
#
# Compares Uniform Fine + Grid NHS vs. Refined + Grid NHS vs. Refined + Tree NHS
# across spacing ratios r in {2, 4, 8}, recording accuracy, particle count,
# wall-clock cost per simulated second, per-particle per-stage timings, and detailed
# refinement phase/substep breakdowns.
#
# Usage:
#   julia --project=run -t 8 validation/vortex_street_2d_refinement/variation_nhs_comparison.jl [--quick] [--force] [--no-ratio8] [--from-existing]

using TrixiParticles
using JSON
using Printf
using Statistics: mean

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const NO_RATIO8 = "--no-ratio8" in ARGS
const FROM_EXISTING = "--from-existing" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__, "validation_vortex_street_2d_refinement.jl")

include(joinpath(@__DIR__, "plot_common.jl"))

if FROM_EXISTING
    # Load timing helper definitions without running a simulation or overwriting `resolution`
    let src = read(BASE_VALIDATION, String)
        idx = findfirst("# ==== Cache & Execution", src)
        isnothing(idx) && error("Could not locate Cache & Execution marker in $BASE_VALIDATION")
        include_string(@__MODULE__, src[1:first(idx) - 1], BASE_VALIDATION)
    end
end

resolution = QUICK ? 10 : 40
ratios = QUICK ? [2, 4] : (NO_RATIO8 ? [2, 4] : [2, 4, 8])
t_end = QUICK ? 0.4 : 20.0
t_window_start = QUICK ? 0.1 : 10.0
suffix = QUICK ? "_quick" : ""
out_dir = joinpath(@__DIR__, "out")

function _load_or_run(r, nhs_type, rname)
    if FROM_EXISTING
        path = joinpath(out_dir, "$(rname).json")
        isfile(path) || error("Missing existing run JSON for --from-existing: $path")
        d = JSON.parsefile(path)
        if !@isdefined(_extract_timing_breakdown_from_tree)
            # Load only helper functions by evaluating validation script's helpers? No, include once:
            error("Internal error: timing helpers not loaded")
        end
        ts = d["time_series"]
        n_mean_all = isempty(ts) ? 0.0 : mean(row["n_particles"] for row in ts)
        sim_t = Float64(d["metadata"]["parameters"]["t_end"])
        d["summary"]["timing_breakdown"] = _extract_timing_breakdown_from_tree(d["timing"],
                                                                              sim_t,
                                                                              n_mean_all).breakdown
        return d
    end
    return trixi_include(@__MODULE__, BASE_VALIDATION;
                         replace_assignments_recursive=false,
                         resolution, resolution_ratio=r, nhs_type,
                         criteria=:vorticity, t_end, t_window_start,
                         run_name=rname, force_rerun=FORCE)
end

uni_run = _load_or_run(1, :grid, "studyN_uniform_D$(resolution)_grid$(suffix)")

runs = Dict{Tuple{Int, Symbol}, Any}()
for r in ratios, nhs_type in (:grid, :tree)
    rname = "studyN_refined_D$(resolution)_r$(r)_$(nhs_type)$(suffix)"
    runs[(r, nhs_type)] = _load_or_run(r, nhs_type, rname)
end

refs = load_reference_metrics(out_dir; t_start=10.0, t_end=20.0)
ref200 = get(refs, "d200", nothing)

_val(x) = isnothing(x) ? NaN : Float64(x)
_rel_err(v, r) = (isnothing(v) || isnothing(r) || isnan(_val(v)) || isnan(_val(r)) || r == 0) ?
                 NaN : 100.0 * (v - r) / r
fmt_pct(x) = isnan(x) ? "     --" : @sprintf("%+6.2f%%", x)

uni_n = uni_run["summary"]["n_particles_mean"]
uni_s = uni_run["summary"]["wall_s_per_sim_s"]

rows = Dict{String, Any}[]
function _push_row!(label, r_val, nhs_sym, run_dict)
    s = run_dict["summary"]
    tb = s["timing_breakdown"]
    cd = _val(s["cd_mean"])
    cl = _val(s["cl_amp"])
    st = _val(s["strouhal"])
    cd_e = _rel_err(cd, isnothing(ref200) ? NaN : ref200["cd_mean"])
    cl_e = _rel_err(cl, isnothing(ref200) ? NaN : ref200["cl_amp"])
    st_e = _rel_err(st, isnothing(ref200) ? NaN : ref200["strouhal"])
    n_red = uni_n / s["n_particles_mean"]
    speedup = uni_s / s["wall_s_per_sim_s"]

    push!(rows,
          Dict("label" => label,
               "resolution" => resolution,
               "ratio" => r_val,
               "nhs_type" => string(nhs_sym),
               "cd_mean" => s["cd_mean"],
               "cl_amp" => s["cl_amp"],
               "cl_rms2" => s["cl_rms2"],
               "strouhal" => s["strouhal"],
               "cd_err_pct" => isnan(cd_e) ? nothing : cd_e,
               "cl_err_pct" => isnan(cl_e) ? nothing : cl_e,
               "st_err_pct" => isnan(st_e) ? nothing : st_e,
               "n_particles_mean" => s["n_particles_mean"],
               "n_reduction" => n_red,
               "wall_s_per_sim_s" => s["wall_s_per_sim_s"],
               "speedup" => speedup,
               "timing_breakdown" => tb))
end

_push_row!("uniform D$resolution (Grid)", 1, :grid, uni_run)
for r in ratios, nhs_type in (:grid, :tree)
    nhs_lbl = nhs_type == :grid ? "Grid" : "Tree"
    _push_row!("r=$r ($nhs_lbl)", r, nhs_type, runs[(r, nhs_type)])
end

println("\n=== E3 NHS Comparison: Accuracy & Payoff (D/dx_min=$resolution, t_end=$t_end) ===")
@printf("%-22s | %7s %7s | %7s %7s | %7s %7s | %8s %6s | %7s %6s\n",
        "case", "Cd", "err%", "Cl_amp", "err%", "St", "err%", "N_mean", "N_red", "s/sim-s", "speedup")
println("-"^112)
for row in rows
    @printf("%-22s | %7.4f %s | %7.4f %s | %7.4f %s | %8.0f %5.2fx | %7.2f %5.2fx\n",
            row["label"],
            _val(row["cd_mean"]), fmt_pct(_val(row["cd_err_pct"])),
            _val(row["cl_amp"]), fmt_pct(_val(row["cl_err_pct"])),
            _val(row["strouhal"]), fmt_pct(_val(row["st_err_pct"])),
            row["n_particles_mean"], row["n_reduction"],
            row["wall_s_per_sim_s"], row["speedup"])
end

println("\n=== E3 Timing Breakdown (D/dx_min=$resolution, t_end=$t_end) ===")
@printf("%-22s | %13s | %13s | %13s | %13s | %8s\n",
        "case", "RHS [s/s (%)]", "NHS [s/s (%)]", "Ref [s/s (%)]", "Oth [s/s (%)]", "Total[s]")
println("-"^96)
for row in rows
    tb = row["timing_breakdown"]
    @printf("%-22s | %6.2f (%4.1f%%) | %6.2f (%4.1f%%) | %6.2f (%4.1f%%) | %6.2f (%4.1f%%) | %8.2f\n",
            row["label"],
            tb["rhs_s_per_sim_s"], tb["rhs_pct"],
            tb["nhs_s_per_sim_s"], tb["nhs_pct"],
            tb["refinement_s_per_sim_s"], tb["refinement_pct"],
            tb["other_s_per_sim_s"], tb["other_pct"],
            tb["total_timed_s"])
end

println("\n=== E3 Per-Particle Timing [ns / (particle * stage)] ===")
@printf("%-22s | %7s %7s | %7s %7s %7s %7s | %9s | %6s %5s\n",
        "case", "RHS_int", "RHS_upd", "NHS", "Ref", "Other", "Total", "Ref[us/pc]", "kicks", "refs")
println("-"^102)
for row in rows
    tb = row["timing_breakdown"]
    @printf("%-22s | %7.1f %7.1f | %7.1f %7.1f %7.1f %7.1f | %9.2f | %6d %5d\n",
            row["label"],
            tb["rhs_interaction_ns_per_particle_stage"],
            tb["rhs_system_update_ns_per_particle_stage"] + tb["drift_ns_per_particle_stage"],
            tb["nhs_ns_per_particle_stage"],
            tb["refinement_ns_per_particle_stage"],
            tb["other_ns_per_particle_stage"],
            tb["total_timed_ns_per_particle_stage"],
            tb["refinement_us_per_particle_call"],
            Int(tb["kick_ncalls"]),
            Int(tb["refinement_ncalls"]))
end

refined_rows = filter(r -> Int(r["ratio"]) > 1 && !isempty(r["timing_breakdown"]["refinement_breakdown"]), rows)
if !isempty(refined_rows)
    println("\n=== E3 Refinement Phase Breakdown (% of refinement time / ms per call) ===")
    @printf("%-16s | %11s | %11s | %11s | %11s | %11s | %11s | %11s | %11s\n",
            "case", "shift", "upd_sys", "upd_shift", "criteria", "t_spacing", "merge", "split", "other")
    println("-"^126)
    for row in refined_rows
        ph = row["timing_breakdown"]["refinement_breakdown"]["phases"]
        _fmt(k) = @sprintf("%4.1f%% %4.0fms", ph[k]["pct_of_refinement"], ph[k]["ms_per_call"])
        @printf("%-16s | %11s | %11s | %11s | %11s | %11s | %11s | %11s | %11s\n",
                row["label"], _fmt("shift"), _fmt("update_systems"), _fmt("update_shifting"),
                _fmt("criteria"), _fmt("target_spacing"), _fmt("merge"), _fmt("split"), _fmt("other"))
    end

    println("\n=== E3 Refinement Substeps (% of parent phase / ms per refinement call) ===")
    for row in refined_rows
        rb = row["timing_breakdown"]["refinement_breakdown"]
        sh = rb["shift_substeps"]
        mg = rb["merge_substeps"]
        sp = rb["split_substeps"]
        println("-- ", row["label"], " --")
        @printf("  shift  : comp=%4.1f%% (%.1fms), apply_nhs=%4.1f%% (%.1fms), apply_oth=%4.1f%% (%.1fms), corr=%4.1f%% (%.1fms), h=%4.1f%% (%.1fms), nhs+rad=%4.1f%% (%.1fms)\n",
                sh["compute_shift"]["pct_of_parent"], sh["compute_shift"]["ms_per_refinement_call"],
                sh["apply_shift_update_self_nhs"]["pct_of_parent"], sh["apply_shift_update_self_nhs"]["ms_per_refinement_call"],
                sh["apply_shift_other"]["pct_of_parent"], sh["apply_shift_other"]["ms_per_refinement_call"],
                sh["correct_properties"]["pct_of_parent"], sh["correct_properties"]["ms_per_refinement_call"],
                sh["smoothing_lengths"]["pct_of_parent"], sh["smoothing_lengths"]["ms_per_refinement_call"],
                sh["update_nhs_and_radii"]["pct_of_parent"], sh["update_nhs_and_radii"]["ms_per_refinement_call"])
        @printf("  merge  : partners=%4.1f%% (%.1fms), self_nhs=%4.1f%% (%.1fms), nhs=%4.1f%% (%.1fms), apply+cnt=%4.1f%% (%.1fms)\n",
                mg["merge_partners"]["pct_of_parent"], mg["merge_partners"]["ms_per_refinement_call"],
                mg["update_self_nhs"]["pct_of_parent"], mg["update_self_nhs"]["ms_per_refinement_call"],
                mg["update_nhs"]["pct_of_parent"], mg["update_nhs"]["ms_per_refinement_call"],
                mg["apply_merging_and_count"]["pct_of_parent"], mg["apply_merging_and_count"]["ms_per_refinement_call"])
        @printf("  split  : cand=%4.1f%% (%.1fms), apply=%4.1f%% (%.1fms), nhs=%4.1f%% (%.1fms), resize=%4.1f%% (%.1fms)\n",
                sp["candidates"]["pct_of_parent"], sp["candidates"]["ms_per_refinement_call"],
                sp["apply_splitting"]["pct_of_parent"], sp["apply_splitting"]["ms_per_refinement_call"],
                sp["update_nhs"]["pct_of_parent"], sp["update_nhs"]["ms_per_refinement_call"],
                sp["resize_systems"]["pct_of_parent"], sp["resize_systems"]["ms_per_refinement_call"])
    end
end

mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_nhs_comparison$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io, Dict("study" => "nhs_comparison", "quick" => QUICK,
                        "resolution" => resolution, "ratios" => ratios,
                        "t_end" => t_end, "t_window_start" => t_window_start,
                        "rows" => rows), 2)
end
println("Summary written to: $summary_path")
