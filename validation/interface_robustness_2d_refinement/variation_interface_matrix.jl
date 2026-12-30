# R1-R5 Interface Robustness matrix study (F1 / Setting I).
#
# Runs the key variants from `investigations/interface-robustness/dev/interface/INTERFACE.md`
# under frozen F1 / Setting I defaults:
# - U_coarse / U_fine : uniform controls
# - R1 (C)            : coarse walls and open boundaries, box refined away from boundaries
# - R2 (P, E1, F2)    : fine walls and open boundaries
# - R3 (A4, B4, A5, B5): boundary spacing outside [min_spacing, max_spacing]
# - R4 (A1, B1, A3, B3): unequal wall and open-boundary spacings inside [min, max]
# - R5 (F1)           : solution criterion (full-height box) conflicting with coarse wall
#
# Usage:
#   julia --project=run -t 4 validation/interface_robustness_2d_refinement/variation_interface_matrix.jl [--quick] [--force] [--level=screen|fine|both] [--variants=ID1,ID2,...]

using TrixiParticles
using JSON
using Printf

const QUICK = "--quick" in ARGS
const FORCE = "--force" in ARGS
const BASE_VALIDATION = joinpath(@__DIR__,
                                 "validation_interface_robustness_2d_refinement.jl")

function _parse_level(args, quick)
    for a in args
        if startswith(a, "--level=")
            return Symbol(split(a, "="; limit=2)[2])
        end
    end
    return quick ? :screen : :both
end

function _parse_variants(args)
    for a in args
        if startswith(a, "--variants=")
            val = split(a, "="; limit=2)[2]
            parsed = filter(!isempty, String.(strip.(split(val, ","))))
            isempty(parsed) && error("Empty --variants= argument")
            return parsed
        end
    end
    return nothing
end

const LEVEL = _parse_level(ARGS, QUICK)
LEVEL in (:screen, :fine, :both) ||
    error("Invalid --level=$LEVEL (expected screen, fine, or both)")
const SELECTED_VARIANTS = _parse_variants(ARGS)

t_end = QUICK ? 0.25 : 3.0
t_window_start = QUICK ? 0.12 : 2.0
suffix = QUICK ? "_quick" : ""

# Variant specs: (; id, category, wall_f, ob_f, box_mode, spacing_override)
const QUICK_VARIANTS = [
    (; id="U_coarse", category="Ref", wall_f=2.0, ob_f=2.0, box_mode=:uniform, spacing=nothing),
    (; id="C",  category="R1", wall_f=2.0, ob_f=2.0, box_mode=:box,         spacing=nothing),
    (; id="P",  category="R2", wall_f=1.0, ob_f=1.0, box_mode=:box,         spacing=nothing),
    (; id="A4", category="R3", wall_f=0.5, ob_f=2.0, box_mode=:box,         spacing=nothing),
    (; id="A5", category="R3", wall_f=4.0, ob_f=2.0, box_mode=:box,         spacing=nothing),
    (; id="A1", category="R4", wall_f=1.0, ob_f=2.0, box_mode=:box,         spacing=nothing),
    (; id="B1", category="R4", wall_f=2.0, ob_f=1.0, box_mode=:box,         spacing=nothing),
    (; id="F1", category="R5", wall_f=2.0, ob_f=2.0, box_mode=:full_height, spacing=nothing),
]

const SCREEN_VARIANTS = [
    (; id="U_coarse", category="Ref", wall_f=2.0, ob_f=2.0, box_mode=:uniform, spacing=0.02),
    (; id="U_fine",   category="Ref", wall_f=1.0, ob_f=1.0, box_mode=:uniform, spacing=0.01),
    (; id="C",  category="R1", wall_f=2.0,  ob_f=2.0,  box_mode=:box,         spacing=nothing),
    (; id="P",  category="R2", wall_f=1.0,  ob_f=1.0,  box_mode=:box,         spacing=nothing),
    (; id="E1", category="R2", wall_f=1.0,  ob_f=1.0,  box_mode=:none,        spacing=nothing),
    (; id="F2", category="R2", wall_f=1.0,  ob_f=1.0,  box_mode=:full_height, spacing=nothing),
    (; id="A4", category="R3", wall_f=0.5,  ob_f=2.0,  box_mode=:box,         spacing=nothing),
    (; id="B4", category="R3", wall_f=2.0,  ob_f=0.5,  box_mode=:box,         spacing=nothing),
    (; id="A5", category="R3", wall_f=4.0,  ob_f=2.0,  box_mode=:box,         spacing=nothing),
    (; id="B5", category="R3", wall_f=2.0,  ob_f=4.0,  box_mode=:box,         spacing=nothing),
    (; id="A1", category="R4", wall_f=1.0,  ob_f=2.0,  box_mode=:box,         spacing=nothing),
    (; id="B1", category="R4", wall_f=2.0,  ob_f=1.0,  box_mode=:box,         spacing=nothing),
    (; id="A3", category="R4", wall_f=1.25, ob_f=2.0,  box_mode=:box,         spacing=nothing),
    (; id="B3", category="R4", wall_f=2.0,  ob_f=1.25, box_mode=:box,         spacing=nothing),
    (; id="F1", category="R5", wall_f=2.0,  ob_f=2.0,  box_mode=:full_height, spacing=nothing),
]

const FINE_VARIANTS = [
    (; id="U_coarse", category="Ref", wall_f=2.0, ob_f=2.0, box_mode=:uniform, spacing=0.01),
    (; id="U_fine",   category="Ref", wall_f=1.0, ob_f=1.0, box_mode=:uniform, spacing=0.005),
    (; id="C",  category="R1", wall_f=2.0,  ob_f=2.0, box_mode=:box,         spacing=nothing),
    (; id="P",  category="R2", wall_f=1.0,  ob_f=1.0, box_mode=:box,         spacing=nothing),
    (; id="E1", category="R2", wall_f=1.0,  ob_f=1.0, box_mode=:none,        spacing=nothing),
    (; id="F2", category="R2", wall_f=1.0,  ob_f=1.0, box_mode=:full_height, spacing=nothing),
    (; id="A1", category="R4", wall_f=1.0,  ob_f=2.0, box_mode=:box,         spacing=nothing),
    (; id="B1", category="R4", wall_f=2.0,  ob_f=1.0, box_mode=:box,         spacing=nothing),
    (; id="A3", category="R4", wall_f=1.25, ob_f=2.0, box_mode=:box,         spacing=nothing),
    (; id="F1", category="R5", wall_f=2.0,  ob_f=2.0, box_mode=:full_height, spacing=nothing),
]

levels_to_run = Tuple{String, Float64, Any}[]
if LEVEL in (:screen, :both)
    push!(levels_to_run, ("screen", 0.02, QUICK ? QUICK_VARIANTS : SCREEN_VARIANTS))
end
if LEVEL in (:fine, :both)
    push!(levels_to_run, ("fine", 0.01, FINE_VARIANTS))
end

all_rows = Dict{String, Any}[]

for (level_name, level_max_dx, all_variants) in levels_to_run
    variants = if isnothing(SELECTED_VARIANTS)
        all_variants
    else
        avail_ids = Set(v.id for v in all_variants)
        missing_ids = filter(id -> !(id in avail_ids), SELECTED_VARIANTS)
        isempty(missing_ids) ||
            error("Unknown variant(s) for level=$level_name: $(join(missing_ids, ", "))")
        [all_variants[findfirst(v -> v.id == id, all_variants)] for id in SELECTED_VARIANTS]
    end

    level_rows = Dict{String, Any}[]
    c_v_l2 = nothing

    for v in variants
        dx_max = isnothing(v.spacing) ? level_max_dx : v.spacing
        run_name = "iface_$(level_name)_$(v.id)$(suffix)"
        res = trixi_include(@__MODULE__, BASE_VALIDATION;
                            replace_assignments_recursive=false,
                            variant_id=v.id,
                            category=v.category,
                            max_spacing=dx_max,
                            wall_spacing_factor=v.wall_f,
                            ob_spacing_factor=v.ob_f,
                            box_mode=v.box_mode,
                            t_end,
                            t_window_start,
                            run_name,
                            force_rerun=FORCE)
        s = res["summary"]
        if v.id == "C" && s["status"] == "completed" && !isnothing(s["v_l2"])
            c_v_l2 = s["v_l2"]
        end
        row = Dict{String, Any}("level" => level_name,
                                "level_max_spacing" => level_max_dx,
                                "variant_id" => v.id,
                                "category" => v.category,
                                "box_mode" => string(v.box_mode),
                                "wall_spacing_factor" => v.wall_f,
                                "ob_spacing_factor" => v.ob_f,
                                "run_name" => run_name,
                                "summary" => s)
        push!(level_rows, row)
        push!(all_rows, row)
    end

    println("\n=== Interface Robustness Matrix: $level_name (max_dx=$level_max_dx, t_end=$t_end) ===")
    @printf("%-9s %-4s %-10s %-10s %5s | %7s %7s %8s | %5s %6s %7s %13s %6s\n",
            "Variant", "Cat", "dw/dob", "Status", "t_end",
            "v_l2%", "vsC%", "dpdx%", "wall", "depth", "h_rat", "mass_min..max", "steps")
    println("-"^112)

    for row in level_rows
        s = row["summary"]
        dw_dob = row["box_mode"] == "uniform" ? "uniform" :
                 @sprintf("%g/%g", row["wall_spacing_factor"], row["ob_spacing_factor"])
        t_str = isnothing(s["t_end"]) ? "  --" : @sprintf("%5.2f", s["t_end"])
        vl2_str = isnothing(s["v_l2"]) ? "     --" : @sprintf("%7.3f", 100 * s["v_l2"])
        vs_c_str = (isnothing(c_v_l2) || isnothing(s["v_l2"]) || s["status"] != "completed") ?
                   "     --" : @sprintf("%+7.1f", 100 * (s["v_l2"] / c_v_l2 - 1))
        dpdx_str = isnothing(s["dpdx_error"]) ? "      --" :
                   @sprintf("%+8.2f", 100 * s["dpdx_error"])
        wall_str = isnothing(s["n_wall_max"]) ? "   --" : @sprintf("%5d", s["n_wall_max"])
        depth_str = isnothing(s["wall_depth_max"]) ? "    --" :
                    @sprintf("%6.2f", s["wall_depth_max"])
        hrat_str = isnothing(s["h_max_ratio"]) ? "     --" :
                   @sprintf("%7.2f", s["h_max_ratio"])
        mass_str = (isnothing(s["mass_ratio_min"]) || isnothing(s["mass_ratio_max"])) ?
                   "           --" :
                   @sprintf("%.3f..%.3f", s["mass_ratio_min"], s["mass_ratio_max"])
        steps_str = isnothing(s["n_steps"]) ? "    --" : @sprintf("%6d", s["n_steps"])

        @printf("%-9s %-4s %-10s %-10s %s | %s %s %s | %s %s %s %s %s\n",
                row["variant_id"], row["category"], dw_dob, s["status"], t_str,
                vl2_str, vs_c_str, dpdx_str, wall_str, depth_str, hrat_str,
                mass_str, steps_str)
    end
end

out_dir = joinpath(@__DIR__, "out")
mkpath(out_dir)
summary_path = joinpath(out_dir, "summary_interface_matrix$(suffix).json")
open(summary_path, "w") do io
    JSON.print(io,
               Dict("study" => "interface_robustness_matrix",
                    "quick" => QUICK,
                    "level" => string(LEVEL),
                    "t_end" => t_end,
                    "t_window_start" => t_window_start,
                    "rows" => all_rows),
               2)
end
println("\nSummary written to: $summary_path")
