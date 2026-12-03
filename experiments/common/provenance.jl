# Provenance of a run: what is needed to understand and repeat it.
# The rules (which runs need a record, where they go) are in `experiments/REPRODUCIBILITY.md`.
#
#   include(joinpath(<path to experiments/common>, "provenance.jl"))
#
#   record = start_run(joinpath(@__DIR__, "runs"), "r30_none";
#                      parameters=Dict("n" => 30, "drift" => "none"), tier=2)
#   ...                                  # the run; write metrics and logs to record.directory
#   finish_run!(record; metrics=Dict("l2_t1" => 0.0269), main_metric="l2_t1")
#
# or, so that a failed run is recorded as failed:
#
#   with_run(joinpath(@__DIR__, "runs"), "r30_none"; parameters, tier=2) do record
#       ...
#       return Dict("l2_t1" => 0.0269)   # the metrics
#   end
#
# `start_run(index_directory, name)` creates `<index_directory>/<run id>/` (or uses
# `directory=...`) with
#   run.toml               commits and state of the repositories, environment, command,
#                          threads, host, start time, parameters, tier
#   diff_<role>.patch      uncommitted changes to tracked files of a repository (only if dirty;
#                          roles: TrixiParticles, PointNeighbors, script)
#   <script>               a copy of the script that was run (and of `copy_files`)
# The environment (`Project.toml` and `Manifest.toml`) is stored once per hash in
# `<index_directory>/environments/<hash>/`. `finish_run!` adds the end time, the status and
# the metrics to `run.toml` and appends one line to `<index_directory>/INDEX.csv`.

using Dates, SHA, TOML

struct RunRecord
    id::String
    directory::String
    index_directory::String
    started::DateTime
    data::Dict{String, Any}
end

function _git(dir, args...)
    try
        return readchomp(pipeline(`git -C $dir $(collect(args))`; stderr=devnull))
    catch
        return nothing
    end
end

# Commit, branch and state of the git repository that contains `dir`
function repository_info(dir)
    top = _git(dir, "rev-parse", "--show-toplevel")
    isnothing(top) && return Dict{String, Any}("path" => dir, "git" => false)

    status = something(_git(top, "status", "--porcelain=v1", "--untracked-files=all"), "")
    lines = filter(!isempty, split(status, '\n'))
    modified = [strip(line[4:end]) for line in lines if !startswith(line, "??")]
    # Untracked results are not interesting, untracked code is
    untracked = [strip(line[4:end]) for line in lines
                 if startswith(line, "??") &&
                    any(ext -> endswith(line, ext), (".jl", ".py", ".sh", ".toml"))]

    return Dict{String, Any}("path" => top, "git" => true,
                             "commit" => _git(top, "rev-parse", "HEAD"),
                             "branch" => _git(top, "rev-parse", "--abbrev-ref", "HEAD"),
                             "dirty" => !isempty(modified),
                             "modified" => modified, "untracked_code" => untracked)
end

function _loaded_package_directory(name)
    for (id, mod) in Base.loaded_modules
        id.name == name && return pkgdir(mod)
    end
    return nothing
end

# TOML can't store `nothing`, symbols, tuples, ...
_toml_value(x::Union{AbstractString, Integer, AbstractFloat, Bool}) = x
# Local time; TOML would write it with a "Z" (UTC)
_toml_value(x::DateTime) = string(x)
_toml_value(x::AbstractDict) = Dict{String, Any}(string(k) => _toml_value(v)
                                                 for (k, v) in x if !isnothing(v))
_toml_value(x::Union{AbstractVector, Tuple}) = [_toml_value(v) for v in x if !isnothing(v)]
_toml_value(x::AbstractFloat) = isfinite(x) ? x : string(x)
_toml_value(x) = string(x)

function _write_toml(file, data)
    open(file, "w") do io
        TOML.print(io, _toml_value(data); sorted=true)
    end
end

# Store `Project.toml` and `Manifest.toml` of the active environment once per hash
function _store_environment(index_directory)
    project = Base.active_project()
    (isnothing(project) || !isfile(project)) && return Dict{String, Any}()
    env_directory = dirname(project)
    manifests = filter(isfile,
                       joinpath.(env_directory,
                                 ["Manifest-v$(VERSION.major).$(VERSION.minor).toml",
                                  "JuliaManifest.toml", "Manifest.toml"]))
    files = [project; isempty(manifests) ? String[] : [first(manifests)]]
    hash = bytes2hex(sha256(reduce(vcat, read.(files))))[1:12]

    stored = joinpath(index_directory, "environments", hash)
    if !isdir(stored)
        mkpath(stored)
        foreach(file -> cp(file, joinpath(stored, basename(file))), files)
    end

    return Dict{String, Any}("project" => project, "hash" => hash,
                             "stored" => relpath(stored, index_directory))
end

"""
    start_run(index_directory, name; parameters=Dict(), tier=3, directory=nothing,
              script=PROGRAM_FILE, copy_files=String[])

Record the start of a run and return a `RunRecord`. The run directory is
`<index_directory>/<yyyymmdd-HHMMSS>_<name>` unless `directory` is given. `tier`: 1 for thesis
numbers, 2 for evidence of a decision, 3 for exploration (see `REPRODUCIBILITY.md`).
"""
function start_run(index_directory, name; parameters=Dict(), tier=3, directory=nothing,
                   script=PROGRAM_FILE, copy_files=String[])
    started = now()
    id = Dates.format(started, "yyyymmdd-HHMMSS") * "_" * name
    run_directory = something(directory, joinpath(index_directory, id))
    mkpath(run_directory)

    # Repositories by role. The script is usually in the TrixiParticles worktree; then it isn't
    # stored twice.
    roles = [("TrixiParticles", _loaded_package_directory("TrixiParticles")),
             ("PointNeighbors", _loaded_package_directory("PointNeighbors")),
             ("script", isempty(script) ? nothing : dirname(abspath(script)))]
    repositories = Dict{String, Any}()
    for (key, dir) in roles
        isnothing(dir) && continue
        info = repository_info(dir)
        # Entries marked `same_as` have no path (all roles share one repository in an export)
        same = [k for (k, v) in repositories if get(v, "path", nothing) == info["path"]]
        if !isempty(same)
            repositories[key] = Dict{String, Any}("same_as" => first(same))
            continue
        end
        repositories[key] = info

        if info["git"] && info["dirty"]
            diff = _git(info["path"], "diff", "HEAD")
            write(joinpath(run_directory, "diff_$key.patch"), something(diff, ""))
            @warn "Repository $key has uncommitted changes, stored in diff_$key.patch"
        end
        if info["git"] && !isempty(info["untracked_code"])
            @warn "Repository $key has untracked code (not stored unless in `copy_files`)" info["untracked_code"]
        end
    end

    for file in filter(isfile, [isempty(script) ? String[] : [script]; copy_files])
        cp(file, joinpath(run_directory, basename(file)); force=true)
    end

    data = Dict{String, Any}("id" => id, "name" => name, "tier" => tier,
                             "started" => started, "status" => "running",
                             "script" => isempty(script) ? "" : abspath(script),
                             "args" => ARGS, "working_directory" => pwd(),
                             "julia" => string(VERSION), "threads" => Threads.nthreads(),
                             "host" => gethostname(),
                             "environment" => _store_environment(index_directory),
                             "repositories" => repositories,
                             "parameters" => parameters)
    _write_toml(joinpath(run_directory, "run.toml"), data)

    return RunRecord(id, run_directory, index_directory, started, data)
end

_csv_field(x) = "\"" * replace(string(x), "\"" => "\"\"") * "\""

"""
    finish_run!(record; metrics=Dict(), main_metric=nothing, status="done")

Add the end time, the status and `metrics` to `run.toml` and append a line to `INDEX.csv`.
`main_metric` (a key of `metrics`) is also written to the index.
"""
function finish_run!(record::RunRecord; metrics=Dict(), main_metric=nothing,
                     status="done")
    finished = now()
    data = record.data
    data["finished"] = finished
    data["wall_time_s"] = Dates.value(finished - record.started) / 1000
    data["status"] = status
    data["metrics"] = metrics
    _write_toml(joinpath(record.directory, "run.toml"), data)

    tp = get(data["repositories"], "TrixiParticles", Dict{String, Any}())
    commit = get(tp, "git", false) ?
             tp["commit"][1:min(9, end)] * (tp["dirty"] ? "+dirty" : "") : ""
    main = isnothing(main_metric) ? "" :
           "$main_metric=$(get(metrics, main_metric, ""))"

    index = joinpath(record.index_directory, "INDEX.csv")
    is_new = !isfile(index)
    open(index, "a") do io
        is_new && println(io, "id,started,tier,status,script,args,commit,main_metric,directory")
        fields = [record.id, record.started, data["tier"], status,
                  basename(data["script"]), join(data["args"], " "), commit, main,
                  relpath(record.directory, record.index_directory)]
        println(io, join(_csv_field.(fields), ","))
    end

    return data
end

"""
    with_run(f, index_directory, name; main_metric=nothing, kwargs...)

`start_run`, then `f(record)`, then `finish_run!` with the metrics that `f` returns (a `Dict`,
or `nothing`). If `f` throws, the run is recorded as failed and the error is rethrown.
"""
function with_run(f, index_directory, name; main_metric=nothing, kwargs...)
    record = start_run(index_directory, name; kwargs...)
    try
        metrics = f(record)
        finish_run!(record; metrics=something(metrics, Dict()), main_metric)
        return metrics
    catch
        finish_run!(record; status="failed")
        rethrow()
    end
end
