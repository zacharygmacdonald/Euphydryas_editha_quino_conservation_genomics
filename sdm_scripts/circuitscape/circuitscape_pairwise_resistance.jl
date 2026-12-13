### Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
### Claude (Anthropic) was used to standardize formatting and annotation across all scripts.

### Runs pairwise Circuitscape.jl on every INI file written by
### circuitscape_resistance.R surfaces.
###
### One-time setup:
###   julia -e 'using Pkg; Pkg.add("Circuitscape")'
###
### Run (the INI files hold absolute paths, so the working folder does not
### matter):
###   julia circuitscape/circuitscape_pairwise_resistance.jl
###       every buffer folder (circuitscape/buffer_*km/), skipping surfaces
###       already finished
###   julia circuitscape/circuitscape_pairwise_resistance.jl circuitscape/buffer_50km
###       one buffer folder only
###   add --overwrite to rerun surfaces that already have results

using Circuitscape
using Dates

args      = filter(a -> !startswith(a, "--"), ARGS)
overwrite = "--overwrite" in ARGS

run_dirs = if isempty(args)
    filter(d -> isdir(d) && startswith(basename(d), "buffer_"),
           readdir(@__DIR__(); join = true))
else
    [abspath(a) for a in args]
end
isempty(run_dirs) && error("no buffer_*km folders found; run circuitscape_resistance.R surfaces first")

function run_folder(run_dir, overwrite)
    ini_dir = joinpath(run_dir, "ini")
    out_dir = joinpath(run_dir, "out")
    mkpath(out_dir)
    inis = sort(filter(f -> endswith(f, ".ini"), readdir(ini_dir; join = true)))
    if isempty(inis)
        println("no INI files in $ini_dir; skipping")
        return
    end
    println("\n== $(basename(run_dir)): $(length(inis)) INI files")

    log_file = joinpath(out_dir, "run_log.tsv")
    isfile(log_file) || write(log_file, "surface\tstatus\tseconds\ttime\n")

    for ini in inis
        name   = splitext(basename(ini))[1]
        result = joinpath(out_dir, name * "_resistances.out")
        if isfile(result) && !overwrite
            println("skip  $name")
            continue
        end
        print("run   $name ... ")
        status = "ok"
        t = @elapsed try
            compute(ini)
        catch err
            status = "error: " * replace(sprint(showerror, err), r"\s+" => " ")
        end
        if status == "ok" && !isfile(result)
            status = "error: no resistances file written"
        end
        println(status == "ok" ? "$(round(t; digits = 1)) s" : status)
        open(log_file, "a") do io
            println(io, join([name, status, round(t; digits = 1), now()], '\t'))
        end
    end
end

for d in run_dirs
    run_folder(d, overwrite)
end

println("\nDone. Next: Rscript circuitscape/circuitscape_resistance.R matrices (same CS_BUFFER_KM)")
