# Author: Kentaro Matsunaga (kenmat@g.ucla.edu)
# Claude (Anthropic) was used to standardize formatting and annotation across all scripts.
#
# circuitscape_pairwise_resistance.jl. Runs pairwise Circuitscape.jl on every
# INI file that the surfaces stage of circuitscape_resistance.R wrote for one
# buffer, and logs the status and run time of each surface.
#
# Inputs:  $OUT_DIR/sdm/circuitscape/buffer_<km>km/ini/<surface>.ini (and the
#          surfaces/*.asc grids they name), with <km> from $CS_BUFFER_KM
#          (default 20)
# Outputs: $OUT_DIR/sdm/circuitscape/buffer_<km>km/out/<surface>_resistances.out,
#          <surface>_resistances_3columns.out, and run_log.tsv
# Usage:   CS_BUFFER_KM=20 julia circuitscape_pairwise_resistance.jl
#          [buffer folder ...] [--overwrite]

### One-time setup:
###   julia -e 'using Pkg; Pkg.add("Circuitscape")'
###
### With no folder argument, the buffer folder is
### $OUT_DIR/sdm/circuitscape/buffer_<km>km/, found from OUT_DIR and
### CS_BUFFER_KM exactly as circuitscape_resistance.R finds it, so use the
### same CS_BUFFER_KM for both. One or more buffer folders may be given
### instead. Surfaces that already have results are skipped; add --overwrite
### to rerun them. The INI files hold absolute paths, so the working folder
### does not matter.

using Circuitscape
using Dates
using Printf

const REPO    = @__DIR__
const OUT_DIR = get(ENV, "OUT_DIR", joinpath(REPO, "results"))

args      = filter(a -> !startswith(a, "--"), ARGS)
overwrite = "--overwrite" in ARGS

### Buffer folder named as in circuitscape_resistance.R:
### sprintf("buffer_%gkm", as.numeric(CS_BUFFER_KM)).
run_dirs = if isempty(args)
    buffer_km = tryparse(Float64, get(ENV, "CS_BUFFER_KM", "20"))
    (buffer_km === nothing || !(buffer_km > 0)) && error("CS_BUFFER_KM must be a positive number")
    [joinpath(OUT_DIR, "sdm", "circuitscape", @sprintf("buffer_%gkm", buffer_km))]
else
    [abspath(a) for a in args]
end
for d in run_dirs
    isdir(joinpath(d, "ini")) || error("no ini folder in $d; run circuitscape_resistance.R surfaces first")
end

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

println("\nDone. Next: Rscript circuitscape_resistance.R matrices (same CS_BUFFER_KM)")
