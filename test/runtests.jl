# Lab test runner (admiral decisions 0008, 0009). Identical in every package: do not edit;
# declare groups in test_groups.toml and put tests in the group folders instead.
# GROUP: unset or "Core" runs Core; "QA" or "GPU,Long" runs those; "Everything" runs every
# declared group whose requirement is met on this machine. LAB_TEST_SUMMARY=<path> writes a
# TOML summary there, with each file's counts, seconds and compile_seconds (time spent compiling
# while it ran) under its group's `files`, and the process's peak memory (peak_gib).
# LAB_TEST_FILES="a.jl,long/b.jl" (record_tests.jl's parallel mode; paths relative to test/,
# with "/") runs only those files of the selected groups and leaves out a group with none of
# them; an empty value runs no file, so Pkg.test only loads and precompiles the test
# environment. Unset, every file of the selected groups runs, as before.
using Test, TOML, Pkg

# Compilation a process does once lands in whichever file first needs it; record_tests.jl weighs
# files without it, so the split into processes follows each file's own work.
Base.cumulative_compile_timing(true)
compile_ns() = Int(Base.cumulative_compile_time_ns()[1])

const GROUPS = ("Core", "QA", "GPU", "Data", "Long", "Hardware")
const TESTDIR = @__DIR__
const PKGROOT = dirname(TESTDIR)
const CFG = TOML.parsefile(joinpath(TESTDIR, "test_groups.toml"))

folder(g) = g == "Core" ? TESTDIR : joinpath(TESTDIR, lowercase(g))
testfiles(g) = sort(
    [
        joinpath(folder(g), f) for f in readdir(folder(g))
            if endswith(f, ".jl") && f != "runtests.jl" && isfile(joinpath(folder(g), f))
    ]
)

# Layout check: a test file must never silently not run.
for g in keys(CFG)
    g in GROUPS ||
        error("test_groups.toml: unknown group $g (allowed: $(join(GROUPS, ", ")))")
    isdir(folder(g)) && !isempty(testfiles(g)) ||
        error("group $g is declared but $(folder(g)) has no .jl files")
end
for d in readdir(TESTDIR)
    isdir(joinpath(TESTDIR, d)) || continue
    any(g -> g != "Core" && haskey(CFG, g) && lowercase(g) == d, GROUPS) ||
        error("test/$d/ is not the folder of a group declared in test_groups.toml")
end

# Returns nothing when the GPU package pkg (CUDA or AMDGPU) is in the group env and functional,
# else the reason it is not.
function gpuunmet(g, pkg)
    Base.find_package(pkg) === nothing && return "$pkg.jl is not in the $g environment"
    Core.eval(Main, :(import $(Symbol(pkg))))
    Base.invokelatest(() -> getfield(Main, Symbol(pkg)).functional()) ||
        return "$pkg.functional() is false"
    return nothing
end

# Returns nothing when every requirement of group g is met, else the reason it is not.
function unmet(g)
    for r in get(CFG[g], "requires", String[])
        if r == "cuda"
            why = gpuunmet(g, "CUDA")
            why === nothing || return why
        elseif r == "amdgpu"
            why = gpuunmet(g, "AMDGPU")
            why === nothing || return why
        elseif r == "gpu"
            whys = [gpuunmet(g, p) for p in ("CUDA", "AMDGPU")]
            any(isnothing, whys) || return join(whys, "; ")
        elseif r == "data"
            p = expanduser(get(CFG[g], "data_path", ""))
            isempty(p) && error("test_groups.toml: $g requires data but sets no data_path")
            ispath(p) || return "data_path $p does not exist"
        elseif r == "hardware"
            get(ENV, "TEST_HARDWARE", "") == "1" || return "TEST_HARDWARE=1 is not set"
        elseif r == "display"
            Sys.islinux() && isempty(get(ENV, "DISPLAY", "")) &&
                return "DISPLAY is not set (run under xvfb-run)"
        else
            error(
                "test_groups.toml: $g has unknown requirement \"$r\" (cuda, amdgpu, gpu, data, hardware, display)"
            )
        end
    end
    return nothing
end

# A group with its own test/<group>/Project.toml runs in a fresh julia process, in a
# temporary copy of that environment with the package developed into it, so its
# dependencies (CUDA) never enter the Core env and the versions Core loaded never reach it.
# The child runs this file for that group alone (LAB_TEST_CHILD set) and returns its
# summary; a child that crashes or writes none is a failure, never a pass.
const CHILD = haskey(ENV, "LAB_TEST_CHILD")
ownenv(g) = !CHILD && g != "Core" && isfile(joinpath(folder(g), "Project.toml"))

function runchild(g)
    t0, prev, tmp = time(), Base.active_project(), mktempdir()
    cp(joinpath(folder(g), "Project.toml"), joinpath(tmp, "Project.toml"))
    Pkg.activate(tmp; io = devnull)
    try
        Pkg.develop(Pkg.PackageSpec(path = PKGROOT); io = devnull)
        Pkg.instantiate(; io = devnull)
    finally
        Pkg.activate(prev; io = devnull)
    end
    out = joinpath(tmp, "summary.toml")
    ni = Threads.nthreads(:interactive)  # Julia 1.10 and 1.11 reject an explicit ",0"
    nt = "$(Threads.nthreads(:default))" * (ni > 0 ? ",$ni" : "")
    cmd = `$(Base.julia_cmd()) --threads=$nt --project=$tmp $(@__FILE__)`
    env = ("GROUP" => g, "LAB_TEST_CHILD" => "1", "LAB_TEST_SUMMARY" => out)
    foreach(flush, (stdout, stderr))  # so Core's output prints before the child's
    p = run(ignorestatus(addenv(cmd, env...)))
    s = success(p) && isfile(out) ? TOML.parsefile(out) : nothing
    r = s === nothing ? nothing : get(s["groups"], g, nothing)
    if r !== nothing
        # the child's memory comes on top of this process's; record_tests.jl counts both
        r["child_peak_gib"] = get(s, "peak_gib", 0.0)
        return r
    end
    return Dict{String, Any}(
        "ran" => true, "passed" => false, "pass" => 0, "fail" => 0, "error" => 1,
        "broken" => 0, "seconds" => round(time() - t0; digits = 1),
        "reason" => "the $g process wrote no summary: exit code $(p.exitcode), " *
            "signal $(p.termsignal)"
    )
end

function counts(ts)
    c = Test.get_test_counts(ts)  # a Tuple before Julia 1.11, a TestCounts after
    return c isa Tuple ?
        (pass = c[1] + c[5], fail = c[2] + c[6], error = c[3] + c[7], broken = c[4] + c[8]) :
        (
            pass = c.passes + c.cumulative_passes, fail = c.fails + c.cumulative_fails,
            error = c.errors + c.cumulative_errors, broken = c.broken + c.cumulative_broken,
        )
end

# A file's name in LAB_TEST_FILES and in the summary: its path under test/, with "/".
filekey(f) = replace(relpath(f, TESTDIR), '\\' => '/')
const FILESEL = haskey(ENV, "LAB_TEST_FILES") ?
    Set{String}(filter(!isempty, strip.(split(ENV["LAB_TEST_FILES"], ",")))) : nothing
selected(f) = FILESEL === nothing || filekey(f) in FILESEL

# Runs group g: each file in its own module (like SafeTestsets) and its own @testset.
function rungroup(g)
    t0 = time()
    reason = unmet(g)
    reason === nothing ||
        return Dict{String, Any}("ran" => false, "passed" => false, "reason" => reason)
    printstyled("GROUP $g\n"; bold = true)
    files = Dict{String, Any}()
    c = try
        counts(
            @testset "$g" begin
                for f in filter(selected, testfiles(g))
                    tf, cf = time(), compile_ns()
                    ts = @testset "$(relpath(f, TESTDIR))" begin
                        Core.eval(
                            Main, :(
                                module $(gensym(:testfile))
                                include($f)
                                end
                            )
                        )
                    end
                    n, el = counts(ts), time() - tf
                    comp = clamp((compile_ns() - cf) / 1.0e9, 0.0, el)
                    files[filekey(f)] = Dict{String, Any}(
                        "pass" => n.pass, "fail" => n.fail, "error" => n.error,
                        "broken" => n.broken, "seconds" => round(el; digits = 1),
                        "compile_seconds" => round(comp; digits = 1)
                    )
                end
            end
        )
    catch e
        e isa Test.TestSetException || rethrow()
        (pass = e.pass, fail = e.fail, error = e.error, broken = e.broken)
    end
    return Dict{String, Any}(
        "ran" => true, "passed" => c.fail + c.error == 0, "pass" => c.pass,
        "fail" => c.fail, "error" => c.error, "broken" => c.broken,
        "seconds" => round(time() - t0; digits = 1), "files" => files
    )
end

sel = strip(get(ENV, "GROUP", ""))
sel = isempty(sel) ? "Core" : sel
explicit = sel != "Everything"
wanted = explicit ? strip.(split(sel, ",")) : [g for g in GROUPS if haskey(CFG, g)]
for g in wanted
    haskey(CFG, g) || error("GROUP=$sel: $g is not declared in test_groups.toml")
end
if FILESEL !== nothing
    # A named file that is not a test file of the selected groups would silently not run.
    # A child process sees the whole list but runs only its own group.
    stray = setdiff(FILESEL, [filekey(f) for g in wanted for f in testfiles(g)])
    CHILD || isempty(stray) || error(
        "LAB_TEST_FILES: $(join(sort(collect(stray)), ", ")) is not a test file of GROUP=$sel"
    )
    wanted = [g for g in wanted if any(selected, testfiles(g))]
end

results = Dict{String, Any}()
for g in GROUPS
    g in wanted || continue
    results[g] = ownenv(g) ? runchild(g) : rungroup(g)
    r = results[g]
    r["ran"] || CHILD || println(explicit ? "ERROR" : "SKIPPED", " group $g: ", r["reason"])
end

if haskey(ENV, "LAB_TEST_SUMMARY")
    summary = Dict{String, Any}(
        "julia" => string(VERSION), "host" => first(split(gethostname(), '.')),
        "selection" => sel, "groups" => results,
        "peak_gib" => round(Sys.maxrss() / 2^30; digits = 2)  # this process's peak memory
    )
    # Tells record_tests.jl this runner knows LAB_TEST_FILES.
    FILESEL === nothing || (summary["selected_files"] = sort(collect(FILESEL)))
    open(io -> TOML.print(io, summary; sorted = true), ENV["LAB_TEST_SUMMARY"], "w")
end
bad = [g for (g, r) in results if r["ran"] ? !r["passed"] : explicit]
CHILD || isempty(bad) ||
    error("test groups failed or could not run: $(join(sort(bad), ", "))")
