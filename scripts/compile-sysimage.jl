# https://julialang.github.io/PackageCompiler.jl/stable/refs.html
import Pkg

const REPO_TOP = abspath(joinpath(@__DIR__, ".."))
const PROJECT_TOML = joinpath(REPO_TOP, "Project.toml")
const PKG_EXCLUDE = Set(["SixelTerm"])

function usage()
    println("usage: julia compile-sysimage.jl <out-img> [precompile-statements]")
    exit(1)
end

function compile(deps, outpath, precompile)
    println("Creating temp env for packagecompiler")
    Pkg.activate(; temp=true)
    Pkg.add("PackageCompiler")

    @eval using PackageCompiler: create_sysimage

    println("Building sysimage: $outpath")
    @invokelatest create_sysimage(
        deps;
        sysimage_path=outpath,
        project=REPO_TOP,
        precompile_statements_file=precompile,
    )
end

function (@main)(args)
    !(1 <= length(args) <= 2) && usage()
    deps = collect(setdiff(keys(Base.parsed_toml(PROJECT_TOML)["deps"]), PKG_EXCLUDE))
    compile(deps, args[1], get(args, 2, String[]))
end
