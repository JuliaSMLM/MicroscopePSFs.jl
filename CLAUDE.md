# MicroscopePSFs Development Guide

## Build & Test Commands
- Run the tests GitHub runs (`Core`): `julia --project -e "using Pkg; Pkg.test()"`
- Run another group: set `GROUP` to `QA` (Aqua, ExplicitImports, docstrings), `Long` (Enzyme and Zygote, on a lab
  computer) or `Everything`. The groups are the folders of `test/`, declared in `test/test_groups.toml`
- Run single files: `LAB_TEST_FILES="scalar3d_tests.jl,io_tests.jl"` beside the same command
- `test/runtests.jl` is the lab's runner, the same in every package: do not edit it. It runs every `.jl` file of a group in
  a module of its own, so a test file starts with its own `using` lines and relies on no other file
- Run `Everything` with the newest Julia and with 1.10 before a pull request
- Build docs: `julia --project=docs/ docs/make.jl`

## Style Guidelines
- **Naming**: Types use PascalCase; functions/variables use snake_case; mutating functions use bang suffix (!)
- **Typing**: Use strong typing for function parameters and struct fields
- **Documentation**: Write docstrings for all public functions with description, arguments, returns, and examples
- **Imports**: Group by standard library followed by third-party packages
- **Error handling**: Use descriptive error messages with `throw(ArgumentError("message"))`
- **Physics variables**: Use Unicode math symbols (λ, nₐ) for readability when appropriate
- **Testing**: Write tests that verify mathematical correctness using `isapprox` for floating-point comparisons

## Visualization
- Use CairoMakie for examples in dev folder and documentation, but don't make it a dependency in the main package