# NonEquilibriumGreenFunctions.jl

Expression-first non-equilibrium Green's functions and open-quantum-system solvers in Julia, built directly on `SecondQuantizedAlgebra.jl` and `KeldyshContraction.jl`.

## Git & PR Workflow
- `main` is locked via repository ruleset (PRs required, squash-only merges, no force pushes, no deletions, `delete_branch_on_merge = true`). Never attempt direct pushes to `main`.
- Develop every change on a feature or fix branch and open a pull request. Link dependent PR chains with `gh stack link` and merge them with `gh stack merge`.

## Coding & API Conventions
- Julia 1.13, Pkg `[workspace]` (`test`, `test/quality`), Runic formatting (`make format`), `typos` spell checking.
- Concrete field types on every struct (`CheckConcreteStructs` gate); zero `Union{Nothing, T}` in struct fields, function signatures, or return values. Use concrete policy/sentinel types and multiple dispatch.
- Explicit imports everywhere (`ExplicitImports` gate); no global mutable state; no leading underscores (`_helper`) on internal functions or types.
- Every exported and `public` symbol must have a docstring (`Docs.undocumented_names` gate).
- Re-export `SecondQuantizedAlgebra`; import and extend shared verbs (`self_energy`, `check_causality`, `check_fdt`, `check_kms`, `check_conservation`) from `KeldyshContraction` to avoid namespace collisions.
- Keep upstream-destined modules cleanly isolated (`src/algebra/fermions.jl` for `SecondQuantizedAlgebra.jl`, reservoir protocols for `QuestBase.jl`) so each can be upstreamed cleanly later.
- Never copy legacy patterns from `odedzil/NEGF.jl` (no rigid per-model struct zoos, no `*Problem` wrapper spam, no `derivation()` string printers, no `greens_R` abbreviations).
