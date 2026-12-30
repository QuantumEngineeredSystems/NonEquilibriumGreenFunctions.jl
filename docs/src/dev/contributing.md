```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Contributing

```@contents
Pages = ["contributing.md"]
Depth = 2:3
```

## Workflow

Common development tasks are targets in the `Makefile`:

| Command | Effect |
| :-- | :-- |
| `make deps` | instantiate the Pkg workspace (`Project.toml`, `test/`, `test/quality/`) |
| `make test` | run the parallel test suite (log saved to `test-run.log`) |
| `make test-serial` | run the test suite on a single worker |
| `make quality` | run all 8 gates in `test/quality/` (or `make quality/<gate>`) |
| `make format` | format `src/`, `test/`, `examples/`, `benchmarks/`, and `docs/` with Runic |
| `make docs` | build the full documentation site including Literate examples and doctests |
| `make servedocs` | build examples and serve docs locally with `LiveServer` |
| `make benchmark` | run the `BenchmarkTools` suite and compare against the previous saved run |
| `make ttfx` | run the time-to-first-execution workload (`benchmarks/ttfx/ttfx_check.jl`) |

Set `DOCS_DRAFT=true` to preview documentation layout without executing Literate examples or
`@example` blocks.

## Pull requests and stacked changes

The `main` branch is protected by a repository ruleset requiring pull requests and squash
merges. Open every change on a feature or fix branch. When a change naturally splits into
dependent layers, chain the branches and link them with `gh stack link` so each PR can be
reviewed cleanly and merged atomically with `gh stack merge`.

## Tests and quality gates

Unit tests live in `test/` (with their own `test/Project.toml`) and verify physical identities
and analytical limits rather than machine-dependent timings. Every pull request also passes the
8 automated quality gates in `test/quality/`:

- **Type stability, memory, and load time (`allocations`, `concrete_types`, `inference`, `invalidations`):** enforces `0 B` warmed allocations on scalar and 1-orbital/1-mode evaluators (including heterogeneous lead tuples), concrete struct fields (`CheckConcreteStructs`), `@inferred` return types across the public API, and load-time method invalidation ceilings.
- **Package and API hygiene (`aqua`, `explicit_imports`, `hygiene`, `jet`):** runs `Aqua` (including method ambiguities, piracies, and `Docs.undocumented_names`), `ExplicitImports`, AST checks forbidding `Union{Nothing, T}` and leading-underscore definitions, and `JET` static analysis.
- **Formatting, spelling, and doctests:** enforced in CI by Runic, `typos`, and `make docs`.

## Code and docstring style

- Format all Julia files with Runic (`make format`).
- Use concrete field types, explicit imports, and concrete policy types or multiple dispatch instead of `Union{Nothing, T}`.
- Avoid leading-underscore helper names (`_foo`); use module boundaries, `export`, and `public`.
- Keep every public docstring self-contained at the REPL: calling forms, a concise opening sentence (under 200 characters for clean tooltip previews), concise behavior and caveats, and an inline ``See also`` line when appropriate. Keep equations and derivations in `docs/src/theory/` and link to them via `@ref`.
