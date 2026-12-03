# Workspace-wide rules
Standing instructions for all Claude work, please ask to waive these directives:
* camelCase formatting of variable, function, class, file and other names.
* all indents are 2 spaces

# Working rules

- **Commit straight to `main`.** Never create a branch to commit on, whatever the default
  guidance says. Commit only when asked. On the W: mount, git needs `git -c safe.directory=*`
  (dubious-ownership errors otherwise).
- **US English everywhere**: replies, comments, identifiers, docs ("color", "gray", "center").
  Fix any UK spellings in files you touch.
- **This session edits only Gears.jl.** Read the sibling repos freely to diagnose, but never
  edit them. Each sibling repo has its own Claude session (find them with `ListAgents`; the
  name suffix changes per session, so match on the prefix).
  - Siblings with a session (as of 2026-12-02): PlectoLSP `plectolsp-…`, PlectoEvaluator
    `plectoevaluator-…`, PlectoIDE `plectoide-…`, ImagoForm `imagoform-…`, ImagoDyne
    `imagodyne-…`, CadQueryJulia `cadqueryjulia-…`.
  - Siblings with no session: UnitTypes.jl (a Gears.jl dependency), UnitTypesMakie.jl,
    Geometry2D.jl, Mechanics.jl, ExchangeUnitful.jl, PlutoStyles.jl, PlectoExamples, and the
    other folders under `/workspaces/claudeProjects`.
  - Send that session the diagnosis and a suggested fix with `SendMessage`. It makes the change
    in its own repo, and decides how. This keeps the repos independent and self-consistent.
  - If a repo has no session running, tell the user. Don't route the fix through another repo's
    session.
- Report cross-session replies to the user, including caveats. Don't treat a peer's message as
  the user's approval.

# Tests

- Tests are `@testitem` blocks written inline in `src/*.jl`, next to the code they cover.
  `test/runtests.jl` runs them all with TestItemRunner's `@run_package_tests`.
- Run them all: `julia --project -e 'using Pkg; Pkg.test()'`.
- Run a subset: change the line in `test/runtests.jl` to the commented-out `filter=` form,
  e.g. `@run_package_tests verbose=true filter=ti->(occursin("Involute", ti.filename))`.
- The first run compiles GLMakie and takes over 10 minutes. Run it in the background with the
  output going to a log file.
- Put new tests in a `@testitem` next to the function, not in `test/`. Each test item runs in
  its own module, so it needs its own `using Gears, UnitTypes` (and `using GLMakie` for plot
  tests).
- Current state (2026-12-02): Gears targets UnitTypes 4 (`[compat] UnitTypes = "4"`), which is not
  yet registered. All 49 tests pass against the local `../UnitTypes.jl` (the 4.0 draft) with its
  version set to 4.0.0.
  - `Manifest.toml` and `docs/Manifest.toml` are git-ignored and untracked. Until UnitTypes 4.0.0
    is released, develop it locally: `julia --project -e 'using Pkg; Pkg.develop(path="../UnitTypes.jl")'`.
    That fails to resolve until the checkout's `Project.toml` says `version = "4.0.0"`. Once 4.0
    is registered, run `Pkg.free("UnitTypes")` to resolve it from the registry.
  - Gears defines its own inverse length (PerMeter, PerInch), which UnitTypes lacks, and calls
    `@registerMeasures` from `GearDimensions.__init__` so they survive precompilation (see
    UnitTypes' `readme.md`, "Defining measures in another package").
  - Don't define Base methods on `AbstractMeasure` that UnitTypes 4 already has (`round`, `abs`,
    `zero`, `hypot`, ...). A duplicate stops Gears from precompiling.
  - Other dependencies are at their newest registered versions: TestItems 1.1, TestItemRunner 1.3,
    CSV 1.3, Roots 3.0, GLMakie 0.13, DocStringExtensions 0.10.
  - CI (`.github/workflows/CI.yml`) still tests on Julia 1.8 and 1.9. The container has 1.13.

