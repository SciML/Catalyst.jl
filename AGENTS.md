# Guidelines for AI agents working on Catalyst.jl

These are the conventions for contributing to Catalyst.jl, written for AI coding agents and the
people who use them. Human contributors may find them useful too; see also the
[developer documentation](https://docs.sciml.ai/Catalyst/stable/devdocs/dev_guide/).

## AI usage

Contributors are welcome to use AI in their work on developing Catalyst, and are even encouraged
to, where possible, have agents check any branch before opening a PR. If you use AI, we request
that you declare in your PR's opening comment (i) the tool and model, with versions, that you used
(e.g. Claude Code with Claude Opus 5.5), and (ii) to what extent you used it (e.g. whether you
only used it to check the code, wrote parts of it, generated a full initial draft, or used it for
all coding). You are responsible for having reviewed and understood everything you submit,
however it was produced.

## Licensing

- Never use ModelingToolkit in Catalyst; use ModelingToolkitBase. ModelingToolkit's own code is
  MIT licensed, but it requires the AGPL-3.0 licensed packages ModelingToolkitTearing and
  StateSelection, so depending on it would bring AGPL code into Catalyst. ModelingToolkitBase and
  its dependencies are permissively licensed.
- Don't read or copy the source of ModelingToolkit, ModelingToolkitTearing or StateSelection, or
  of any other package that isn't permissively licensed. If you need to know how one behaves, run
  it rather than reading its code.
- Avoid non-public functions of ModelingToolkitBase and Symbolics. If one is unavoidable, say in a
  comment that it is not public.

## Keep changes focused

- Only change what the task needs. Don't reformat, reflow or reword code, comments or docstrings
  that the change doesn't touch, and keep small fixes small (a typo fix changes only the typo).
  Mention unrelated problems you notice in the PR instead of fixing them.
- Format only the code you write or change, matching the style of the surrounding code. Don't run
  a formatter over whole files: the codebase isn't uniformly formatted, and reformatting
  untouched code buries the real change in the diff.
- Don't commit scratch files, plans, notes or logs. Personal agent instructions can go in a
  `CLAUDE.md`, `CLAUDE.local.md` or `AGENTS.local.md` (all gitignored). A `CLAUDE.md` or
  `CLAUDE.local.md` should import this file (a line `@AGENTS.md`), as Claude Code stops reading
  `AGENTS.md` on its own once either exists. No agent reads `AGENTS.local.md` on its own, so point
  yours at it (in Claude Code, a line `@AGENTS.local.md`).

## Code

- Catalyst supports Julia 1.10 and later.
- Performance:
  - Avoid code that infers to `Any` or a `Union` unless intended; use parametric types, not
    abstract ones, for struct fields; use function barriers where type instability is
    unavoidable (e.g. when parsing user input).
  - Avoid needless allocations, including in macro (DSL) code: prefer mutating functions and
    `@views` in loops, fuse broadcasts, and build constant tables once (e.g. as a module-level
    `const`), not on every call.
  - Symbolic code often can't be type stable; these rules are relaxed there.
- When a keyword argument is passed a variable of the same name, use the short form: `foo(; rng)`,
  not `foo(; rng = rng)`.
- Add new dependencies, with compat bounds, to the `Project.toml` of whatever uses them: the
  package, its tests (`[extras]` and `[targets]` of the main `Project.toml`), the extension tests
  (`test/extensions/Project.toml`) or the docs (`docs/Project.toml`).
- New public functions need a docstring, an `export` or `@public` declaration in
  `src/Catalyst.jl`, and an entry in the API pages under `docs/src/api/`.

## Tests

- Changes should come with tests. Check that a new test fails without the change it tests.
- When testing collections (e.g. `unknowns(rn)`), prefer set equality (`issetequal`) over
  checking elements one by one, which misses unexpected extra elements.
- In `@test_throws`, match the error message (e.g. `@test_throws "some text" f()`) rather than
  accepting any exception, so an unrelated error can't pass the test.

## HISTORY.md

HISTORY.md records changes for users: new functionality, breaking changes and visible fixes, not
internal refactors, tests or CI. Start each entry you add with tags for the kind of change:

- **BREAKING**: code using documented or supported behavior must change, or gives different
  results. Needs a breaking release. Always the first tag, and BREAKING entries come first.
- **TECHNICALLY BREAKING**: can make previously running code error or give different results, but
  only code relying on wrong, unsupported or undocumented behavior. Comes right after the tag that
  explains the change, usually BUGFIX. Never combined with BREAKING.
- **DEPRECATION**, **FEATURE**, **BUGFIX**, **PERFORMANCE**, **COMPAT** (dependency or Julia
  bounds users notice), **IMPROVEMENT** (other visible, non-breaking changes, e.g. clearer
  errors), in that order.

Write them as `- **BUGFIX, TECHNICALLY BREAKING:** text`. BREAKING and TECHNICALLY BREAKING
entries say what breaks and how to update code. Don't add tags to existing entries.

## Documentation

- Documentation examples (`@example` blocks) run when the docs are built, which takes a long time
  in CI. Run any example you add or change before pushing.
- Keep the docs in step with the code: tutorials that show changed behavior, and the API pages.

## Key concepts

- `@reaction_network` creates a *complete* system, ready to be converted and simulated;
  `@network_component` creates an incomplete one, for building models from components
  (`compose`, `extend`). A completed system can't be used as a subsystem.
- `complete` flattens a system. Conversions (`ode_model`, ...) and problem constructors
  (`ODEProblem`, ...) need a complete system.

## Where things are

- `src/reactionsystem.jl`: the `ReactionSystem` type, constructors, accessors, `complete`,
  `flatten`, `compose`, `extend`.
- `src/reaction.jl`: the `Reaction` type and reaction metadata (e.g. physical scales).
- `src/dsl.jl`: the `@reaction_network` and `@network_component` DSL and its options.
- `src/reactionsystem_conversions.jl`: conversion to ModelingToolkitBase systems and problems.
- `src/network_analysis.jl`: stoichiometry matrices, complexes, conservation laws, deficiency.
- `src/chemistry_functionality.jl`: compounds and reaction balancing.
- `src/spatial_reaction_systems/`: spatial (discrete-space) models.
- `src/reactionsystem_serialisation/`: `save_reactionsystem`.
- `ext/`: package extensions (BifurcationKit, HomotopyContinuation, StructuralIdentifiability,
  plotting).
- `test/`: tests by topic; `test/extensions/` has the extension tests, with their own
  environment.
- `docs/src/`: tutorials and API pages.
