# Development

Run `scripts/setup.jl` as described in the README. CI checks out Opath.jl at the revision recorded in `.github/workflows/ci.yml`. Review changes to `src/integration/root.jl` against that revision when updating the dependency.

## Source layout

- `model/` validates the mesh, normalizations and transfer tables, and fits Bloch THC.
- `hf/` builds Fock matrices and shares mixing across integer and thermal occupations.
- `integration/` connects Opath, Γ embedding and the optional projected and transition spaces.
- `sampling/` implements direct propagation, signed ensemble selection and common results.
- `marginal/` handles determinant sectors, momentum reduction and Krylov actions.
- `spa/` implements static quadrature and conditional dynamic bridges.
- `response.jl` differentiates user-supplied primitive-cell energies.

## Reproduce CI

```sh
export JULIA_LOAD_PATH='@:@stdlib' JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
OPATH_PERIODIC_TEST_PROFILE=fast julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --project=. scripts/check_examples.jl
julia --startup-file=no --project=. docs/make.jl
npm --prefix docs ci
npm --prefix docs run build
python3 scripts/check_site.py
```

The fast profile covers input validation, Γ integration, finite-temperature checks and response. Full tests add complex-gauge folding, determinant blocks and static quadrature. For changes to a stochastic estimator compare identical field sequences first, then examine independent runs and step-size dependence. Keep statistical and discretization errors separate.

## Publishing the bilingual guides

Use Node 22. Keep anchors identical in `docs/site/periodic/{zh,en}`. Both translations include the same runnable examples. Regenerate `docs/shared/periodic/` from the examples and public docstrings before building.

For the unified site, copy `docs/site/periodic/`, `docs/shared/periodic/` and `docs/site/.vitepress/theme/MeshFigure.vue` into the corresponding locations below the site root. Keep the unified theme and chapter list. Build the site and run `python3 scripts/check_site.py /path/to/site/.vitepress/dist`. Check existing bookmarks and both search indexes. Publish only the generated static site to the documentation repository.
