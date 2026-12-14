# nf-cmgg/smallvariants

This repository uses the nf-core pipeline template (`is_nfcore: false` in `.nf-core.yml`) in the nf-cmgg organisation.

## nf-core instructions

Follow [nf-core pipeline AGENTS.md](https://github.com/nf-core/agents/blob/main/resources/pipeline/AGENTS.md). Those rules apply here. Do not restate them in this file.

## This repository

- Use `pixi install` then `pixi shell` for development. `pixi.toml` provides nextflow, nf-core, nf-test, prek, and nf-metro.
- Institutional configs default to [nf-core/configs](https://github.com/nf-core/configs) via `params.custom_config_base`. If that URL contains `nf-cmgg`, `pipeline/smallvariants.config` is also loaded.
- Main analysis lives in `workflows/smallvariants.nf`. Pipeline-only code belongs in `modules/local/` and `subworkflows/local/`.
- Requires Nextflow `>=26.04.0` with typed `params {}` declarations and workflow `publish:` / `output {}` blocks in `main.nf` (not `publishDir` in `conf/modules.config`).
- Uses the `nf-schema` and `nf-ped` plugins (`nextflow.config`), with samplesheet and pedigree initialisation in `subworkflows/local/utils_cmgg_smallvariants_pipeline/`.
- Pipeline `nf-test` suites live under `tests/pipeline/` and use the `nf_test` profile by default (`nf-test.config`); run with `nf-test test --profile +docker` (or `+singularity`).
- Use `nf-core modules install` to add new modules. Remember to also amend citations across the repository (`CITATIONS.md` symlinks to `docs/CITATIONS.md`).
- Use `pixi run render-metro` to render the custom workflow diagram from `assets/metro_map.mmd` (see `docs/dev/metro_map.md`).
- Do not invent files that nf-core tools should generate.

## After writing

After any code or docs edit, run the deslop skill on the new diff. Strip extra comments, defensive noise, and style that does not match the surrounding files. Keep behaviour unchanged.

After Nextflow code edits, run on the files you changed:

```
nextflow lint -format -sort-declarations -exclude ".nf-test" -exclude ".pixi" -exclude "modules/nf-core" -exclude "subworkflows/nf-core" -harshil-alignment .
```

Resolve reported issues. Do not format `modules/nf-core` or `subworkflows/nf-core`.
