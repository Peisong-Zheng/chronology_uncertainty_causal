# Versionable source archive before the shape redesign

This readable source mirror preserves the old scientific entrypoints and their supporting implementation **before** the bivariate rewrite. Every file was copied from the verified workspace freeze, not from the subsequently modified active workspace. It includes uncommitted source as it existed at the freeze.

- Original freeze: `20261123T183428057823Z`.
- Files: 66; total bytes: 1,403,841.
- SHA-256, size and modification time match the full frozen manifest for every file.
- [Complete local workspace snapshot](../../../data/archives/pre_shape_rebuild_20261123T183428057823Z/README.md): original data, figures, earlier archives, local notes and temporary work. This approximately 4 GB archive is ignored by Git; the source mirror here is intentionally versionable.
- [Source manifest](manifest.csv) and [verification report](verification.json) give the exact preserved scope.

## Retrieval and restoration

Paths below `source/` retain their original project-relative structure. Read the old sensitivity script together with its plan, the archived `toolbox/` functions and saved parameters in the full workspace snapshot. For a future redesign, copy the needed sources to the intended active location and adapt them deliberately. Do not overwrite new matched-magnitude results with historical unequal-magnitude results.

Do not execute an archived root script in place: its project-relative data paths assume it lives at the project root. To reproduce an old experiment, restore the needed sources to their original relative layout in a separate checkout or working copy, use compatible dependencies, and point to the preserved input/results. Historical instructions in archived AGENTS.md and historical documentation describe the old study; the active root instructions and the user's current research decisions govern new work.

## Main entrypoints and project definitions

| Original root file |
|---|
| [.gitignore](source/.gitignore) |
| [01_inspect_simulated_records.ipynb](source/01_inspect_simulated_records.ipynb) |
| [02_1_check_coupling_strength.py](source/02_1_check_coupling_strength.py) |
| [02_2_inspect_ccm_lags.ipynb](source/02_2_inspect_ccm_lags.ipynb) |
| [02_3_check_uncertainty_escalation.py](source/02_3_check_uncertainty_escalation.py) |
| [02_4_check_sampling_sensitivity.py](source/02_4_check_sampling_sensitivity.py) |
| [02_5_compare_gpdc_backends.ipynb](source/02_5_compare_gpdc_backends.ipynb) |
| [02_6_check_ccm_library_length.ipynb](source/02_6_check_ccm_library_length.ipynb) |
| [02_7_check_ccm_neighbor_reuse.ipynb](source/02_7_check_ccm_neighbor_reuse.ipynb) |
| [02_8_check_memory_sensitivity.py](source/02_8_check_memory_sensitivity.py) |
| [02_check_causal_pipeline.py](source/02_check_causal_pipeline.py) |
| [03_1_check_process_chronology_cross.py](source/03_1_check_process_chronology_cross.py) |
| [03_2_check_driver_error_models.py](source/03_2_check_driver_error_models.py) |
| [03_check_common_driver.py](source/03_check_common_driver.py) |
| [AGENTS.md](source/AGENTS.md) |
| [SYSTEM_DESIGN.md](source/SYSTEM_DESIGN.md) |

## Supporting material

- [Archived toolbox](source/toolbox/): the unchanged native wrappers, observation model, process generator, evaluation and plotting utilities.
- [Archived support directory](source/agent/): original launchers, verification scripts, requirements, plans and result descriptions.
- [Sampling sensitivity plan](source/agent/02_4_sampling_sensitivity_plan.md).
- [Memory sensitivity plan](source/agent/02_8_memory_sensitivity_plan.md) and [results](source/agent/02_8_memory_sensitivity_results.md).
- [Common-driver plan](source/agent/03_common_driver_plan.md) and [results](source/agent/03_common_driver_results.md).
- [Original figure documentation and caption registries](source/agent/figure_review/README.md).

## Included and excluded material

The source mirror includes original root files, toolbox source, and active agent support files with `.py`, `.ipynb`, `.md`, `.txt` or `.json` extensions, plus the original root `.gitignore`. Nested `agent/archives/` and `agent/reviews/` are excluded to avoid duplicating historical archives and frozen review packets. Generated `data/`, `figures/`, `tmp/`, local Chinese `Note/`, environment binaries and Git internals are excluded from this small mirror. They remain in the full local snapshot where applicable; environment and Git metadata are captured there separately. Historical prose is preserved byte-for-byte, including any quotations.
