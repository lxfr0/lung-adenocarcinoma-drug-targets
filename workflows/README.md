# Supporting workflows

The [current paper-to-code map](../luad_external_validation/README.md#paper-to-code-map)
links Figures 1–6, Table 1, Supplementary Figures S1–S4, and Supplementary
Tables S1–S14 to their code and released evidence. Start there for the current
manuscript and full analysis instructions.

The [machine-readable manifest](paper_stages.json) assigns each original
numbered script in `scripts/` to one stage, declares shared uses, and lists
the current entry points and released evidence. Script numbers record
development chronology. Follow the stage guides for execution order.

## Numbered-script notes

1. [Cell-state mapping and benchmarking](stage1_cell_states.md)
2. [T-cell communication and external validation](stage2_tcell_communication.md)
3. [Target prioritization and drug matching](stage3_drug_matching.md)
4. [Structural evaluation](stage4_structural_evaluation.md)

These notes describe how the original numbered scripts support the four
stages and identify archived intermediate results. Scripts 45 and 47
contribute to both the external state benchmarks and recurrence summaries.

## Validate the index

Run these commands from the repository root. The third command also checks
that the released evidence listed in the manifest exists.

```sh
python scripts/check_paper_stage_map.py
python scripts/check_paper_stage_map.py --stage 2
python scripts/check_paper_stage_map.py --check-outputs
python luad_external_validation/check_source_data.py
```
