# What accompanies the audit

This copy is for scientific review. It is not a public deposit. The manuscript tables and figure are provided separately. The checksums in SHA256SUMS.txt identify the files in this copy, before any retrieval. The upstream files are verified separately.

| Material | Supplied here | Obtain separately |
|---|---|---|
| Study software | audit_table.py, worked examples, replay and verification programs, tests, README.md and METHODS.md | Python 3.10 or later. Independent numerical checks also use NumPy and SciPy. |
| Evidence | Historical aggregate replay archive in 02_Original_sources, scripts and dated plan in 03_Replay, derived and verification files in 04_Derived and 05_Verification, machine-readable lookup records in 06_Provenance | The original repositories and articles remain the sources of record. |
| Open Problems | Selected aggregate scores, example rows, summaries, identifiers, result locations and certificates | Five JSON files from the [fixed Predict Modality release](https://github.com/openproblems-bio/results/tree/dbf9aaf75cd4beb26f14f273c9e83056c7b3dce5/predict_modality/v0.2.0). No complete release or underlying cell data are supplied. |
| Hi-C | Selected F1 values from Mo, Ha and Rhee, keyed by method and depth. The two panels have 162 entries. | [Article and supplement](https://doi.org/10.1093/bib/bbag667), PMC13840179.1. Table S5 of the archive contains the original workbook entries. |
| PANDA | Selected US and European QWK values, the rank crosswalk and derived comparisons | [Bulten et al.](https://doi.org/10.1038/s41591-021-01620-2), PMC8799467.1, Extended Data Fig. 7 source workbook. The [historical rank record](https://www.wouterbulten.nl/thesis/panda-challenge/#methods-to-select-the-15-teams-for-external-validation) is separate. Matching the workbook does not verify the inferred rank 28 alias. |
| Q03 | Printed counts and arithmetic calculator | No public match for these counts has been verified. There is no performance claim for this example. |

## Study code and use

The authors supply the study-specific scripts for review and verification of the reported analyses. This copy carries no public licence for reuse, adaptation or redistribution of those scripts. Where applicable terms or law do not already allow another use, obtain permission from the relevant rights holders. The use of third-party software and records remains subject to the respective providers’ terms. This notice grants no rights in third-party material. No public software identifier or permanent deposit has been issued for these files.

## Source terms and changes

The results repository did not establish blanket permission to redistribute the full Open Problems release. This review copy uses selected scores, derived tables, identifiers and comparisons. Follow the maintainers’ access terms. The Hi-C article identifies [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), and the PANDA article identifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The selection, rekeying and calculations are described above. Preserve the attribution, any source-specific exclusions and applicable terms. See SOURCES.md in 02_Original_sources/Public_Aggregate_Replay.zip for records, restrictions and the two optional QC files. The article notices do not establish blanket rights in other material. Neither technical access nor a matching checksum establishes permission to redistribute.

## Reproduce the release joins

Run from a fresh extraction. Use a new output directory on each run. The program refuses to overwrite an existing directory. It accepts a file only when its byte count and SHA-256 match the pinned record. The seven direct source links, local filenames, sizes and hashes are in 06_Provenance/records/sources.csv. Use these same filenames for manual downloads. No credentials, cell data or fitted models are required.

For the main replay, retrieve the five JSON files once. This populates 03_Replay/input/op. The subsequent replay can run offline.

    python3 -I -B fetch_inputs.py

Alternatively, to verify all seven source records, start in a fresh extraction and use the following commands in order. This route includes the two original published workbooks, one inside the Hi-C ZIP.

    python3 -I -B fetch_inputs.py --all-sources upstream
    python3 -I -B verify_upstream.py upstream rebuilt_records
    python3 -I -B fetch_inputs.py --from-dir upstream

The six generated CSV files should match 06_Provenance/records byte for byte. The last command copies the five verified JSON files from the local upstream folder, without a second download. Skip it if the replay folder was already populated by the first route. If retrieval fails, do not substitute a different release. The installed input manifest is 03_Replay/input/freeze/input_identity.json. The pinned Hi-C archive identity is in hic/freeze/public_source.json inside the historical ZIP. The source scripts referenced by the input dictionary have their own URLs and checksums in 06_Provenance/task_code.json. They are documentation, not required for a replay.

For independent checks with the existing extractors, extract the nested archive into a new fixed directory. Keep the upstream directory from the second route.

    python3 -m zipfile -e 02_Original_sources/Public_Aggregate_Replay.zip fixed
    python3 -I -B fixed/hic/scripts/extract_public_s5.py --archive upstream/supplementary_material_bbag667.zip --output reconstructed_s5
    python3 -I -B fixed/leaderboards/scripts/replay.py --inputs upstream --output reconstructed_leaderboards

Compare reconstructed_s5/s5_loop_f1.csv to 03_Replay/input/hic.csv. Compare reconstructed_leaderboards/B_panda_fixed_submissions.csv to fixed/panda/external_qwk.csv by original rank and cohort. For the remaining checks follow README.md. Avoid extracting fixed twice.
