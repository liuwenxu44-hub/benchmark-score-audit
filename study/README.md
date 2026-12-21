# Audit a published score table

This directory accompanies the manuscript on auditing published bioinformatics benchmark scores. Use Python 3.10 or later with assertions enabled. The custom-table command and supplied examples run offline with the standard library. The independent numerical checks additionally require NumPy and SciPy. The tested versions were Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1. Run commands from this directory unless indicated otherwise. Use a fresh output name each time.

## Choose an entry point

Read ACCESS.md for contents, permissions and source records. Verify SHA256SUMS.txt in the fresh extraction. Use the supplied CSV and JSON examples directly, without a network connection. To rebuild the examples or run the complete fixed replay, retrieve the five release files once before continuing.

    python3 -I -B fetch_inputs.py

For the alternative seven-file check, see ACCESS.md. The two routes populate the same input directory. Choose one. See the CSV files in 06_Provenance/records for all eight conditions, the configuration matches, raw score locations, strict dominance decisions and external worksheet checks. The year labels and method names do not establish biological comparability or shared fitted models.

## Start with a decision

Choose a single comparable endpoint and common unit. Identify the readout, eligible methods and their settings, required tasks, whether one configuration must cover them all, the allowed weights and the size budget. A task can be a condition within one assay, a prediction direction or a sequencing depth. Make that choice before inspecting the winners. Matching by label is meaningful only if the identifiers are comparable across panels. A row must concern the same endpoint, definition and scale across compared tasks. The code cannot establish biological comparability.

If tasks permit different tools, choose separate. If you need a common shortlist, choose joint. Zero weight never waives a required measurement. A weighted score expresses a linear preference over aggregate endpoints. It estimates neither demand nor biological utility. For example, a weighted average of F1 at several depths generally differs from the F1 computed on pooled predictions. Choose another analysis if the objective is nonlinear or the units cannot be compared.

## Worked question with real inputs

Given an RNA-only query and a protein reconstruction endpoint, consider both published GEX to ADT conditions. The direction comes from the workflow discussed in the text. The 44 rows in examples/rna.csv come from the two released conditions for 22 competing configurations. The controls are excluded. Four unscored rows remove two configurations from the joint comparison. No ATAC score is required. The workflow gives no frequency for either condition, no switching margin and no independent comparison of downstream biological outcomes.

    python3 -I -B audit_table.py examples/rna.csv examples/equal.json
    python3 -I -B audit_table.py examples/rna.csv examples/boundary.json
    python3 -I -B audit_table.py examples/rna.csv examples/unknown.json

Each command prints the full JSON saved beside its specification as NAME.result.json. Use --out NEW_FILE.json to write a new file. The first input has this schema.

    configuration,task,metric,direction,status,score
    babel,GEX_ADT_2021,mean_pearson_per_cell,max,unscored,
    ss_opm,GEX_ADT_2021,mean_pearson_per_cell,max,scored,0.8109
    ss_opm,GEX_ADT_2022,mean_pearson_per_cell,max,scored,0.6155

The equal specification is reproduced here. The three rows above illustrate syntax. Use the complete supplied CSV for the calculation.

    {
      "tasks": ["GEX_ADT_2021","GEX_ADT_2022"],
      "mode": "joint", "metric": "mean_pearson_per_cell", "direction": "max",
      "budget": 1, "weights": {"GEX_ADT_2021": "1/2", "GEX_ADT_2022": "1/2"}
    }

* Equal weights are an illustration. Among 20 eligible configurations, ss_opm scores 0.7132 and senkin_tmp scores 0.7099. Their gap is 0.0033. No practical threshold was supplied.
* With the 2021 weight set to 73/80, the two configurations share first place. The deterministic single choice in a menu does not discard either name from co_leaders.
* Without a supplied mix, both can lead. Their two-place list loses zero on this fixed table. The two-place budget illustrates retention and is not an observed service constraint.

The state is conditional_audit_only. In all three runs deployment_recommendation is null and sampling_stability is unknown. No downstream classifier choice follows from the reconstruction metric.

## Contract for a new table

Replace the CSV and JSON. Use UTF-8. CSV columns must occur in the displayed order. Trim surrounding whitespace. Configuration names must include any parameter settings that distinguish submissions. Use unique, stable identifiers. Missing rows are visible as absent when the identifier occurs elsewhere in the selected slice. Supply an explicit absent row to include an entirely missing configuration. No roster can be inferred from a completely absent identifier.

* Use a single metric by name. Rows for other metrics and tasks outside the requested slice are ignored. Each selected configuration and task accepts one row. Use max for higher scores or min for lower scores. Loss and gap are in the original units with positive loss indicating a shortfall. The implementation negates minimised scores internally. scores_at_weights uses the original scale.
* A scored row requires a finite decimal, integer or fraction, including a measured zero. For absent, unscored, error, not_applicable or unknown leave score empty. Only scored entries qualify. The RNA example maps the release's inapplicable NA to the broader unscored state. The supplied input JSON retains each original exit code.
* Required JSON fields are tasks (unique ordered names), metric, direction, mode, and budget (positive integer). In joint mode require a score for every listed task. In separate mode use one comparison per task with its own eligible set. The same budget applies to each. min_candidates defaults to 2 and cannot be smaller.
* For joint use, give all nonnegative weights keyed by task with sum one, or a uniform floor f in [0, 1/n] for n tasks, or neither for the full simplex. The transformation w_i = f + (1 − nf)u_i maps the unit simplex onto the allowed domain. Separate comparisons accept no weight options. Only a single fixed vector or a uniform floor is supported. Specify rational weights such as "1/3" to avoid decimal sum errors.
* tolerance is an optional nonnegative difference on this endpoint. No default practical margin is assumed. delta is an optional bound on the absolute error of every input score in the same units. Provide a basis for either parameter when interpreting the audit. Omit delta when no bound is defensible.
* To replay selection from a source to a target, add --target SECOND.csv. Match tasks, metric, scale, direction and configuration identifiers between files. Only common coverage is used for eligibility. The target values evaluate the source menu at the requested budget after the source choice. Use manifest and domain knowledge to screen incompatible pairs first.

Invalid specifications, duplicate entries and invalid scores stop with a nonzero exit. A missing endpoint or task, insufficient shared coverage or an infeasible budget yields a stop_ state in results. The program never shrinks a budget, changes a required condition or silently turns a missing score into zero.

## How to read a result

Each results entry gives tasks, eligible identifiers, excluded_for_coverage and the decision state. Fractions are exact conditional on the supplied score text. Task order governs weight vectors. The highest score wins. For actual selection, a tie goes to the larger unweighted source mean and then to the lexicographically first identifier. At the list stage, tied loss goes to the largest sum of member means and then to the lexicographically first sorted tuple.

1. leaders gives each best gap against all rivals. Its sign defines unique_possible, tie_only or excluded. The witness is a weighting and rival_mixture is a dual bound, never a model ensemble. For known weights co_leaders includes all ties. For a tolerance ε, all_possible_near collects every configuration whose gap can reach −ε. An all-near list and the minimum list retaining at least one near-leader answer different questions.
2. sizes enumerates lists from 1 to budget. checked counts the lists, optimum_count counts minimisers before secondary tie rules, qualifying counts stored losses at most ε. worst_retention_loss refers to an oracle that can use the best retained score for each weight. minimum_within_budget can be null. The count of combinations grows rapidly. Use this implementation only for modest candidate sets and budgets.
3. Without a justified error bound, precision is stored_only for threshold decisions. Without a tolerance there is no threshold decision. A fixed weighted score can change by δ and a difference by at most 2δ. Taking extrema over unchanged sets preserves this bound. For worst loss R, certified_pass requires R + 2δ ≤ ε and certified_fail requires R − 2δ > ε. Other cases are unresolved. The sufficient_radius uses the displayed strict or inclusive inequality. The minimum size needs a pass there and a fail at every smaller size. The same gap bound applies to possible leaders and near-leaders. all_near_precision describes the stability of that full membership decision. An unresolved bound alone does not demonstrate a reversal.
4. In replay, total_supremum is the worst target loss under the actual source rule. omission plus selection decomposes one common point or its limit. When attained is false, choice_or_limit is the limiting choice. actual_choice_at_boundary can differ. checkable_weights and loss_at_checkable_weights give a feasible witness or nearby observation. A 2δ retention bound does not certify the identity of a newly selected member or the target loss after reselection. No sampling variability is estimated.
5. Report a conditional result only. A use recommendation requires relevant independent evidence, an appropriate endpoint and a meaningful margin outside this program.

## A precision diagnostic using the same release

    python3 -I -B audit_table.py examples/pooled.csv examples/floor.json
    python3 -I -B audit_table.py examples/perturbed.csv examples/shifted.json
    python3 -I -B audit_table.py examples/pooled.csv examples/unrestricted.json
    python3 -I -B build_examples.py new_examples

The 0.001 tolerance, 0.5% uniform floor and absolute change 0.000049 are diagnostic assumptions. The last command rebuilds every example from the pinned five input files. With 11 configurations, change all eight entries of ss_opm and novel by −0.000049 and of cellmapper_scvi|cellmapper_gauss_all_genes by +0.000049 before averaging within direction. The other 64 entries are fixed. Check all 88 entries against their four-decimal rounded values in examples/rounding.csv. This example assumes nearest rounding for illustration. It does not recover an unknown extra digit.

At the floor, the stored optimum 10383/10400000 passes. Its sufficient radius is only 17/20800000. The first run reports unresolved for the larger hypothetical bound. The second run recomputes all 55 pairs and reaches 57011/52000000. Zero pairs pass. With no floor and the same bound, three places remain the minimum for retaining one near-leader. Five configurations can come within the tolerance. No one has estimated the chance of these changes.

## Replication and provenance

    python3 -I -B check_tables.py . new_check
    python3 -I -B tests/test_protocol.py
    python3 -I -B tests/verify_adapter.py
    python3 -B tests/verify_faces.py
    python3 -m zipfile -e 02_Original_sources/Public_Aggregate_Replay.zip fixed
    python3 -I -B fixed/verify_public.py
    python3 -I -B fixed/check_decisions.py --inputs 03_Replay/input/op
    cd 03_Replay
    python3 -B src/replay.py new_replay
    python3 -B src/verify.py A new_replay

Check the enclosing SHA256SUMS.txt before running anything. All output directories above should be new. The last command and verify_faces.py require NumPy and SciPy. Once the five JSON records have been retrieved and verified, the commands above use only local files. The fixed subarchive keeps historical commands separate. Only its README, source notes and file manifest were updated. The table audit and adapter are outside it. The retrospective plan, unmodified input records, seven results in 03_Replay/A and derived checks in 04_Derived are preserved. See METHODS.md for field definitions, model identity and the exact tie test. See 05_Verification for the earlier numerical checks. For the identity of the nested archive see 06_Provenance/nested.json.

The study scripts in this copy are supplied for review and verification. See ACCESS.md for the scope of use, source attribution and restrictions. No public deposit or reuse licence is asserted.
