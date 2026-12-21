# Auditing published benchmark scores

This project examines how incomplete task coverage and the choice of task weights affect comparisons between bioinformatics methods. It also tests what happens when one panel determines a shortlist and another panel evaluates the choice.

**[Download Reproducibility.zip](./Reproducibility.zip)** or [browse the 68 files](./study/). Both contain the same study files. The named ZIP is the archive referenced in the manuscript. GitHub's “Download ZIP” option packages the whole repository, including the copy under `study/`.

## Try a comparison offline

The example below uses Python 3.10 or later and its standard library. If you downloaded the named ZIP, extract it to a new directory and run the commands in that directory. In a clone of this repository, run `cd study` first.

```sh
python3 -I -B audit_table.py examples/rna.csv examples/equal.json
python3 -I -B tests/test_protocol.py
python3 -I -B tests/verify_adapter.py
```

The first command compares two RNA-to-protein prediction conditions under equal weights. Of 22 configurations, 20 have both scores. The output gives `ss_opm` a mean score of 0.7132 and `senkin_tmp` a mean of 0.7099. This example illustrates a weighting choice. Other choices are described in the [worked examples](./study/README.md).

## Reproduce the analyses

| Task | Start here |
| --- | --- |
| Identify the eligible methods, evaluate a shortlist or specify a new score table | [Input and output guide](./study/README.md) |
| Check the score definitions and optimization procedure | [Methods](./study/METHODS.md) |
| Retrieve the pinned upstream sources | [Access, attribution and source terms](./study/ACCESS.md) |
| Locate comparison outputs and diagnostic checks | [Derived tables](./study/04_Derived/) and [verification results](./study/05_Verification/) |
| Trace records back to source conditions | [Provenance records](./study/06_Provenance/records/) |

The two examples of cross-panel selection use published prediction and Hi-C enhancement scores. The complete replay requires additional upstream files. Some independent checks also use NumPy and SciPy. See the [replication instructions](./study/README.md#replication-and-provenance) for retrieval, versions and command order.

## Check the download

The study archive occupies 221,215 bytes. Its SHA-256 digest is recorded in [SHA256SUMS.txt](./SHA256SUMS.txt). From the repository root on a system with GNU Coreutils, run:

```sh
sha256sum -c SHA256SUMS.txt
(cd study && sha256sum -c SHA256SUMS.txt)
```

The second command checks the 67 files listed in the internal manifest. The manifest itself is the 68th file.

## Scope and use

The ZIP and the browsable files preserve the original review snapshot, including its access notes. Those notes describe the snapshot at preparation time. The package contains selected aggregate scores and derived records. It does not include raw cell data, trained models or the full upstream releases. The Q03 calculation is an arithmetic example with no verified public match to its counts.

Consult [ACCESS.md](./study/ACCESS.md) and the source notices before reuse. This repository grants no additional licence to third-party material.
