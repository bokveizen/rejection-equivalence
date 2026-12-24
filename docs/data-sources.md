# Data sources and transformations

## PrefLib

Source: [PrefLib data release v1.0](https://github.com/PrefLib/PrefLib-Data/releases/tag/v1.0), pinned commit `6e2e9dcef5ee624383e3e2031f741728dd64d032`.

`experiments/data/sources/preflib-full/source-index.json` records archive URLs and SHA-256 hashes for the selected approval collections. The converters expand voter multiplicities and retain candidates with zero support. The source approval categories are used as approvals; conversion metadata accompanies each profile.

## Pabulib

Source: [Pabulib](https://pabulib.org/). `experiments/data/sources/pabulib-expanded/source-index.json` pins the 857 selected file URLs and hashes. The manifest fixes the election selection used in the paper.

We use a **unit-cost approval projection**: selected projects become candidates and each voter's approved projects become their approval set. Each selected project has unit cost in this multiwinner experiment. Empty approval sets, repeated voter instances, and unsupported project columns are preserved.

## Sampling

The parent catalog has 204 PrefLib and 857 Pabulib profiles. Eligibility requires at least 200 voters and 12 candidates, yielding 32 and 491 eligible parents respectively. For each parent, the deterministic sampler selects 200 voter instances and 12 candidates without replacement, independently for three replicates, with seed 20261008. The row/column restrictions, original indices, and matrix-content hashes are recorded. No resampling filters out empty ballots or zero-support candidates.

Source download manifests, expected parent catalog, and reference sampled catalog are versioned. Raw files and generated matrices are not committed. Users should cite PrefLib and Pabulib and the original election collections when using their data; upstream source terms continue to apply.

## Licensing and attribution

The repository's MIT License covers its original software and documentation. Third-party election data and source metadata retain their upstream licenses and attribution requirements, including when downloaded or converted by these tools.

### PrefLib terms

The pinned PrefLib-Data repository includes a [GNU GPL version 3 license](https://github.com/PrefLib/PrefLib-Data/blob/6e2e9dcef5ee624383e3e2031f741728dd64d032/LICENSE). Individual collections also provide source-specific notices and required citations in their `info.txt` files. Those files and their hashes are identified in `experiments/data/sources/preflib-full/source-index.json`.

In particular, the [Polis collection notice](https://github.com/PrefLib/PrefLib-Data/blob/6e2e9dcef5ee624383e3e2031f741728dd64d032/datasets/00069%20-%20polis/info.txt) identifies its original data as **Creative Commons Attribution 4.0 International (CC BY 4.0)**. Retain the original source attribution and identify the approval conversion and sampling described above. Consult each collection's notices and required citations when using its data; the repository-level license alone does not describe every original collection's terms.

### Pabulib terms

As checked on 24 October 2026, no explicit blanket data license is stated on the [Pabulib About page](https://pabulib.org/about), the [data-format page](https://pabulib.org/format), or its [official data snapshot repository](https://github.com/pabulib/pabulib_files). The snapshot repository contains no license file. The data's availability therefore should not be described as an MIT, Creative Commons, or public-domain license grant.

Pabulib data remain subject to any applicable terms from Pabulib and the original providers. Consult the relevant election's metadata and source notices, and contact Pabulib or the provider if the permission needed for a proposed reuse is unclear. Cite [Pabulib](https://pabulib.org/citations) and the original election sources when using their data.

### PrefLib archive versions

The v1.0 release replaced ten ZIP containers on 27 October 2026. All 467 member names and file contents were compared against the original pinned archives. They match exactly. The downloader accepts either original SHA-256 hashes or the reviewed replacements in `experiments/data/sources/preflib-full/repacked.json`. The generated source index records the actual asset identifiers and hashes used for conversion. Any other checksum still fails.
