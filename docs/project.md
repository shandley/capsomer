# Capsomer: project overview

Last updated 2026-11-29. This page says what the project is for, the principles it follows, where it stands and what comes next. It is revised whenever any of those change. The detail lives elsewhere: the standard in `spec/data-model-draft.md`, the record of analyses in `docs/analysis-log.md`, and the workflow in its own repository, [capsomer-workflow](https://github.com/shandley/capsomer-workflow).

## Picking the work up

Read this section first if you are resuming.

- On 2026-12-01 the standard was handed to a new owner, who will work in a new repository. This repository will be archived as a reference. Read `HANDOFF.md` first; it supersedes the next steps below.

- Nothing is half done. Both repositories are committed and pushed, and no analysis is running.
- The work is waiting on the project owner for the seven open decisions at the end of this page. None of them blocks the first step below.
- The first thing to do is step 2 of "Next steps": test the read-level side of the catalog. Import the output of a taxonomic profiler (Kraken2 with Bracken is the usual pair) on the simulated reads into `taxon_profile`, then a second read-search output into `read_count`, `reference_entry` and `alignment`. Run `examples/table_evidence.py` afterwards and update "Evidence behind each table" in the specification.
- After any piece of work: add an entry to `docs/analysis-log.md`, update this page, and for a change to the standard add a row to the decision log in the specification.

## What the project is for

The project has three products.

- A data standard, Capsomer, for everything a virome analysis produces: sequences, counts, taxonomy and other labels, and the links among reads, contigs, genomes and clusters. Its scope is eukaryotic viruses including plant viruses, phages, read-based results for sequences too divergent or too rare to assemble, contig and genome results, taxonomy, study metadata, and results from the same samples by other methods such as 16S and bacterial metagenomes. A dataset must be usable by a person or an AI agent with nothing but the dataset itself.
- A workflow, capsomer-workflow, that runs a virome analysis and writes a Capsomer dataset.
- A publication describing both, with the evidence behind them.

The project is independent. It belongs to no consortium and depends on none, and a consortium may adopt it or not.

## Principles

For the standard:

1. A small number of table shapes (thing, count, label, link), with a catalog of named tables on top. New kinds of result should fit a shape, not add machinery.
2. The standard describes an analysis and never prescribes one. Clustering levels, cutoffs and tool choices are recorded, and the standard takes no position on what they should be.
3. No pipeline shapes the standard. A table enters the catalog on real output of one tool and is provisional until a second, independent tool fills it.
4. Every result can be followed to what it came from: a read to its contig, a contig to its genome and cluster, each to its taxon and to the run that said so.
5. Sequences that match nothing are kept and counted, and a search that found nothing is recorded as such.
6. A sequence is identified by its bases. Names are never keys, and no identifier depends on a prediction.

For the workflow:

1. It is opinionated. Each step should use the tool that does best on data of known truth, chosen by evidence and not by convention.
2. Contigs first, because most viromes are dominated by phage and contig-based phage analysis is the best developed. Read-based search is a separate module for discovering viruses that do not assemble.
3. It is one producer of the standard. The standard must not come to depend on it.
4. Ageing tools are replaced by maintained ones where a comparison supports it. Forking a tool is a last resort.

For the record:

1. Every analysis is logged with its data, versions, method, result and limits, and result tables are kept as files, so the work can be published and repeated.
2. Claims that turn out wrong are corrected in the open and listed as corrections.
3. Unpublished research data and working notes stay out of the public repositories.

## Where things stand

| Part | State on 2026-11-29 |
|---|---|
| Specification | Draft 4. Four shapes, eight rules, 27 catalog tables, a decision log, and a table of how well tested each part is. |
| Schema and library | LinkML schema, content identifiers, dataset writer, manifest, and a conformance checker with three severities. 27 tests pass. |
| Importers | Thirteen that add one tool's results to a dataset (assemblies, geNomad, Jaeger, VirSorter2, Cenote-Taker 3, PhaBOX2, CheckV, CheckM2, clusters, CoverM, read mappings, sequence alignments, fastp), and two that build a whole dataset (Hecatomb, ViroForge ground truth). |
| Evidence for the catalog | Seven groups of tables have two or more real tools behind them. Four tables have one. Five have none. The read-level tables rest on Hecatomb alone. |
| Worked examples | Contig tools on a simulated sample, checked against known truth. A comparison of five viral classifiers that includes about 1,000 genomes published after the tools' databases. |
| Workflow | Eight steps from reads to a checked dataset. Run end to end on two simulated samples. One step, viral identification, was chosen by comparison (geNomad with Jaeger). |
| Analysis log | Nine entries and a list of corrections. |
| Upstream | Three defects reported to ViroForge (issues 90, 91, 92), all open. |

## What has not been done

Measured against the scope above, these are the gaps.

- Read-based results. Only Hecatomb output has been imported. No taxonomic profiler and no second read-search pipeline has been tried, so `read_count`, `reference_entry`, `taxon_profile` and `read` are untested by the project's own rule. The workflow has no read-based discovery module.
- Taxonomy across releases. `taxon_change` has never been filled, and there is no importer for an ICTV or NCBI taxonomy release. Restating a dataset under a newer taxonomy is designed but not shown.
- Eukaryotic and plant viruses. The host category of a taxon is empty in every dataset so far, so the first test question (plant viruses by family) cannot be answered yet.
- Other data types. The claim that 16S and bacterial metagenome results fit the catalog is untested, apart from bacterial genome quality from CheckM2.
- Host, lifestyle and gene function. The tables are not specified.
- Use by an AI agent. No test has been run.
- Real data. Everything public here is simulated or from NCBI genomes. The workflow has not been run on a real virome or on a cluster.
- Study metadata. The sample table names MIxS terms but nothing checks values against MIxS.
- Publication. There is no outline or manuscript. Several figures in the specification are cited to unpublished surveys and need public sources.

## Next steps, in proposed order

1. Settle the open decisions below.
2. Test the read-level side: import a taxonomic profiler and a second read-search output, then build the workflow's discovery module on what holds up.
3. Specify host prediction and lifestyle from real output of two tools each, and add the steps to the workflow.
4. Import a taxonomy release and fill `taxon_change`, with host category for each taxon.
5. Run the workflow on a real, public virome, on a cluster.
6. Give the test questions to an AI agent with only a dataset and record how it does.
7. Outline the manuscript from the analysis log.

## Open decisions

For the standard:

1. Keep a sequence's name and producing run only in `sequence_source`, or add a convenience name back to `sequence`.
2. Whether to move `sequence.kind` to `sequence_source` as well.
3. Whether tables with fewer than two tools behind them are marked provisional in the schema, or only reported.
4. How data use terms and access tiers are recorded.

For the workflow:

5. The default minimum length for a contig accepted on Jaeger's call alone: 0, which keeps Jaeger's many finds on short contigs, or 5,000, which avoids most of its false calls.

For the project:

6. Whether the classifier comparison stays in this repository, where it shows the standard in use, or moves to the workflow repository, whose choices it justifies. This repository's standard takes no position on tools, and the comparison does.
7. Which real dataset to use first, and whether any of the lab's own data can be public.
