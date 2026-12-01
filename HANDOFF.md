# Handing over Capsomer

This brief is for the person taking over Capsomer. The project is now yours to run. Start a new repository that you own. This repository will be archived and kept read-only as a reference. You may reuse any of it, rebuild it from scratch, or take a different design altogether.

The brief separates five things:

- the goal and the rules that are fixed
- how the result will be judged
- what the work so far has established
- what you can reuse
- the current design, which is one candidate answer and nothing more

Last updated 2026-12-01.

## What you own now, and what comes later

You own the data standard: the specification, the schema and whatever library you build to write and check datasets.

The workflow, [capsomer-workflow](https://github.com/shandley/capsomer-workflow), stays as it is for now. It runs a virome analysis from reads to a Capsomer dataset. You take it over once your standard has been tested on a real virome dataset. Until then, treat it as one example producer of the format. Your design should not bend to fit it.

## The problem

Consortium metadata schemas record that a result file exists and which tool made it. None of them says what the file contains. So every virome pipeline writes its own tables with its own columns. Results from two pipelines, or two studies, cannot be combined without custom code.

Capsomer is meant to define the inside of those files: the sequences, counts, taxonomy and other labels a virome analysis produces, and the links among reads, contigs, genomes and clusters of genomes. The scope is:

- eukaryotic viruses, including plant viruses, and phages
- results from reads too divergent or too rare to assemble, alongside contig and genome results
- taxonomy, and study metadata
- results from the same samples by other methods, such as 16S and bacterial metagenomes

The project belongs to no consortium. A consortium may adopt it or not.

## Fixed requirements

These four rules hold whatever you build. Everything else is open.

1. **The standard describes an analysis and never prescribes one.** Clustering levels, identity cutoffs, quality filters and tool choices are recorded as data. The standard never sets or recommends their values.
2. **Sequences that match nothing are kept and counted.** A search that found nothing is recorded, so "searched and found nothing" can be told apart from "never searched".
3. **A dataset can be used with nothing but the dataset.** A person or an AI agent given only the files must be able to tell what every table means and how the tables join.
4. **Nothing enters the standard on one tool's say-so.** A table, and in practice any column or feature, is provisional until the output of a second, independent tool fills it. This keeps the standard from taking the shape of one pipeline. The current draft adopted this rule late and broke it often (see "The current design" below).

## How the work will be judged

The specification lists 21 test questions, under "Questions the model must answer" in `spec/data-model-draft.md`. Examples: what share of each library's reads comes from plant viruses, by family, after removing taxa found in negative controls; which read clusters have only weak protein hits and map to no contig; how many high-quality viral genomes each sample holds.

Treat the questions as acceptance tests. Whatever design you choose should answer them by query on test data, and the answers should agree with known truth where the data has it. You may revise the questions, but say why in writing.

Eleven of the 21 have been written as SQL and run (`examples/questions.sql`, `examples/viroforge_skin/questions.sql`). None has been tried by an AI agent given only a dataset, which is the test behind requirement 3.

## What the work so far has established

These results come from data, not from design preference. They stay true whatever you build. The methods and limits of each are in `docs/analysis-log.md`.

- **Viral classifiers with different outputs fit one table.** geNomad, VirSorter2, Cenote-Taker 3, PhaBOX2 and Jaeger report three scores, one score or none, and either a call for every sequence or only a list of viral ones. All five went into one table of viral calls without changing it. Keeping a row for "examined and not called viral" was what made this work.
- **The same contig comes from more than one run.** In the first test, MEGAHIT and metaSPAdes assembled byte-identical contigs from one sample. A design that stores one name and one producing run per sequence cannot record that. This is why the current draft keeps sequences apart from the runs that produced them.
- **Naming a sequence by a hash of its bases works across runs and samples.** It found those shared contigs without any extra step. It also means a contig has no readable name unless one is stored alongside it, which is a cost worth weighing.
- **No single classifier is best for unknown viruses.** On about 1,000 viral genomes deposited at NCBI after the tools' reference databases were built, the results were:
  - On 5 kb pieces of very distant viruses, Jaeger found 86% against 79% for geNomad.
  - On 10 kb pieces, geNomad found 90% against 84% for Jaeger.
  - Together they found 94% at 10 kb.
  - Jaeger called 7% of non-viral 2 kb pieces viral.

  Full results are in `examples/classifier_benchmark/README.md`.
- **Two classifiers recovered more viral contigs on a simulated sample.** Adding Jaeger's calls to geNomad's raised the truly viral contigs recovered from 73 to 80 of 112, and added no non-viral contig.
- **ViroForge, the simulator used for test data, has known defects.** Three are filed as issues 90, 91 and 92 on its repository:
  - Duplicate read names break read pairing.
  - Reagent bacteria are random sequence unless a database path is given.
  - Background contaminant genomes repeat.

  ViroForge's "novel" viruses are RefSeq genomes that the tools were trained on, so it cannot test discovery of new viruses. The dated-deposit approach in the classifier comparison can.

## What you can reuse

**Test data with known truth.** Two simulated skin viromes from ViroForge, two simulated gut viromes, the recent NCBI viral genomes and the non-viral pieces used in the classifier comparison. Accession lists are in `examples/classifier_benchmark/results/`. The working files are large and stay on Scott's machine, not in this repository. Ask him for a copy.

**Installed tools and databases.** About 28 GB of tool environments and databases are on the same machine, under the ignored folder `examples/viroforge_skin/tools/`. Several tools needed workarounds on Apple Silicon:

- VirSorter2 2.2.4 runs only in an Intel environment under Rosetta, with `--use-conda-off`.
- CheckM2 1.1.0 on macOS needs Python's multiprocessing start method set to fork.
- MEGAHIT 1.2.9 crashes with more than one thread on this Mac.
- Cenote-Taker 3 and PhaBOX2 also run as Intel environments. PhaBOX2 needs `transformers` below 4.49.
- viralVerify was dropped because its database sits behind a download page that blocks scripts.

**Knowledge of real tool output.** The importers in `src/capsomer/importers/` record what each tool writes in practice, including quirks such as Hecatomb rows shorter than their header. Even if you rewrite the code, read them before writing your own parsers.

**The conformance checker idea.** `src/capsomer/validate.py` grades problems as critical, error or warning, after the pointblank validation package. A missing table and a count total that falls short of the library total are different kinds of failure.

## The current design is one candidate

The specification (`spec/data-model-draft.md`, draft 4) builds every table from four shapes:

- a thing table, one item per row (samples, sequences)
- a count table, one item in one library (an OTU table)
- a label table, one statement about one item by one tool run (a taxonomy table)
- a link table, one statement about two items (a read aligned to a contig)

A catalog of 27 named tables sits on top. Sequences are identified by a GA4GH digest, a standard hash of the bases. The schema is written in LinkML, the schema language MIxS uses. Datasets are folders of Parquet files with a JSON manifest.

A review on 2026-12-01 found the code small and proportionate, about 4,300 lines including the schema, but the specification broader than the evidence behind it:

- Of the 27 tables, `sequence_relation` and `taxon_change` appear in no example dataset. `read`, `identifier_map` and `taxon_profile` are filled only from simulated truth.
- The read-based tables (`read_count`, `reference_entry`, `taxon_profile`) rest on one pipeline, Hecatomb, so the most distinctive part of the scope is the least tested.
- The design for storing both reads of a pair as one unit is never used in real data. Five ways of handling paired reads are specified, and real data has used one.
- Columns that nothing fills include `taxon.host_category`, which the plant-virus question needs, most of the reference database description, and the access tiers.
- About 40 of the 46 design decisions were made in one day, before the two-tool rule existed.
- Six of the tables describe tool runs, their settings and the databases they read. Even four bacterial genomes scored by CheckM2 make a dataset of 13 tables. That is a lot to ask of a researcher who wants something like a phyloseq object in R.

A good start would be to decide which parts of this you keep, cut or replace. The design ideas worth testing first are the four shapes and naming sequences by their bases. Both did well against real output.

## Open questions that are yours

- Whether a sequence carries a readable name directly, or only through the table of runs that produced it.
- Whether a sequence's kind (contig, read cluster, reference) belongs to the sequence or to each run that produced it. The same bases can arrive as both a contig and a reference.
- How provisional tables and columns are marked: in the schema itself, or only in a report.
- How data use terms and access levels are recorded, and whether per table or per row.
- Several figures in the specification are cited to background surveys that are not public. Each needs a public source before anything is published. Scott can share the surveys.
- What to test next. The largest gaps are a second read-based tool (a taxonomic profiler such as Kraken2 with Bracken), a taxonomy release with host categories so plant viruses can be found, and a real public virome.

## Where to find things in this repository

| Path | What it holds |
|---|---|
| `spec/data-model-draft.md` | The draft 4 specification, its decision log and the table of evidence behind each table |
| `docs/analysis-log.md` | Every analysis: question, data, versions, method, result, limits, and a list of corrections |
| `docs/project.md` | The overview as it stood at handover |
| `src/capsomer/` | Schema, identifiers, dataset writer, checker and importers |
| `examples/` | Worked examples, the classifier comparison and the SQL test questions |
| `tests/` | 27 unit tests, which pass at handover |
