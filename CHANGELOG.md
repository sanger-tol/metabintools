# metabintools: changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

- **Breaking:** BINS files are now written in BINS 1.0, a zstd-compressed tab-separated format with `@HD`, `@PG`, `BIN`, `CONTIG` and `ANNOT` lines, read and written one line at a time. The JSON format is no longer read or written, so existing `.bins` files must be regenerated from their source data. See `docs/file_format.rst`.
- Each program call that writes a BINS file appends an `@PG` header line recording the command line. Merged files keep the `@PG` lines of their inputs, renumbered in timestamp order.
- The `ijson` dependency has been removed.
- `view`, `rename` and `trim` copy the `CONTIG` and `ANNOT` lines through without building contig or annotation objects. The `summarise bins`, `summarise groups` and `export contig2bin` commands stop reading at the first `CONTIG` line. `trim` still checks that every referenced contig is present, and `view`, `rename` and `summarise` do not check the contents of `CONTIG` and `ANNOT` lines.

## [[0.7.1](https://github.com/sanger-tol/metabintools/releases/tag/0.7.1)] - [2026-12-15]

- `import taxonomy --tool gtdbtk_ncbi` now accepts `Unclassified` in the `Majority vote NCBI classification` column and stores those bins as `unknown`, instead of failing validation. GTDB-Tk and manual taxonomy files are unchanged.

## [[0.7.0](https://github.com/sanger-tol/metabintools/releases/tag/0.7.0)] - [2026-12-15]

- Completeness and contamination are now stored as percentages (0-100, as reported by CheckM, CheckM2 and BUSCO) rather than converted to fractions. Filter expressions and the MiMAG thresholds use percentages accordingly (e.g. `completeness >= 90 and contamination <= 5`).
- Contamination values above 100% are accepted, and completeness is no longer capped at 100. BINS files created with earlier versions store fractions and need to be re-imported from the original quality reports to match this convention.

## [[0.6.0](https://github.com/sanger-tol/metabintools/releases/tag/0.6.0)] - [2026-12-11]

- FASTA export (`export fasta`) now writes bins in parallel. The new `--threads/-t` option sets the number of workers (default: CPU count).
- Gzipped FASTA output now uses compression level 6 instead of Python's default of 9, which is much faster with only a small increase in file size.
- BINS files are now parsed incrementally with `ijson` rather than loaded into memory as a single JSON document, which substantially reduces peak memory use when reading large files.
- The `summarise bins` command's `--include-statistics` and `--include-taxonomy` options can now be turned off with `--no-include-statistics` (`-S`) and `--no-include-taxonomy` (`-T`). Previously they were always enabled.
- The `summarise bins`, `summarise contigs` and `summarise groups` commands no longer load contig sequences, so they use much less memory.
- `export fasta` no longer holds every contig sequence in memory. Sequences are written to a temporary file (in the current directory) while the BINS file is read, which needs free disk space of roughly the total uncompressed sequence size. Threaded export is unchanged.
- `export fasta` no longer parses contig annotations, so they are not held in memory. This does not affect the FASTA output.
- `summarise bins` no longer parses contig annotations, so they are not held in memory. The bin summary is unchanged.
- `export gff` no longer loads contig sequences or holds all annotations in memory. Annotations are written to a temporary file as JSON (in the current directory) while the BINS file is read. The GFF output is unchanged.
- `merge` no longer holds every input's sequences and annotations in memory at once. Each input is read one contig at a time into temporary files in the current directory, which need free disk space of roughly the total size of the inputs. The merged BINS file is unchanged.

## [[0.5.0](https://github.com/sanger-tol/metabintools/releases/tag/0.5.0)] - [2026-11-19]

- Various performance fixes
- The GFF importing tool can now import multiple GFFs simultaneously by specifying the --gff option multiple times.

## [[0.4.0](https://github.com/sanger-tol/metabintools/releases/tag/0.4.0)] - [2026-09-30]

- Contigs and bins are now always sorted by length (longest first).

## [[0.3.3](https://github.com/sanger-tol/metabintools/releases/tag/0.3.2)] - [2026-09-30]

- Contigs can now have a coverage value of 0.

## [[0.3.2](https://github.com/sanger-tol/metabintools/releases/tag/0.3.2)] - [2026-09-29]

- Completeness/contamination values of exactly 0 are now allowed.

## [[0.3.1](https://github.com/sanger-tol/metabintools/releases/tag/0.3.1)] - [2026-09-29]

- Fixed a problem where bins with a '.' could not be matched against data from external files

## [[0.3.0](https://github.com/sanger-tol/metabintools/releases/tag/0.3.0)] - [2026-09-29]

- Coverage now requires a regular expression to be provided to identify the required column from the TSV.

## [[0.2.5](https://github.com/sanger-tol/metabintools/releases/tag/0.2.5)] - [2026-09-28]

- All import commands now apply the data file to be imported with an option rather than an argument.
- File format is now always referred to as a BINS file.

## [[0.2.4](https://github.com/sanger-tol/metabintools/releases/tag/0.2.4)] - [2026-09-25]

- Fix argument mismatch

## [[0.2.3](https://github.com/sanger-tol/metabintools/releases/tag/0.2.3)] - [2026-09-25]

- Fix erroneous import

## [[0.2.2](https://github.com/sanger-tol/metabintools/releases/tag/0.2.2)] - [2026-09-25]

- Change build system to hatchling for Conda build

## [[0.2.1](https://github.com/sanger-tol/metabintools/releases/tag/0.2.1)] - [2026-09-24]

- Read the isotype field of a tRNA annotation to get the gene, enabling compatibility with tRNAScan-SE

## [[0.2.0](https://github.com/sanger-tol/metabintools/releases/tag/0.2.0)] - [2026-09-24]

- Rename package to metabintools to avoid PyPi conflicts.
- Add `metabintools summarise groups` command which prints an aggregated TSV summary of MiMAG counts for each bin group.
- If importing NCBI taxonomy, now tries to find and set a submittable taxonomic name and taxID by querying ENA.

## [[0.1.0](https://github.com/sanger-tol/metabintools/releases/tag/v0.1.0)] - [2026-09-23]

Base release of metabintools.
