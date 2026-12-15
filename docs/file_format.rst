File Format
===========

The ``.bins`` File Format
--------------------------

A ``.bins`` file is a tab-separated text file, version 1.0, that contains all data related to a set of metagenomic bins. It can optionally be compressed using zstd compression (as ``.bins.zstd``).

The format is designed to be read in a single streaming pass: each line is one record, and the file is read and written one line at a time. Because all ``BIN`` lines come before the ``CONTIG`` and ``ANNOT`` lines, a command that only needs the bins can stop reading at the first ``CONTIG`` line.

Structure
~~~~~~~~~

The file has four sections, which must appear in this order and must not be mixed:

1. Header lines, starting with ``@``
2. ``BIN`` lines, one per bin
3. ``CONTIG`` lines, one per contig
4. ``ANNOT`` lines, one per annotation, grouped by contig in the same order as the ``CONTIG`` lines

.. code-block:: text

   @HD	VN:1.0
   @PG	ID:metabintools-1	PN:metabintools	VN:0.7.1	DT:2026-12-15T10:00:00Z	CL:metabintools view project.bins
   BIN	id=bin.1	import_name=bin1.fa	group=metabat	contigs=["contig_1","contig_2"]
   CONTIG	id=contig_1	header=contig_1	sequence_length=1234	topology=circular	...
   CONTIG	id=contig_2	header=contig_2	sequence_length=987	...
   ANNOT	contig=contig_1	seqname=contig_1	source=Prodigal	feature=CDS	start=1	end=300	strand=+	frame=0	attributes={}

Header
~~~~~~

The first line must be the ``@HD`` line, which records the format version. Files with a different version, or without this line, are rejected.

Each program call that writes the file appends one ``@PG`` line, so the file records its history. A ``@PG`` line has these tags:

- **ID**: Identifier of this call, ``metabintools-N``. N is one more than the highest number already used in the file, so IDs follow the order of the ``DT`` timestamps.
- **PN**: Program name (``metabintools``).
- **VN**: metabintools version that wrote the call.
- **DT**: UTC time of the call, as ``YYYY-MM-DDThh:mm:ssZ``.
- **PP**: ID of the previous ``@PG`` line, if there was one. It must name an earlier ``@PG`` line in the same header.
- **CL**: The command line of the call.

IDs must be unique within a file. When files are merged, identical ``@PG`` lines are kept once, the lines are sorted by ``DT`` (lines without one come first), and the IDs are renumbered in that order, with ``PP`` updated to match. Inputs that both start at ``metabintools-1`` therefore do not clash in the merged file.

Data lines
~~~~~~~~~~

Every data line starts with its record type (``BIN``, ``CONTIG`` or ``ANNOT``), followed by ``key=value`` fields separated by tabs. Keys are unique within a line. Unknown keys are ignored when reading, so new keys can be added later without breaking older readers.

Tabs, carriage returns and line feeds may not appear in any value. Lists and dictionaries are stored as JSON in a single field.

Bins
~~~~

A ``BIN`` line describes one bin.

Mandatory fields:

- **id**: Unique bin identifier
- **import_name**: Name of the file the bin was imported from
- **group**: Group the bin belongs to, e.g. the binner
- **contigs**: JSON list of the contig IDs in the bin

Optional fields, present only when the bin has them:

- **Statistics**: ``length``, ``longest``, ``n_contigs``, ``n_circular``, ``n50``, ``coverage``, ``completeness``, ``contamination``, ``quality_tool``, ``n_unique_trnas``, ``has_5s``, ``has_16s``, ``has_23s``, ``mimag``
- **Taxonomy**: ``tax_source``, ``tax_classification``, ``tax_kingdom``, ``tax_phylum``, ``tax_class``, ``tax_order``, ``tax_family``, ``tax_genus``, ``tax_species``, ``taxon_name``, ``taxid``

.. code-block:: text

   BIN	id=bin.1	import_name=bin1.fa	group=metabat	contigs=["contig_1","contig_2"]	length=2500000	n_contigs=2	completeness=95.0	mimag=high	tax_source=gtdbtk	tax_phylum=Proteobacteria

Contigs
~~~~~~~

A ``CONTIG`` line describes one contig.

CONTIG lines are sorted by ``sequence_length``, longest first. Contigs of equal length may appear in any order. The reader rejects a file whose CONTIG lines are out of this order.

Mandatory fields:

- **id**: Unique contig identifier
- **header**: Full header from the original FASTA file
- **sequence_length**: Length of the sequence in bp

Optional fields:

- **sequence**: DNA sequence (ACGTN). Present when the sequence is stored in the file.
- **topology**: ``linear`` or ``circular``
- **coverage**: Average depth of coverage
- **gc**: GC content (0.0-1.0). Computed from the sequence when not stored.

Annotations
~~~~~~~~~~~

An ``ANNOT`` line describes one annotation of a contig. The ``contig`` field names the contig that owns it. All ``ANNOT`` lines for a contig must be together, and the contigs must appear in the same order as their ``CONTIG`` lines. A contig with no annotations has no ``ANNOT`` lines.

Mandatory fields:

- **contig**: ID of the contig the annotation belongs to
- **seqname**: Name of the sequence the feature is on
- **source**: Source of the annotation
- **feature**: Type of the feature
- **start**: Start position (1-based)
- **end**: End position (1-based)
- **strand**: ``+``, ``-`` or ``.``
- **frame**: Reading frame

Optional fields:

- **score**: Score of the feature
- **attributes**: JSON object of additional attributes. Defaults to ``{}``.

Compression
-----------

Files ending in ``.bins.zstd`` are compressed using Zstandard. Most metabintools commands automatically detect and handle compression, so you can use compressed and uncompressed files interchangeably.

To compress an existing BINS file:

.. code-block:: bash

   metabintools view input.bins -z -o input.bins.zstd
