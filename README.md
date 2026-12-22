# alntools

`alntools` is a specialized toolkit for efficiently working with read alignments. It creates a compact binary representation of alignments (PAF format) and provides powerful querying capabilities to analyze specific genomic intervals. Key features include:

- **Fast binary storage** of read alignments from PAF format with mutation encoding
- **Genome rearrangement detection** for identifying large insertions, deletions, and inversions from read alignment patterns
- **Segmentation analysis** for cutting contigs into segments at breakpoints, taken from read alignment patterns across multiple libraries, from intervals shared by contigs of other assemblies aligned to the contigs, or from a table of instances of known elements
- **Five query modes** for flexible analysis:
  - **Full mode**: Retrieves complete read, alignment and mutation details with read-based height calculations for stacked visualization
  - **Pileup mode**: Provides position-by-position mutation summaries for variant analysis
  - **Bin mode**: Generates binned coverage statistics with segregating sites analysis and mutation rate categorization (see [query → bin mode](docs/commands/query.md#bin-mode-semantics-mutations-vs-distance-columns) for how `mutation_count` differs from `dist_*` / median density)
  - **Consensus mode**: Identifies high-frequency variants above a consensus threshold for variant calling
  - **Variants mode**: Multi-library variant calling across multiple ALN files with comprehensive variant filtering
- **Coverage analysis** for comprehensive alignment statistics and identification of unaligned regions
- **Coverage intervals** for computing per-segment coverage fraction (x_coverage) against a reference segment table
- **Coverage matrix generation** for computing the mean per-base depth and its variance along each genomic segment across multiple libraries (MetaBAT2 depth input)
- **Segment adjacency / reach matrices** for counting reads supporting direct adjacency or longer-range connections between oriented segment sides
- **Break detection** for identifying positions with excessive read start/end clustering using statistical testing
- **Local deletion search** for finding reads that carry a deletion closely matching query intervals, with flanking mutation context
- **Per-read inspection** for dumping all alignments and mutations of a single read as tab-delimited tables
- **R interface** for seamless integration with analysis workflows in R

This makes alntools useful for visualizing and investigating read coverage and mutation patterns across regions of interest.

## Installation

### Dependencies

*   A modern C++ compiler (supporting C++17)
*   gnumake
*   OpenMP library (for threading support in bin queries)
    *   **Linux**: Usually included with gcc (`libgomp`)
    *   **macOS**: Install via Homebrew: `brew install libomp`

Tested on macOS 13.3.1 and Ubuntu 20.04 / 22.04.

#### For R Interface (Optional)

*   R (tested with 4.0+)
*   Rcpp package (`install.packages("Rcpp")`)

### Building

1.  Clone the repository:
    ```bash
    git clone https://github.com/eitanyaffe/alntools.git
    ```
2.  Compile the code:
    ```bash
    cd alntools
    make
    ```
    The executable will be located in `bin/macos/alntools` or `bin/linux/alntools`, depending on your system.
3.  (Optional) Install the executable:
    ```bash
    make install
    ```
    This copies the executable to /usr/local/bin.
4.  (Optional) Run tests:
    ```bash
    make test
    ```

## Commands

| Command | Description | Documentation |
|---------|-------------|---------------|
| [construct](docs/commands/construct.md) | Create binary ALN file from PAF file | [→](docs/commands/construct.md) |
| [info](docs/commands/info.md) | Show basic statistics for ALN file | [→](docs/commands/info.md) |
| [extract](docs/commands/extract.md) | Export ALN file to tab-delimited tables | [→](docs/commands/extract.md) |
| [verify](docs/commands/verify.md) | Verify ALN file consistency against original sequences | [→](docs/commands/verify.md) |
| [query](docs/commands/query.md) | Query ALN file with multiple analysis modes | [→](docs/commands/query.md) |
| [coverage](docs/commands/coverage.md) | Generate alignment coverage statistics | [→](docs/commands/coverage.md) |
| [breaks](docs/commands/breaks.md) | Find positions with excessive read start/end clustering | [→](docs/commands/breaks.md) |
| [rearrange](docs/commands/rearrange.md) | Detect genome rearrangements from read alignments | [→](docs/commands/rearrange.md) |
| [segments](docs/commands/segments.md) | Cut contigs into segments at breakpoints from reads, aligned assemblies or known element instances | [→](docs/commands/segments.md) |
| [cov_matrix](docs/commands/cov_matrix.md) | Compute per-base coverage matrix for segments across libraries | [→](docs/commands/cov_matrix.md) |
| [csegment_coverage](docs/commands/csegment_coverage.md) | Compute coverage statistics for csegments (clustered segments) across libraries | [→](docs/commands/csegment_coverage.md) |
| [seg_matrix](docs/commands/seg_matrix.md) | Generate segment adjacency and reach matrices from read alignments | [→](docs/commands/seg_matrix.md) |
| [seg_junctions](docs/commands/seg_junctions.md) | Report read junctions between flank sides and intervening events | [→](docs/commands/seg_junctions.md) |
| [homologs](docs/commands/homologs.md) | Find homologous regions using kmer-based search | [→](docs/commands/homologs.md) |
| [inspect_read](docs/commands/inspect_read.md) | Print detailed alignment and mutation information for a single read | [→](docs/commands/inspect_read.md) |
| [get_read_ids](docs/commands/get_read_ids.md) | Assign each read to the bin with the longest segment intersection | [→](docs/commands/get_read_ids.md) |
| [cov_intervals](docs/commands/cov_intervals.md) | Compute x_coverage (fraction covered) per segment interval | [→](docs/commands/cov_intervals.md) |
| [get_local_deletions](docs/commands/get_local_deletions.md) | Find reads with a deletion matching query interval endpoints | [→](docs/commands/get_local_deletions.md) |
| version | Print the tool version (also `-v`, `--version`); the version is kept in `VERSION` | |

## Alignment filtering

Commands that count alignments share one filter: clip mode, clip margin, mutation percentage and alignment length. The clip mode decides which alignments count when part of the read is left unaligned (see [cov_matrix](docs/commands/cov_matrix.md) for all modes):

- `complete`: the alignment covers the whole read, within `-clip_margin` bp of each read end.
- `end_unique`: as `complete`, plus alignments that leave one read end unaligned where the alignment reaches the contig end (a read overhanging the contig), provided no other alignment of the same read overlaps more than half of it. This keeps depth near contig ends without counting reads at secondary placements.

`cov_matrix`, `csegment_coverage` and `get_read_ids` default to `end_unique`; `cov_matrix` defaults to `-variance_mode empirical` (per-base variance along the segment). `cov_intervals` defaults to `complete` and `query` to `all`; `query` does not accept `end_unique`.

## Documentation

- **[File Formats](docs/file-formats.md)**: Detailed specifications for all input and output file formats
- **[R Interface](docs/r-interface.md)**: R interface documentation for integrating alntools into R workflows
- **[Version log](CHANGELOG.md)**: what changed between versions, with migration notes from 1.00

## Quick Start

```bash
# 1. Create binary alignment file from PAF
alntools construct -ifn_paf examples/align_100.paf -ofn output/test.aln

# 2. View basic statistics
alntools info -ifn output/test.aln

# 3. Query specific intervals
alntools query -ifn_aln output/test.aln \
   -ifn_intervals examples/intervals_large.txt \
   -odir output/query -mode full

# 4. Generate coverage statistics
alntools coverage -ifn output/test.aln -ofn_prefix output/coverage

# 5. Detect structural variations
alntools rearrange -ifn_aln output/test.aln -odir output/rearrangements

# 6. Perform segmentation analysis
alntools segments -ifn_aln output/test.aln -ifn_contig_table contigs.txt -odir output/segments

# 7. Print the tool version
alntools version

```

## Running Tests

The repository includes tests that demonstrate functionality and verify correctness:

```bash
# Run all CLI tests 
make test

# Run specific test groups
make test_basic           # Basic functionality
make test_query_all       # All query modes (full, pileup, bin, consensus, variants)
make test_query_consensus # Consensus mode specifically
make test_query_variants  # Variants mode specifically
make test_coverage        # Coverage analysis
make test_genes           # Gene annotation functionality
make test_R_commands      # R interface tests
```

For more details on test scenarios, see `test.mk`.

## License

See [LICENSE](LICENSE) file for details.

## Contributing

Contributions are welcome! Please feel free to submit issues and pull requests.