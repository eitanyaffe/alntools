# segments

Cuts contigs into segments at breakpoints. The breakpoints come from one of three sources, chosen with `-style`:

- `reads` (default): reads aligned to the contigs. A breakpoint is where reads dangle away from the contig.
- `assembly`: contigs of other assemblies (and of the same assembly) aligned to the contigs. A breakpoint is an end of an interval whose two ends are shared by a group of alignments.
- `catalog`: a table of instances of known elements on the contigs, and the breakpoints and segments of an earlier `reads` run. Those segments (base segments) are kept as they are, and an instance that lies within one of them is cut out of it.

## Syntax

```bash
alntools segments -ifn_aln <input.aln> -ifn_contig_table <contigs.txt> -odir <output_dir> [options]
# OR for multi-library analysis:
alntools segments -ifn_libraries <libraries.txt> -ifn_contig_table <contigs.txt> -odir <output_dir> [options]
# OR for the catalog style, which reads no alignments:
alntools segments -style catalog -ifn_breakpoints <breakpoints.txt> -ifn_base_segments <segments.txt> \
  -ifn_instances <instances.txt> -ifn_contig_table <contigs.txt> -odir <output_dir> [options]
```

## Parameters

**Mandatory Arguments:**
* Either `-ifn_aln <fn>`: Single ALN file (treated as library "sample")
* Or `-ifn_libraries <fn>`: Tab-delimited library table with header columns `lib_id` and `aln_fn`
* `-ifn_contig_table <fn>`: Tab-delimited contig table with header columns `contig` and `length`
* `-odir <dir>`: Output directory for result files; it must exist
* Catalog style: `-ifn_breakpoints <fn>` and `-ifn_instances <fn>` take the place of the alignments

**Style:**
* `-style <reads|assembly|catalog>`: Source of the breakpoints (default: reads)

**Breakpoint Detection Parameters (reads style):**
* `-max_margin <int>`: Maximum margin tolerance for breakpoint clustering (default: 20)
* `-min_anchor_length <int>`: Minimum anchor alignment length (default: 1000)
* `-min_dangle_length <int>`: Minimum length for an alignment to count as a continuation of the anchor (default: 1000)
* `-max_anchor_mutations_percent <double>`: Maximum mutations percentage for anchor alignments (default: 0.1)
* `-min_alignment_distance <int>`: Minimum distance between anchor and a continuation on the same contig (default: 200)

**Breakpoint Selection Parameters (reads style):**
* `-min_breakpoint_read_support <int>`: Minimum read support for selecting breakpoints (default: 2)
* `-min_breakpoint_frequency <double>`: Minimum frequency for selecting breakpoints (default: 0.2)

**Interval Parameters (assembly style):**
* `-max_margin <int>`: Two alignment ends within this distance count as the same end (default: 20)
* `-min_interval_support <int>`: Minimum number of alignments in the group of an interval (default: 20)
* `-max_interval_mutations_percent <double>`: Maximum mutations percentage of an alignment that supports an interval (default: 1)
* `-min_interval_length <int>`: Minimum interval length; shorter alignments are ignored (default: 200)
* `-min_flank_length <int>`: An alignment end counts only if the aligned contig continues this far past it; 0 disables the test (default: 0)
* `-interval_weight <loci|libraries>`: Intervals are taken by weight, which counts their alignments (`loci`) or the libraries they come from (`libraries`) (default: loci)
* `-interval_length_power <double>`: The weight is multiplied by the interval length to this power; 0 ignores length (default: 0)
* `-tmp_dir <dir>`: Directory for unpacking gzipped ALN files (default: /tmp)

**Catalog Parameters (catalog style):**
* `-ifn_breakpoints <fn>`: `breakpoints.txt` written by an earlier run in the reads style
* `-ifn_base_segments <fn>`: `segments.txt` written by the same run
* `-ifn_instances <fn>`: Tab-delimited table with header columns `instance`, `contig`, `start`, `end` (1-based, inclusive) and `element`
* `-max_margin <int>`: An instance may reach this far past an end of its base segment, and an instance end this close to an end of the base segment is placed on it (default: 20)

**Segment Generation Parameters (all styles):**
* `-segment_prefix <string>`: Prefix of the segment identifiers (default: s)
* `-min_segment_length <int>`: Minimum segment length for filtering breakpoints (default: 200)
* `-max_segment_length <int>`: Segments longer than this are split by artificial breakpoints; 0 disables splitting (default: 0)

## Examples

```bash
# Single library segmentation analysis
alntools segments -ifn_aln output/sample.aln -ifn_contig_table contigs.txt -odir output/segments

# Multi-library analysis with custom parameters
echo -e "lib_id\taln_fn\nlib1\toutput/sample1.aln\nlib2\toutput/sample2.aln" > libraries.txt
alntools segments -ifn_libraries libraries.txt -ifn_contig_table contigs.txt -odir output/segments \
  -min_segment_length 500 \
  -min_breakpoint_read_support 3 \
  -min_breakpoint_frequency 0.3

# Assembly style: each library holds the contigs of one assembly aligned to the target contigs
alntools segments -style assembly -ifn_libraries assemblies.txt -ifn_contig_table contigs.txt \
  -odir output/segments \
  -min_interval_support 20 \
  -max_interval_mutations_percent 1

# Catalog style: the segments of a reads-style run are kept, instances of known elements are cut inside them
alntools segments -style catalog -ifn_breakpoints output/reads/breakpoints.txt \
  -ifn_base_segments output/reads/segments.txt -ifn_instances instances.txt \
  -ifn_contig_table contigs.txt -odir output/segments
```

## Input File Formats

- **ALN file**: Binary alignment file created by the `construct` command. The assembly style also reads
  files built with `construct -no_mutations T` and gzipped files (`.aln.gz`), which it unpacks to
  `-tmp_dir` one at a time
- **Libraries file**: Tab-delimited file with columns `lib_id` and `aln_fn`. In the assembly style each
  library is one assembly whose contigs were aligned to the target contigs
- **Contig table**: Tab-delimited file with columns `contig` and `length`; contigs not in the table are ignored
- **Breakpoints file** (catalog style): `breakpoints.txt` of a reads-style run on the same contigs
- **Base segments file** (catalog style): `segments.txt` of that run, covering every contig of the
  contig table from end to end and not split by `max_segment_length`. Run it with a `-segment_prefix`
  of its own (for example `a`) to tell base segments from segments
- **Instances file** (catalog style): one row per instance of an element on a contig. Extra columns are
  ignored. Instances may overlap; how they were found is up to the caller

## How Segmentation Works (reads style)

### 1. Breakpoint Detection

For each library, the tool identifies potential breakpoints by analyzing read alignment patterns:

A breakpoint is called at an anchor boundary when the read does **not** continue
along the same contig past that boundary, i.e. the read dangles away from the contig.

**Breakpoint Types:**
- **dangle_left**: Read dangles off the left side of the anchor (breakpoint at the anchor's contig start)
- **dangle_right**: Read dangles off the right side of the anchor (breakpoint at the anchor's contig end)

Strand is taken into account: for a reverse-strand anchor the read-order sense of the two
boundaries is swapped.

**Detection Criteria:**

Each alignment of the read is tested as an anchor, and each of its two boundaries is
tested separately:
- Anchor must be at least `min_anchor_length` bp with ≤ `max_anchor_mutations_percent` mutations
- The read must extend at least `min_alignment_distance + min_dangle_length` bp past the
  anchor boundary, so that a continuation could have been observed had one existed
- No **continuation** may exist on that side. An alignment counts as a continuation when it
  lies within `min_alignment_distance` bp of the anchor boundary in read coordinates (gap or
  overlap), is on the same contig and strand, is at least `min_dangle_length` bp long, and
  is within `min_alignment_distance` bp (gap or overlap) of the contig end facing that
  boundary: the contig end for a forward-strand anchor tested at its read end, the contig
  start for a forward-strand anchor tested at its read start, and the reverse for a
  reverse-strand anchor

Note that `min_dangle_length` and `min_alignment_distance` act purely as rejection
thresholds on candidate continuations; the dangling part of the read itself is not measured.

### 2. Breakpoint Aggregation

Breakpoints from all libraries are clustered into aggregate breakpoints:
- Breakpoints within `max_margin` bp on the same contig and type are grouped
- Coordinate is determined by the mode (most frequent position) within the cluster
- Support and coverage are calculated per library

### 3. Breakpoint Filtering

Aggregate breakpoints are selected based on two criteria (either passes):
- **Global threshold**: `read_support` ≥ `min_breakpoint_read_support` AND `frequency` ≥ `min_breakpoint_frequency`
- **Per-library threshold**: At least one library meets both thresholds independently

### 4. Segment Generation

Selected breakpoints are used to define genomic segments:
- Breakpoints are sorted by coordinate within each contig
- Only breakpoints that maintain segments ≥ `min_segment_length` are used
- Breakpoints too close to contig boundaries (< `min_segment_length`) are filtered out
- If `max_segment_length` > 0, any remaining gap longer than it is split evenly by
  artificial coordinates, which have no breakpoint id; splitting is disabled when it is 0
- Segments are created between consecutive accepted breakpoints

**Output:**
- All segments are retained (even if shorter than threshold)
- Warning is issued for segments shorter than `min_segment_length`

## How Segmentation Works (assembly style)

The alignments are of contigs against contigs: the target assembly against itself and other assemblies
against it. An element present in many copies or many assemblies gives many alignments that start and end
at the same two positions of a target contig.

### 1. Alignments

An alignment is kept if it spans at least `min_interval_length` bp of the target contig and has at most
`max_interval_mutations_percent` mutations per aligned bp. With `min_flank_length` above 0, each end must
also be followed by at least that many unaligned bp of the aligned contig, or lie within `max_margin` bp
of the end of the target contig.

### 2. Intervals

Two kept alignments on a contig are linked when their starts are within `max_margin` bp of each other and
so are their ends. Alignments connected through such links form a group (single linkage). A group gives
one interval: its start is the most frequent start in the group and its end the most frequent end (among
equally frequent positions, the one closest to the median). The support of the interval is the number of
alignments in the group; its libraries are the libraries they come from. Intervals with support below
`min_interval_support`, or shorter than `min_interval_length`, are dropped.

### 3. Breakpoints

The weight of an interval is its support (or its number of libraries), multiplied by its length to the
power `interval_length_power`. Intervals are taken by decreasing weight (ties: longer first). Each end of
an interval is judged on its own against the breakpoints called so far and the contig ends:

- within `max_margin` bp of a breakpoint or a contig end: it is that position, and no breakpoint is added.
- inside an interval taken before: the interval is trimmed to where that interval ends.
- closer than `min_segment_length` to a breakpoint or a contig end: the interval reaches to that position,
  so the heavier interval keeps its ends and the gap goes to the lighter one.
- otherwise the end becomes a breakpoint (types `interval_start` and `interval_end`).

An interval is dropped when nothing is left of it, which is the case for an interval inside one taken
before, or when what is left is shorter than `min_segment_length`. The part given to an interval is not
cut by intervals taken after it.

### 4. Segments

Segments are generated from the breakpoints as in the reads style.

## How Segmentation Works (catalog style)

The instances stand for elements whose copies are known beforehand, for example from a catalog of
elements mapped to the contigs. The segments of the reads-style run, called base segments here, are
kept as they are: every cut between two of them stays, and no base segment is merged with another.
Instances are cut inside base segments, also where no read breaks at them, so every segment lies in
one base segment.

### 1. Cuts between base segments

The cuts are read from the base segment table. Each one keeps its breakpoint, the row of the
breakpoints file at that coordinate that the reads-style run cut at (`is_segment_break`).

### 2. Instance cuts

The base segment of an instance is the one that holds its middle. An instance that reaches more than
`max_margin` bp past either end of that base segment crosses a cut and is not used. A used instance
gives two breakpoints, one before its first base and one at its last base (types `catalog_start` and
`catalog_end`). An instance end within `max_margin` bp of an end of the base segment is placed on that
end and gives none. Instance cuts are kept at any distance from other cuts, so a segment next to an
instance may be shorter than `min_segment_length`. Instances are expected not to overlap.

### 3. Segments and the segment map

Segments are created between consecutive cuts. `segment_map.txt` gives the base segment of each
segment and its type: `instance` (a used instance), `base` (a whole base segment that is not an
instance) or `flank` (a part of a base segment beside or between instances). `instance_segments.txt`
gives, for each instance, its base segment, whether it was used, and the segment that holds its middle.

## Output Files

All output files are written to the specified output directory. The reads style writes
`read_breakpoints.txt`, `breakpoints.txt`, `breakpoints_support.txt`, `breakpoints_coverage.txt` and
`segments.txt`. The assembly style writes `intervals.txt`, `breakpoints.txt` and `segments.txt`. The catalog style
writes `segment_map.txt`, `instance_segments.txt`, `breakpoints.txt` and `segments.txt`.

### read_breakpoints.txt
Individual breakpoint calls from reads, per library.

**Columns:**
- `lib_id`: Library identifier
- `read_id`: Read identifier
- `contig`: Contig name
- `coord`: Breakpoint coordinate (1-based)
- `type`: Breakpoint type (dangle_left/dangle_right)
- `anchor_length`: Length of anchor alignment
- `anchor_mutations`: Number of mutations in anchor
- `aggregate_breakpoint_id`: Id of the aggregate breakpoint this call was clustered into

### breakpoints.txt
Aggregated breakpoints across all libraries.

**Columns:**
- `breakpoint_id`: Unique breakpoint identifier (b1, b2, ...; c1, c2, ... for instance cuts in the catalog style)
- `contig`: Contig name
- `coord`: Breakpoint coordinate (1-based)
- `type`: Breakpoint type (dangle_left/dangle_right; interval_start/interval_end in the assembly style;
  catalog_start/catalog_end for instance cuts in the catalog style)
- `read_support`: Total read support across all libraries (assembly style: support of the interval)
- `frequency`: Frequency (read_support / total_coverage; 1 in the assembly style)
- `selected`: Whether breakpoint passed selection thresholds (T/F)
- `is_segment_break`: Whether breakpoint was used to define segments (T/F)

### breakpoints_support.txt
Matrix of read support per breakpoint per library.

**Format:**
- Rows: Breakpoints
- Columns: Libraries
- Values: Number of supporting reads

### breakpoints_coverage.txt
Matrix of coverage per breakpoint per library.

**Format:**
- Rows: Breakpoints
- Columns: Libraries
- Values: Number of reads covering the breakpoint position

### intervals.txt
Intervals with enough support (assembly style), coordinates 1-based and inclusive.

**Columns:**
- `interval`: Interval identifier (i1, i2, ...)
- `contig`: Contig name
- `start`, `end`, `length`: Interval coordinates and length
- `support`: Number of alignments in the group
- `libraries`: Number of libraries these alignments come from
- `weight`: Weight that sets the order in which intervals are taken
- `selected`: Whether the interval was given a part of the contig (T/F)
- `start_called`, `end_called`: Whether each end became a breakpoint (T/F)
- `kept_start`, `kept_end`: The part of the contig given to the interval (NA if not selected)

### instance_segments.txt
Instances and the segments that hold them (catalog style).

**Columns:**
- `instance`, `element`: Identifiers from the instances file
- `contig`, `start`, `end`: Instance coordinates
- `base_segment`: Base segment that holds the middle of the instance
- `used`: Whether the instance lies within that base segment and was cut (T/F)
- `segment`: Segment that holds the middle of the instance
- `segment_start`, `segment_end`: Coordinates of that segment

### segment_map.txt
Each segment with the base segment that contains it (catalog style).

**Columns:**
- `segment`: Segment identifier
- `base_segment`: Identifier of the base segment
- `type`: `instance`, `base` or `flank`
- `instance`, `element`: The instance that the segment is, and its element (NA for other types)

### segments.txt
Final genomic segments defined by filtered breakpoints.

**Columns:**
- `segment`: Segment identifier (s1, s2, ...; the prefix is set by `-segment_prefix`)
- `contig`: Contig name
- `start`: Segment start coordinate (1-based, inclusive)
- `end`: Segment end coordinate (1-based, inclusive)
- `length`: Segment length in bp (`end - start + 1`)

## Notes

- Breakpoints marked as `selected=T` passed support/frequency thresholds
- Breakpoints marked as `is_segment_break=T` were actually used to create segments
- Some selected breakpoints may not be segment breaks if they violate `min_segment_length` constraints
- Segments shorter than `min_segment_length` may exist at contig boundaries; these generate a warning

