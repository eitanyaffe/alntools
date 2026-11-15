# seg_junctions

Reports per-read junctions between flank segment sides and what lies between them (nothing, a middle
segment, a large insertion, or deletion of a middle segment). Uses the same read-path selection as
`seg_matrix`.

## Syntax

```bash
alntools seg_junctions -ifn_aln <input.aln> \
                       -ifn_segments <segment_table> \
                       -ifn_flanks <flank_table> \
                       -ifn_middles <middle_table> \
                       -odir <output_dir> \
                       [options...]
```

## How junctions are found

Alignments are selected per read as in `seg_matrix` and laid out as an ordered path of segment
intervals. From every interval that leaves a flank side (the side window is covered at the required
identity), the next interval that either enters a flank side or lies on a middle segment is taken;
intervals in between (short segments, alignment spill-over across a junction) are passed over, as
long as the read gap stays within `-max_adjacency_distance`. A middle interval no longer than
`-end_margin` counts as spill-over. A flank entry gives `between=none`, or `insertion` when the two
flanks share one alignment that carries an insertion at their boundary. A middle followed by a flank
entry gives `between=middle`, or `deletion` when all three share one alignment in which the middle
is deleted. Rows are written in read order: `src` is the flank earlier in the read.

## Mandatory parameters

* `-ifn_aln`: Input ALN file
* `-ifn_segments`: Segment table (`segment`, `contig`, `start`, `end`; 1-based inclusive)
* `-ifn_flanks`: Flank sides (`segment`, `side` with `left` or `right`)
* `-ifn_middles`: Middle segments (`segment`, `group`, `strand` with `+` or `-`)
* `-odir`: Output directory

## Optional parameters

Same as `seg_matrix` where names match: `-max_mutation_percent`, `-max_adjacency_distance`,
`-max_margin`, `-min_indel_length`, `-side_length`, `-side_margin`, `-max_side_indel_bp`.

Additional:

* `-end_margin` (default 100): tolerance for calling a middle segment fully traversed
* `-junction_margin` (default 10): tolerance for insertion/deletion placement at junctions
* `-min_event_length` (default 100): minimum insertion length to report

## Outputs

### junctions.txt

One row per junction.

| Column | Description |
|--------|-------------|
| `read_id`, `read_length` | read and its length |
| `seg_src`, `side_src`, `strand_src` | flank earlier in the read, its side facing the junction, strand of its alignment |
| `seg_tgt`, `side_tgt`, `strand_tgt` | same for the flank later in the read |
| `between` | `none`, `middle`, `insertion` or `deletion` |
| `structure` | `single` (one alignment) or `split` |
| `middle`, `group` | middle segment and its group (`middle`, `deletion`) |
| `group_side_src` | side of the group, in group orientation, that faces `src` (`middle`, `deletion`) |
| `event_length` | insertion or deletion length |
| `insert_id` | record id in `insertions.fasta` (`insertion`) |
| `middle_complete` | `T` if the middle is covered to within `-end_margin` of both ends (`middle`) |
| `middle_mutation_percent`, `middle_indel_bp` | mutation density and indel bases over the middle interval (`middle`) |
| `gap_src`, `gap_tgt` | read gap between `src` and the next junction interval, and between the middle and `tgt` |
| `n_aln_used`, `n_aln_selected`, `n_aln_total` | alignments carrying the junction, selected for the read, and all alignments of the read |
| `read_unaligned_bp` | read bases outside the alignments carrying the junction |

### insertions.fasta

One record per insertion junction (`insert_id` header, inserted sequence in contig-forward
orientation).