#ifndef SEG_INTERVALS_H
#define SEG_INTERVALS_H

#include "alignment_store.h"
#include <cstdint>
#include <map>
#include <string>
#include <vector>

// a contig interval whose two ends are shared by many alignments
struct SegInterval {
    std::string interval_id;
    std::string contig_id;
    // contig coordinates as in the alignments: start is 0-based, end is exclusive
    uint32_t start;
    uint32_t end;
    // alignments with both ends within the margin of the interval ends
    int support;
    // libraries that contribute at least one of these alignments
    int lib_count;
    // score used to select among overlapping intervals
    double weight;
    // intervals that overlap, directly or through others, share a group
    int group;
    // the one interval kept in its group
    bool selected;

    SegInterval() : start(0), end(0), support(0), lib_count(0), weight(0), group(0), selected(false) {}
};

// finds intervals from alignments of contigs (the reads of each library) to the contigs
class SegIntervals {
private:
    // alignment kept for interval detection
    struct Record {
        uint32_t start;
        uint32_t end;
        uint16_t lib;
    };

    // alignments that share both ends
    struct Pair {
        uint32_t start;
        uint32_t end;
        uint32_t count;
    };

    const std::map<std::string, uint32_t>& contig_lengths;

    // parameters
    int max_margin;
    int min_support;
    double max_mutations_percent;
    int min_interval_length;
    int min_flank_length;
    // weight of an interval: its alignments or its libraries, times its length to a power
    bool weight_by_libraries;
    double weight_length_power;
    // among overlapping intervals keep one per group, or every one that overlaps no better one
    bool select_greedy;

    std::vector<std::string> library_ids;
    std::map<std::string, std::vector<Record>> contig_records;
    std::vector<SegInterval> intervals;

    // counters over all libraries
    uint64_t n_alignments = 0;
    uint64_t n_short = 0;
    uint64_t n_diverged = 0;
    uint64_t n_query_end = 0;
    uint64_t n_kept = 0;
    uint64_t n_groups = 0;
    uint64_t n_dropped_apart = 0;

public:
    SegIntervals(const std::map<std::string, uint32_t>& contig_lengths,
                 int max_margin, int min_support, double max_mutations_percent,
                 int min_interval_length, int min_flank_length,
                 bool weight_by_libraries, double weight_length_power, bool select_greedy);

    // keep the alignments of one library that can support an interval
    void add_library(const std::string& lib_id, const AlignmentStore& store);

    // find supported intervals, group the overlapping ones and select one per group
    void detect();

    const std::vector<SegInterval>& get_intervals() const { return intervals; }

private:
    void detect_contig(const std::string& contig_id, std::vector<Record>& records);

    // select among candidates [first, last), which overlap directly or through others
    void select_in_group(std::vector<SegInterval>& candidates, size_t first, size_t last);
};

#endif // SEG_INTERVALS_H
