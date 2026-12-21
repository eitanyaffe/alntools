#ifndef SEG_INTERVALS_H
#define SEG_INTERVALS_H

#include "alignment_store.h"
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <vector>

// a contig interval whose two ends are shared by a group of alignments
struct SegInterval {
    std::string interval_id;
    std::string contig_id;
    // contig coordinates as in the alignments: start is 0-based, end is exclusive
    uint32_t start;
    uint32_t end;
    // alignments of the group
    int support;
    // libraries that contribute at least one of these alignments
    int lib_count;
    // score that sets the order in which intervals are taken
    double weight;
    // whether each end became a new breakpoint
    bool start_called;
    bool end_called;
    // the part of the contig the interval was given, between breakpoints or contig ends
    uint32_t kept_start;
    uint32_t kept_end;
    // false when nothing of the interval was left to give
    bool selected;

    SegInterval() : start(0), end(0), support(0), lib_count(0), weight(0), start_called(false),
                    end_called(false), kept_start(0), kept_end(0), selected(false) {}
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
    int min_segment_length;
    // weight of an interval: its alignments or its libraries, times its length to a power
    bool weight_by_libraries;
    double weight_length_power;

    std::vector<std::string> library_ids;
    std::map<std::string, std::vector<Record>> contig_records;
    std::vector<SegInterval> intervals;

    // counters over all libraries and contigs
    uint64_t n_alignments = 0;
    uint64_t n_short = 0;
    uint64_t n_diverged = 0;
    uint64_t n_query_end = 0;
    uint64_t n_kept = 0;
    uint64_t n_groups = 0;
    uint64_t n_selected = 0;
    uint64_t n_one_end = 0;
    uint64_t n_no_end = 0;
    uint64_t n_dropped = 0;

    void detect_contig(const std::string& contig_id, std::vector<Record>& records);

    // one interval per group of alignments linked through close ends, with enough support
    void group_contig(const std::string& contig_id, std::vector<Record>& records,
                      std::vector<SegInterval>& candidates);

    // take the intervals of a contig by weight and call their ends
    void call_contig(uint32_t contig_length, std::vector<SegInterval>& candidates);

    // where an interval end lands given the breakpoints and intervals taken so far
    uint32_t place_end(uint32_t coord, bool is_start, const std::set<uint32_t>& cuts,
                       const std::map<uint32_t, uint32_t>& taken, bool& called) const;

public:
    SegIntervals(const std::map<std::string, uint32_t>& contig_lengths,
                 int max_margin, int min_support, double max_mutations_percent,
                 int min_interval_length, int min_flank_length, int min_segment_length,
                 bool weight_by_libraries, double weight_length_power);

    // keep the alignments of one library that can support an interval
    void add_library(const std::string& lib_id, const AlignmentStore& store);

    // group the alignments into intervals and decide, by weight, which ends become breakpoints
    void detect();

    const std::vector<SegInterval>& get_intervals() const { return intervals; }
};

#endif // SEG_INTERVALS_H
