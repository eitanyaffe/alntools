#pragma once

#include "alignment_store.h"
#include <cstdint>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

struct SegMatrixSegment {
    std::string id;
    std::string contig;
    uint32_t start;
    uint32_t end;
    uint32_t length;
    size_t index;
    uint32_t left_side_start;
    uint32_t left_side_end;
    uint32_t right_side_start;
    uint32_t right_side_end;

    SegMatrixSegment()
        : start(0)
        , end(0)
        , length(0)
        , index(0)
        , left_side_start(0)
        , left_side_end(0)
        , right_side_start(0)
        , right_side_end(0)
    {
    }
};

struct ReadInterval {
    std::string segment_id;
    std::string contig;
    uint32_t contig_start;
    uint32_t contig_end;
    uint32_t read_start_est;
    uint32_t read_end_est;
    bool is_reverse;
    bool covers_left_side;
    bool covers_right_side;
    bool is_short_segment;
    double left_mutation_percent;
    double right_mutation_percent;
    size_t segment_index;
    size_t aln_ordinal;
    const Alignment* aln;

    ReadInterval()
        : contig_start(0)
        , contig_end(0)
        , read_start_est(0)
        , read_end_est(0)
        , is_reverse(false)
        , covers_left_side(false)
        , covers_right_side(false)
        , is_short_segment(false)
        , left_mutation_percent(0.0)
        , right_mutation_percent(0.0)
        , segment_index(0)
        , aln_ordinal(0)
        , aln(nullptr)
    {
    }
};

class SegPath {
private:
    std::vector<SegMatrixSegment> segments;
    std::unordered_map<std::string, size_t> segment_index_map;
    std::map<std::string, std::vector<size_t>> contig_to_segments;
    AlignmentStore& store;

    double max_mutation_percent;
    uint32_t max_margin;
    int min_indel_length;
    uint32_t side_length;
    uint32_t side_margin;
    uint32_t min_segment_length;
    int max_side_indel_bp;

    std::vector<const Alignment*> get_sorted_alignments_for_read(uint32_t read_index);
    std::vector<const Alignment*> get_parsimony_read_alignments(const std::vector<const Alignment*>& alignments);
    std::vector<const Alignment*> filter_candidates_by_quality(const std::vector<const Alignment*>& alignments);
    const Alignment* find_top_alignment(const std::vector<const Alignment*>& candidates,
                                        const std::map<uint32_t, uint32_t>& contig_to_read_length);
    bool has_excessive_overlap(const Alignment* aln, const std::vector<const Alignment*>& selected);
    bool is_better_alignment(const Alignment* a, const Alignment* b);

public:
    explicit SegPath(AlignmentStore& store_ref);

    void set_path_parameters(double max_mutation_percent_param,
                             uint32_t max_margin_param,
                             int min_indel_length_param,
                             uint32_t side_length_param,
                             uint32_t side_margin_param,
                             int max_side_indel_bp_param);

    void load_segments(const std::string& ifn_segments);
    void build_contig_to_segments_map();
    void load_library();

    void build_read_path(uint32_t read_index,
                         std::vector<const Alignment*>& all_alignments,
                         std::vector<const Alignment*>& selected,
                         std::vector<ReadInterval>& intervals);

    uint64_t read_gap(const ReadInterval& a, const ReadInterval& b) const;

    std::vector<ReadInterval> intersect_alignment_with_segments(const Alignment& aln);
    void compute_side_coverage_and_mutations(ReadInterval& interval, const Alignment& aln);
    int compute_indel_bp_in_region(const Alignment& aln, uint32_t region_start, uint32_t region_end) const;
    double compute_mutation_percent(const Alignment& aln, uint32_t contig_start, uint32_t contig_end);

    bool is_pointing_out(const ReadInterval& interval) const;
    bool is_pointing_in(const ReadInterval& interval) const;

    const std::vector<SegMatrixSegment>& get_segments() const { return segments; }
    const std::unordered_map<std::string, size_t>& get_segment_index_map() const { return segment_index_map; }
    const SegMatrixSegment* find_segment(const std::string& id) const;
    AlignmentStore& get_store() const { return store; }
    uint32_t get_min_segment_length() const { return min_segment_length; }
    double get_max_mutation_percent() const { return max_mutation_percent; }
    uint32_t get_max_margin() const { return max_margin; }
};