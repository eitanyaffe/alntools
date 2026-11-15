#pragma once

#include "SegPath.h"
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct MiddleInfo {
    std::string group;
    std::string strand;
};

struct JunctionRow {
    std::string read_id;
    uint32_t read_length;
    std::string seg_src;
    std::string side_src;
    std::string strand_src;
    std::string seg_tgt;
    std::string side_tgt;
    std::string strand_tgt;
    std::string between;
    std::string structure;
    std::string middle;
    std::string group;
    std::string group_side_src;
    uint32_t event_length;
    std::string insert_id;
    std::string middle_complete;
    std::string middle_mutation_percent;
    std::string middle_indel_bp;
    uint64_t gap_src;
    uint64_t gap_tgt;
    uint32_t n_aln_used;
    uint32_t n_aln_selected;
    uint32_t n_aln_total;
    uint32_t read_unaligned_bp;
};

class SegJunctions {
private:
    SegPath path;
    AlignmentStore& store;

    uint32_t max_adjacency_distance;
    int end_margin;
    int junction_margin;
    int min_event_length;

    std::unordered_set<std::string> flank_keys;
    std::unordered_map<std::string, MiddleInfo> middle_map;

    std::vector<JunctionRow> rows;
    std::vector<std::pair<std::string, std::string>> insertion_sequences;
    std::map<std::string, uint32_t> count_by_type;

    void load_flanks(const std::string& ifn_flanks);
    void load_middles(const std::string& ifn_middles);
    void validate_tables() const;

    bool is_middle(const std::string& segment_id) const;
    bool is_junction_middle(const ReadInterval& interval) const;
    bool in_flank_set(const std::string& seg, const std::string& side) const;

    static std::string exit_side(const ReadInterval& interval);
    static std::string entry_side(const ReadInterval& interval);
    static std::string alignment_strand(bool is_reverse);

    double exit_mutation_percent(const ReadInterval& interval) const;
    double entry_mutation_percent(const ReadInterval& interval) const;

    bool is_flank_exit(const ReadInterval& interval) const;
    bool is_flank_entry(const ReadInterval& interval) const;

    size_t next_junction_interval(const std::vector<ReadInterval>& intervals, size_t i) const;

    bool find_junction_insertion(const Alignment& aln,
                                 bool forward_coords,
                                 const ReadInterval& src,
                                 const ReadInterval& tgt,
                                 int& out_length,
                                 std::string& out_seq) const;

    bool find_middle_deletion(const Alignment& aln,
                              const std::string& middle_seg_id,
                              int& out_length) const;

    std::string compute_group_side_src(const ReadInterval& middle_interval) const;

    uint32_t count_distinct_aln_ordinals(const std::vector<const ReadInterval*>& ivals) const;
    uint32_t compute_read_unaligned_bp(uint32_t read_length,
                                       const std::vector<const Alignment*>& selected,
                                       const std::unordered_set<size_t>& used_ordinals) const;

    void process_read(uint32_t read_index);
    void emit_row(const JunctionRow& row);

    void write_junctions(const std::string& odir) const;
    void write_insertions_fasta(const std::string& odir) const;
    void print_summary() const;

public:
    explicit SegJunctions(AlignmentStore& store_ref);

    void compute(const std::string& ifn_segments,
                 const std::string& ifn_flanks,
                 const std::string& ifn_middles,
                 const std::string& odir,
                 double max_mutation_percent,
                 uint32_t max_adjacency_distance,
                 uint32_t max_margin,
                 int min_indel_length,
                 uint32_t side_length,
                 uint32_t side_margin,
                 int max_side_indel_bp,
                 int end_margin,
                 int junction_margin,
                 int min_event_length);
};