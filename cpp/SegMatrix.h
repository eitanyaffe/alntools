#pragma once

#include "SegPath.h"
#include "alignment_store.h"
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class SegMatrix {
private:
    SegPath path;
    AlignmentStore& store;

    uint32_t max_adjacency_distance;
    bool output_read_details_flag;

    std::map<std::tuple<std::string, std::string, std::string, std::string>, uint32_t> adjacency_matrix;
    std::map<std::tuple<std::string, std::string, std::string, std::string>, uint32_t> reach_matrix;

    struct ReadAssociation {
        std::string seg_src;
        std::string side_src;
        std::string seg_tgt;
        std::string side_tgt;
        std::string read_id;
        std::string aln_src_contig;
        uint32_t aln_src_read_start;
        uint32_t aln_src_read_end;
        uint32_t aln_src_contig_start;
        uint32_t aln_src_contig_end;
        bool aln_src_is_reverse;
        std::string aln_tgt_contig;
        uint32_t aln_tgt_read_start;
        uint32_t aln_tgt_read_end;
        uint32_t aln_tgt_contig_start;
        uint32_t aln_tgt_contig_end;
        bool aln_tgt_is_reverse;
    };

    std::vector<ReadAssociation> adjacency_reads;
    std::vector<ReadAssociation> reach_reads;

    struct SegmentStats {
        uint64_t total_read_count_left;
        uint64_t total_read_count_right;
        uint64_t associated_read_count_left;
        uint64_t associated_read_count_right;
        std::unordered_set<std::string> associated_segments_left;
        std::unordered_set<std::string> associated_segments_right;

        SegmentStats()
            : total_read_count_left(0)
            , total_read_count_right(0)
            , associated_read_count_left(0)
            , associated_read_count_right(0)
        {
        }
    };
    std::map<std::string, SegmentStats> segment_stats;

    struct SegmentReadContribution {
        bool total_left;
        bool total_right;
        bool associated_left;
        bool associated_right;

        SegmentReadContribution()
            : total_left(false)
            , total_right(false)
            , associated_left(false)
            , associated_right(false)
        {
        }
    };

    std::unordered_map<std::string, std::string> segment_to_cluster;
    std::unordered_map<std::string, std::string> segment_to_strand;
    bool has_clusters;

    std::map<std::tuple<std::string, std::string, std::string, std::string>, std::unordered_set<std::string>> cluster_adjacency_reads;
    std::map<std::tuple<std::string, std::string, std::string, std::string>, std::unordered_set<std::string>> cluster_reach_reads;

    struct ClusterStats {
        std::unordered_set<std::string> total_reads_left;
        std::unordered_set<std::string> total_reads_right;
        std::unordered_set<std::string> associated_reads_left;
        std::unordered_set<std::string> associated_reads_right;
        std::unordered_set<std::string> associated_clusters_left;
        std::unordered_set<std::string> associated_clusters_right;
    };
    std::map<std::string, ClusterStats> cluster_stats;

    uint32_t debug_read_count;

    void load_cluster_mapping(const std::string& ifn_clusters);
    void process_read(uint32_t read_index);
    std::vector<const Alignment*> filter_overlapping_alignments(const std::vector<const Alignment*>& alignments, bool debug_mode);

    void process_interval_sequence(const std::vector<ReadInterval>& intervals, bool debug_mode, const std::string& read_id);
    void create_association(const ReadInterval& exit_interval,
                            const ReadInterval& entry_interval,
                            bool debug_mode,
                            std::unordered_map<std::string, SegmentReadContribution>& read_contrib,
                            const std::string& read_id);
    void track_cluster_association(const std::string& seg_src, const std::string& seg_tgt,
                                   const std::string& side_src, const std::string& side_tgt,
                                   bool is_adjacent, const std::string& read_id);
    void track_cluster_read_contribution(const std::string& seg_id,
                                         const SegmentReadContribution& contrib,
                                         const std::string& read_id);
    bool process_interval_side(const ReadInterval& interval,
                               const std::string& direction,
                               bool debug_mode,
                               std::unordered_map<std::string, SegmentReadContribution>& read_contrib,
                               std::string& side_out,
                               double& mutation_percent_out);
    bool should_skip_mutation_threshold(double mutation_percent, const ReadInterval& interval,
                                        const std::string& direction, bool debug_mode) const;
    bool is_within_adjacency_distance(const ReadInterval& interval1, const ReadInterval& interval2) const;
    bool read_covers_seam(const std::vector<const Alignment*>& alignments) const;
    std::tuple<std::string, std::string, std::string, std::string>
        canonize_key(const std::string& seg_src, const std::string& seg_tgt,
                     const std::string& side_src, const std::string& side_tgt) const;

    void print_read_debug_info(uint32_t read_index, const std::string& read_id,
                               const std::vector<const Alignment*>& alignments_before,
                               const std::vector<const Alignment*>& alignments_after,
                               const std::vector<ReadInterval>& intervals) const;
    void print_read_header(uint32_t read_index, const std::string& read_id) const;
    void print_interval(const ReadInterval& interval, size_t idx) const;
    void print_interval_sequence(const std::vector<ReadInterval>& intervals) const;
    void print_exit_detected(const ReadInterval& interval, double mutation_percent) const;
    void print_entry_detected(const ReadInterval& interval, double mutation_percent) const;
    void print_association(const ReadInterval& exit_interval, const ReadInterval& entry_interval, bool is_adjacent) const;
    void print_short_segment_skipped(const ReadInterval& interval) const;

    void write_matrices(const std::string& odir);
    void write_segment_summary(const std::string& odir);
    void write_matrix(const std::map<std::tuple<std::string, std::string, std::string, std::string>, uint32_t>& matrix,
                      const std::string& filename,
                      const std::string& matrix_name) const;
    void write_read_details(const std::string& odir);

    void compute_cluster_matrices();
    void write_cluster_matrices(const std::string& odir);
    void write_cluster_summary(const std::string& odir);

public:
    SegMatrix(AlignmentStore& store_ref);

    void compute(const std::string& ifn_segments,
                 const std::string& odir,
                 double max_mutation_percent,
                 uint32_t max_adjacency_distance,
                 uint32_t max_margin,
                 int min_indel_length,
                 uint32_t side_length,
                 uint32_t side_margin,
                 bool output_read_details,
                 int max_side_indel_bp,
                 const std::string& ifn_segment_clusters = "");
};