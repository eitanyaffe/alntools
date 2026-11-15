#include "SegMatrix.h"
#include "utils.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

using namespace std;

////////////////////////////////////////////////////////////////////////////////////////////////////
// constructor
////////////////////////////////////////////////////////////////////////////////////////////////////

SegMatrix::SegMatrix(AlignmentStore& store_ref)
    : path(store_ref)
    , store(store_ref)
    , has_clusters(false)
    , debug_read_count(0)
{
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// I/O functions
////////////////////////////////////////////////////////////////////////////////////////////////////

void SegMatrix::load_cluster_mapping(const string& ifn_clusters)
{
    if (ifn_clusters.empty()) {
        has_clusters = false;
        return;
    }
    
    ifstream file(ifn_clusters);
    massert(file.is_open(), "could not open file %s", ifn_clusters.c_str());
    
    string line;
    int seg_ind = -1, cluster_ind = -1, strand_ind = -1;
    
    segment_to_cluster.clear();
    segment_to_strand.clear();
    
    // parse header
    if (getline(file, line)) {
        istringstream header_iss(line);
        string header;
        int col_index = 0;
        while (getline(header_iss, header, '\t')) {
            if (header == "segment") seg_ind = col_index;
            else if (header == "csegment") cluster_ind = col_index;
            else if (header == "strand") strand_ind = col_index;
            col_index++;
        }
        
        massert(seg_ind >= 0, "column 'segment' not found in %s", ifn_clusters.c_str());
        massert(cluster_ind >= 0, "column 'csegment' not found in %s", ifn_clusters.c_str());
        massert(strand_ind >= 0, "column 'strand' not found in %s", ifn_clusters.c_str());
    }
    
    // parse data rows
    while (getline(file, line)) {
        if (line.empty()) continue;
        
        istringstream iss(line);
        vector<string> fields;
        string field;
        while (getline(iss, field, '\t')) {
            fields.push_back(field);
        }
        
        if (fields.size() == 0) continue;
        
        string seg_id = fields[seg_ind];
        string cluster_id = fields[cluster_ind];
        string strand = fields[strand_ind];
        
        segment_to_cluster[seg_id] = cluster_id;
        segment_to_strand[seg_id] = strand;
    }
    
    has_clusters = true;
    cout << "loaded cluster mapping for " << segment_to_cluster.size() << " segments" << endl;
}

void SegMatrix::write_matrix(const map<tuple<string, string, string, string>, uint32_t>& matrix,
                              const string& filename,
                              const string& matrix_name) const
{
    ofstream out(filename);
    massert(out.is_open(), "could not open file %s", filename.c_str());
    
    out << "seg_src\tseg_tgt\tside_src\tside_tgt\tcontig_src\tstart_src\tend_src\tcontig_tgt\tstart_tgt\tend_tgt\ttotal_read_count\tassociated_read_count\tcount" << endl;
    
    for (const auto& entry : matrix) {
        const auto& key = entry.first;
        uint32_t count = entry.second;
        const string& seg_src = get<0>(key);
        const string& seg_tgt = get<1>(key);
        const string& side_src = get<2>(key);
        const string& side_tgt = get<3>(key);
        const auto& segment_index_map = path.get_segment_index_map();
        const auto& segments = path.get_segments();
        auto idx_src_it = segment_index_map.find(seg_src);
        auto idx_tgt_it = segment_index_map.find(seg_tgt);
        massert(idx_src_it != segment_index_map.end(), "segment %s not found", seg_src.c_str());
        massert(idx_tgt_it != segment_index_map.end(), "segment %s not found", seg_tgt.c_str());
        const SegMatrixSegment& seg_info_src = segments[idx_src_it->second];
        const SegMatrixSegment& seg_info_tgt = segments[idx_tgt_it->second];
        
        uint64_t total_src = 0;
        uint64_t assoc_src = 0;
        auto stats_src_it = segment_stats.find(seg_src);
        if (stats_src_it != segment_stats.end()) {
            const SegmentStats& stats = stats_src_it->second;
            total_src = (side_src == "left") ? stats.total_read_count_left : stats.total_read_count_right;
            assoc_src = (side_src == "left") ? stats.associated_read_count_left : stats.associated_read_count_right;
        }
        out << seg_src << "\t" << seg_tgt << "\t"
            << side_src << "\t" << side_tgt << "\t"
            << seg_info_src.contig << "\t" << seg_info_src.start << "\t" << seg_info_src.end << "\t"
            << seg_info_tgt.contig << "\t" << seg_info_tgt.start << "\t" << seg_info_tgt.end << "\t"
            << total_src << "\t" << assoc_src << "\t"
            << count << endl;
        
        if (seg_src != seg_tgt) {
            uint64_t total_tgt = 0;
            uint64_t assoc_tgt = 0;
            auto stats_tgt_it = segment_stats.find(seg_tgt);
            if (stats_tgt_it != segment_stats.end()) {
                const SegmentStats& stats = stats_tgt_it->second;
                total_tgt = (side_tgt == "left") ? stats.total_read_count_left : stats.total_read_count_right;
                assoc_tgt = (side_tgt == "left") ? stats.associated_read_count_left : stats.associated_read_count_right;
            }
            out << seg_tgt << "\t" << seg_src << "\t"
                << side_tgt << "\t" << side_src << "\t"
                << seg_info_tgt.contig << "\t" << seg_info_tgt.start << "\t" << seg_info_tgt.end << "\t"
                << seg_info_src.contig << "\t" << seg_info_src.start << "\t" << seg_info_src.end << "\t"
                << total_tgt << "\t" << assoc_tgt << "\t"
                << count << endl;
        }
    }
    
    out.close();
    cout << "wrote " << matrix_name << ": " << filename << " (" 
         << matrix.size() << " entries)" << endl;
}

void SegMatrix::write_matrices(const string& odir)
{
    write_matrix(adjacency_matrix, odir + "/adjacency_matrix.txt", "adjacency matrix");
    write_matrix(reach_matrix, odir + "/reach_matrix.txt", "reach matrix");
}

void SegMatrix::write_segment_summary(const string& odir)
{
    string summary_file = odir + "/segment_summary.txt";
    
    ofstream out(summary_file);
    massert(out.is_open(), "could not open file %s", summary_file.c_str());
    
    out << "segment\tcontig\tstart\tend\tlength\tis_short\ttotal_read_count_left\ttotal_read_count_right\tassociated_read_count_left\tassociated_read_count_right\tassociated_segment_count_left\tassociated_segment_count_right" << endl;
    
  const vector<SegMatrixSegment>& segments = path.get_segments();
    // iterate through all segments to ensure we output all of them
    for (const auto& seg : segments) {
        const string& seg_id = seg.id;
        auto stats_it = segment_stats.find(seg_id);
        
        uint64_t total_left = 0;
        uint64_t total_right = 0;
        uint64_t assoc_left = 0;
        uint64_t assoc_right = 0;
        uint64_t assoc_seg_left = 0;
        uint64_t assoc_seg_right = 0;
        
        if (stats_it != segment_stats.end()) {
            const SegmentStats& stats = stats_it->second;
            total_left = stats.total_read_count_left;
            total_right = stats.total_read_count_right;
            assoc_left = stats.associated_read_count_left;
            assoc_right = stats.associated_read_count_right;
            assoc_seg_left = stats.associated_segments_left.size();
            assoc_seg_right = stats.associated_segments_right.size();
        }
        
        bool is_short = (seg.length < path.get_min_segment_length());
        
        out << seg_id << "\t" << seg.contig << "\t" << seg.start << "\t" << seg.end 
            << "\t" << seg.length << "\t" << (is_short ? "T" : "F")
            << "\t" << total_left << "\t" << total_right
            << "\t" << assoc_left << "\t" << assoc_right
            << "\t" << assoc_seg_left << "\t" << assoc_seg_right
            << endl;
    }
    
    out.close();
    cout << "wrote segment summary: " << summary_file << " (" 
         << segments.size() << " segments)" << endl;
}

void SegMatrix::write_read_details(const string& odir)
{
    string adjacency_file = odir + "/read_associations_adjacency.txt";
    ofstream out_adj(adjacency_file);
    massert(out_adj.is_open(), "could not open file %s", adjacency_file.c_str());
    
    out_adj << "seg_src\tside_src\tseg_tgt\tside_tgt\tread_id\t"
            << "aln_src_contig\taln_src_read_start\taln_src_read_end\taln_src_contig_start\taln_src_contig_end\taln_src_is_reverse\t"
            << "aln_tgt_contig\taln_tgt_read_start\taln_tgt_read_end\taln_tgt_contig_start\taln_tgt_contig_end\taln_tgt_is_reverse" << endl;
    for (const auto& entry : adjacency_reads) {
        out_adj << entry.seg_src << "\t" << entry.side_src << "\t"
                << entry.seg_tgt << "\t" << entry.side_tgt << "\t"
                << entry.read_id << "\t"
                << entry.aln_src_contig << "\t"
                << (entry.aln_src_read_start + 1) << "\t" << entry.aln_src_read_end << "\t"
                << (entry.aln_src_contig_start + 1) << "\t" << entry.aln_src_contig_end << "\t"
                << (entry.aln_src_is_reverse ? "-" : "+") << "\t"
                << entry.aln_tgt_contig << "\t"
                << (entry.aln_tgt_read_start + 1) << "\t" << entry.aln_tgt_read_end << "\t"
                << (entry.aln_tgt_contig_start + 1) << "\t" << entry.aln_tgt_contig_end << "\t"
                << (entry.aln_tgt_is_reverse ? "-" : "+") << endl;
    }
    out_adj.close();
    cout << "wrote adjacency read details: " << adjacency_file << " (" 
         << adjacency_reads.size() << " entries)" << endl;
    
    string reach_file = odir + "/read_associations_reach.txt";
    ofstream out_reach(reach_file);
    massert(out_reach.is_open(), "could not open file %s", reach_file.c_str());
    
    out_reach << "seg_src\tside_src\tseg_tgt\tside_tgt\tread_id\t"
              << "aln_src_contig\taln_src_read_start\taln_src_read_end\taln_src_contig_start\taln_src_contig_end\taln_src_is_reverse\t"
              << "aln_tgt_contig\taln_tgt_read_start\taln_tgt_read_end\taln_tgt_contig_start\taln_tgt_contig_end\taln_tgt_is_reverse" << endl;
    for (const auto& entry : reach_reads) {
        out_reach << entry.seg_src << "\t" << entry.side_src << "\t"
                  << entry.seg_tgt << "\t" << entry.side_tgt << "\t"
                  << entry.read_id << "\t"
                  << entry.aln_src_contig << "\t"
                  << (entry.aln_src_read_start + 1) << "\t" << entry.aln_src_read_end << "\t"
                  << (entry.aln_src_contig_start + 1) << "\t" << entry.aln_src_contig_end << "\t"
                  << (entry.aln_src_is_reverse ? "-" : "+") << "\t"
                  << entry.aln_tgt_contig << "\t"
                  << (entry.aln_tgt_read_start + 1) << "\t" << entry.aln_tgt_read_end << "\t"
                  << (entry.aln_tgt_contig_start + 1) << "\t" << entry.aln_tgt_contig_end << "\t"
                  << (entry.aln_tgt_is_reverse ? "-" : "+") << endl;
    }
    out_reach.close();
    cout << "wrote reach read details: " << reach_file << " (" 
         << reach_reads.size() << " entries)" << endl;
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// main functions called by process_read
////////////////////////////////////////////////////////////////////////////////////////////////////

vector<const Alignment*> SegMatrix::filter_overlapping_alignments(const vector<const Alignment*>& alignments, bool debug_mode)
{
    if (alignments.empty()) {
        return alignments;
    }
    
    vector<const Alignment*> filtered;
    filtered.push_back(alignments[0]);
    
    for (size_t i = 1; i < alignments.size(); ++i) {
        const Alignment* prev = filtered.back();
        const Alignment* curr = alignments[i];
        
        // calculate overlap in read coordinates
        uint32_t overlap_start = max(prev->read_start, curr->read_start);
        uint32_t overlap_end = min(prev->read_end, curr->read_end);
        
        if (overlap_end > overlap_start) {
            uint32_t overlap = overlap_end - overlap_start;
            if (overlap > path.get_max_margin()) {
                if (debug_mode) {
                    cout << "  alignment[" << i << "] was filtered because overlap=" << overlap 
                         << " > max_margin=" << path.get_max_margin() << endl;
                }
                continue; // skip this alignment
            }
        }
        
        filtered.push_back(curr);
    }
    
    return filtered;
}

bool SegMatrix::is_within_adjacency_distance(const ReadInterval& interval1, const ReadInterval& interval2) const
{
    return path.read_gap(interval1, interval2) <= static_cast<uint64_t>(max_adjacency_distance);
}

void SegMatrix::print_read_debug_info(uint32_t read_index, const string& read_id,
                                      const vector<const Alignment*>& alignments_before,
                                      const vector<const Alignment*>& alignments_after,
                                      const vector<ReadInterval>& intervals) const
{
    cout << "================================================================================" << endl;
    cout << "read[" << read_index << "] " << read_id << ": " << alignments_before.size() << " alignments before filtering" << endl;
    cout << "================================================================================" << endl;
    for (size_t i = 0; i < alignments_before.size(); ++i) {
        const Alignment* aln = alignments_before[i];
        string contig_id = store.get_contig_id(aln->contig_index);
        cout << "  aln[" << i << "]: contig=" << contig_id 
             << ", read_coords=[" << aln->read_start << "-" << aln->read_end << ")"
             << ", contig_coords=[" << aln->contig_start << "-" << aln->contig_end << ")"
             << ", reverse=" << (aln->is_reverse ? "T" : "F") << endl;
    }
    
    cout << "read[" << read_index << "] " << read_id << ": " << alignments_after.size() << " alignments after filtering" << endl;
    for (size_t i = 0; i < alignments_after.size(); ++i) {
        const Alignment* aln = alignments_after[i];
        string contig_id = store.get_contig_id(aln->contig_index);
        cout << "  aln[" << i << "]: contig=" << contig_id 
             << ", read_coords=[" << aln->read_start << "-" << aln->read_end << ")"
             << ", contig_coords=[" << aln->contig_start << "-" << aln->contig_end << ")"
             << ", reverse=" << (aln->is_reverse ? "T" : "F") << endl;
    }
    
    print_interval_sequence(intervals);
}

void SegMatrix::print_read_header(uint32_t read_index, const string& read_id) const
{
    cout << "\n=== DEBUG READ #" << (debug_read_count + 1) << " ===" << endl;
    cout << "read_index: " << read_index << ", read_id: " << read_id << endl;
}

void SegMatrix::print_interval(const ReadInterval& interval, size_t idx) const
{
    // get segment info for debug output
    const vector<SegMatrixSegment>& segments = path.get_segments();
    massert(interval.segment_index < segments.size(),
           "interval[%zu] has invalid segment_index %zu (segments.size()=%zu) for segment_id=%s",
           idx, interval.segment_index, segments.size(), interval.segment_id.c_str());
    
    const SegMatrixSegment& seg = segments[interval.segment_index];
    
    uint32_t interval_length = interval.contig_end - interval.contig_start;
    cout << "  interval[" << idx << "]: segment=" << interval.segment_id
         << " contig=" << interval.contig
         << " seg_coords=[" << (seg.start - 1) << "-" << seg.end << "]"
         << " seg_len=" << seg.length
         << ", interval_contig=[" << interval.contig_start << "-" << interval.contig_end << ")"
         << " interval_len=" << interval_length
         << ", read_est=[" << interval.read_start_est << "-" << interval.read_end_est << ")"
         << ", reverse=" << (interval.is_reverse ? "T" : "F")
         << ", left=" << (interval.covers_left_side ? "T" : "F")
         << ", right=" << (interval.covers_right_side ? "T" : "F")
         << ", left_mut%=" << interval.left_mutation_percent
         << ", right_mut%=" << interval.right_mutation_percent
         << ", short=" << (interval.is_short_segment ? "T" : "F") << endl;
}

void SegMatrix::print_interval_sequence(const vector<ReadInterval>& intervals) const
{
    cout << "intervals (" << intervals.size() << " total):" << endl;
    for (size_t i = 0; i < intervals.size(); ++i) {
        print_interval(intervals[i], i);
    }
}

void SegMatrix::print_short_segment_skipped(const ReadInterval& interval) const
{
    cout << "  -> skipped short segment: " << interval.segment_id << endl;
}


void SegMatrix::print_exit_detected(const ReadInterval& interval, double mutation_percent) const
{
    string side = interval.is_reverse ? "left" : "right";
    cout << "  -> EXIT detected: leaving segment " << interval.segment_id 
         << " on " << side << " side (mutation%=" << mutation_percent << ")" << endl;
}

void SegMatrix::print_entry_detected(const ReadInterval& interval, double mutation_percent) const
{
    string side = interval.is_reverse ? "right" : "left";
    cout << "  -> ENTRY detected: entering segment " << interval.segment_id 
         << " on " << side << " side (mutation%=" << mutation_percent << ")" << endl;
}

void SegMatrix::print_association(const ReadInterval& exit_interval, const ReadInterval& entry_interval, 
                                  bool is_adjacent) const
{
    string exit_side = exit_interval.is_reverse ? "left" : "right";
    string entry_side = entry_interval.is_reverse ? "right" : "left";
    cout << "  -> ASSOCIATION: " << exit_interval.segment_id << "(" << exit_side << ") -> " 
         << entry_interval.segment_id << "(" << entry_side << ")";
    if (is_adjacent) {
        cout << " [ADJACENT]";
    }
    cout << endl;
}

bool SegMatrix::should_skip_mutation_threshold(double mutation_percent, const ReadInterval& interval,
                                                const string& direction, bool debug_mode) const
{
    if (mutation_percent > path.get_max_mutation_percent()) {
        if (debug_mode) {
            string side;
            string preposition;
            if (direction == "exit") {
                side = interval.is_reverse ? "left" : "right";
                preposition = "from";
            } else {
                side = interval.is_reverse ? "right" : "left";
                preposition = "to";
            }
            cout << "  -> skipping " << direction << " " << preposition << " " << interval.segment_id 
                 << " (" << side << " side): mutation%=" << mutation_percent 
                 << " > threshold=" << path.get_max_mutation_percent() << endl;
        }
        return true;
    }
    return false;
}

void SegMatrix::create_association(const ReadInterval& exit_interval, const ReadInterval& entry_interval,
                                   bool debug_mode,
                                   std::unordered_map<std::string, SegmentReadContribution>& read_contrib,
                                   const std::string& read_id)
{
    string exit_side = exit_interval.is_reverse ? "left" : "right";
    string entry_side = entry_interval.is_reverse ? "right" : "left";

    SegmentStats& exit_stats = segment_stats[exit_interval.segment_id];
    SegmentStats& entry_stats = segment_stats[entry_interval.segment_id];

    if (exit_side == "left") {
        exit_stats.associated_segments_left.insert(entry_interval.segment_id);
    } else {
        exit_stats.associated_segments_right.insert(entry_interval.segment_id);
    }
    if (entry_side == "left") {
        entry_stats.associated_segments_left.insert(exit_interval.segment_id);
    } else {
        entry_stats.associated_segments_right.insert(exit_interval.segment_id);
    }

    SegmentReadContribution& exit_contrib = read_contrib[exit_interval.segment_id];
    if (exit_side == "left") {
        exit_contrib.associated_left = true;
    } else {
        exit_contrib.associated_right = true;
    }
    SegmentReadContribution& entry_contrib = read_contrib[entry_interval.segment_id];
    if (entry_side == "left") {
        entry_contrib.associated_left = true;
    } else {
        entry_contrib.associated_right = true;
    }

    std::string seg_src = exit_interval.segment_id;
    std::string seg_tgt = entry_interval.segment_id;
    std::string side_src = exit_side;
    std::string side_tgt = entry_side;

    auto key = canonize_key(seg_src, seg_tgt, side_src, side_tgt);

    bool is_adjacent = is_within_adjacency_distance(exit_interval, entry_interval);
    if (debug_mode) {
        print_association(exit_interval, entry_interval, is_adjacent);
    }

    reach_matrix[key]++;
    if (output_read_details_flag) {
        ReadAssociation assoc;
        assoc.seg_src = seg_src;
        assoc.side_src = side_src;
        assoc.seg_tgt = seg_tgt;
        assoc.side_tgt = side_tgt;
        assoc.read_id = read_id;
        assoc.aln_src_contig = exit_interval.contig;
        assoc.aln_src_read_start = exit_interval.read_start_est;
        assoc.aln_src_read_end = exit_interval.read_end_est;
        assoc.aln_src_contig_start = exit_interval.contig_start;
        assoc.aln_src_contig_end = exit_interval.contig_end;
        assoc.aln_src_is_reverse = exit_interval.is_reverse;
        assoc.aln_tgt_contig = entry_interval.contig;
        assoc.aln_tgt_read_start = entry_interval.read_start_est;
        assoc.aln_tgt_read_end = entry_interval.read_end_est;
        assoc.aln_tgt_contig_start = entry_interval.contig_start;
        assoc.aln_tgt_contig_end = entry_interval.contig_end;
        assoc.aln_tgt_is_reverse = entry_interval.is_reverse;
        reach_reads.push_back(assoc);
    }

    if (is_adjacent) {
        adjacency_matrix[key]++;
        if (output_read_details_flag) {
            ReadAssociation assoc;
            assoc.seg_src = seg_src;
            assoc.side_src = side_src;
            assoc.seg_tgt = seg_tgt;
            assoc.side_tgt = side_tgt;
            assoc.read_id = read_id;
            assoc.aln_src_contig = exit_interval.contig;
            assoc.aln_src_read_start = exit_interval.read_start_est;
            assoc.aln_src_read_end = exit_interval.read_end_est;
            assoc.aln_src_contig_start = exit_interval.contig_start;
            assoc.aln_src_contig_end = exit_interval.contig_end;
            assoc.aln_src_is_reverse = exit_interval.is_reverse;
            assoc.aln_tgt_contig = entry_interval.contig;
            assoc.aln_tgt_read_start = entry_interval.read_start_est;
            assoc.aln_tgt_read_end = entry_interval.read_end_est;
            assoc.aln_tgt_contig_start = entry_interval.contig_start;
            assoc.aln_tgt_contig_end = entry_interval.contig_end;
            assoc.aln_tgt_is_reverse = entry_interval.is_reverse;
            adjacency_reads.push_back(assoc);
        }
    }
    
    // track cluster associations if clusters are loaded
    if (has_clusters) {
        track_cluster_association(seg_src, seg_tgt, side_src, side_tgt, is_adjacent, read_id);
    }
}

void SegMatrix::track_cluster_association(const string& seg_src, const string& seg_tgt,
                                          const string& side_src, const string& side_tgt,
                                          bool is_adjacent, const string& read_id)
{
    auto seg_src_cluster_it = segment_to_cluster.find(seg_src);
    auto seg_tgt_cluster_it = segment_to_cluster.find(seg_tgt);
    
    if (seg_src_cluster_it == segment_to_cluster.end()) {
        massert(false, "segment %s not found in cluster mapping", seg_src.c_str());
    }
    if (seg_tgt_cluster_it == segment_to_cluster.end()) {
        massert(false, "segment %s not found in cluster mapping", seg_tgt.c_str());
    }
    
    string cluster_src = seg_src_cluster_it->second;
    string cluster_tgt = seg_tgt_cluster_it->second;
    
    // determine cluster sides based on segment sides and strand
    // if segment strand is "-", then left of segment is right of cluster
    string cluster_side_src = side_src;
    string cluster_side_tgt = side_tgt;
    
    auto seg_src_strand_it = segment_to_strand.find(seg_src);
    auto seg_tgt_strand_it = segment_to_strand.find(seg_tgt);
    
    if (seg_src_strand_it != segment_to_strand.end() && seg_src_strand_it->second == "-") {
        cluster_side_src = (side_src == "left") ? "right" : "left";
    }
    if (seg_tgt_strand_it != segment_to_strand.end() && seg_tgt_strand_it->second == "-") {
        cluster_side_tgt = (side_tgt == "left") ? "right" : "left";
    }
    
    auto cluster_key = canonize_key(cluster_src, cluster_tgt, cluster_side_src, cluster_side_tgt);
    
    // track unique reads for cluster associations
    cluster_reach_reads[cluster_key].insert(read_id);
    if (is_adjacent) {
        cluster_adjacency_reads[cluster_key].insert(read_id);
    }
    
    // track associated clusters in cluster stats
    ClusterStats& cluster_src_stats = cluster_stats[cluster_src];
    ClusterStats& cluster_tgt_stats = cluster_stats[cluster_tgt];
    
    if (cluster_side_src == "left") {
        cluster_src_stats.associated_clusters_left.insert(cluster_tgt);
    } else {
        cluster_src_stats.associated_clusters_right.insert(cluster_tgt);
    }
    if (cluster_side_tgt == "left") {
        cluster_tgt_stats.associated_clusters_left.insert(cluster_src);
    } else {
        cluster_tgt_stats.associated_clusters_right.insert(cluster_src);
    }
}

bool SegMatrix::process_interval_side(const ReadInterval& interval,
                                     const string& direction,
                                     bool debug_mode,
                                     unordered_map<string, SegmentReadContribution>& read_contrib,
                                     string& side_out,
                                     double& mutation_percent_out)
{
    if (direction == "entry") {
        side_out = interval.is_reverse ? "right" : "left";
        mutation_percent_out = interval.is_reverse ?
            interval.right_mutation_percent : interval.left_mutation_percent;
    } else {
        side_out = interval.is_reverse ? "left" : "right";
        mutation_percent_out = interval.is_reverse ?
            interval.left_mutation_percent : interval.right_mutation_percent;
    }
    
    if (should_skip_mutation_threshold(mutation_percent_out, interval, direction, debug_mode)) {
        return false;
    }
    
    if (debug_mode) {
        if (direction == "entry") {
            print_entry_detected(interval, mutation_percent_out);
        } else {
            print_exit_detected(interval, mutation_percent_out);
        }
    }
    
    SegmentReadContribution& contrib = read_contrib[interval.segment_id];
    if (side_out == "left") {
        contrib.total_left = true;
    } else {
        contrib.total_right = true;
    }
    
    return true;
}

void SegMatrix::process_interval_sequence(const vector<ReadInterval>& intervals, bool debug_mode, const string& read_id)
{
    if (intervals.empty()) {
        return;
    }
    
    if (debug_mode) {
        cout << "processing interval sequence..." << endl;
    }
    
    std::unordered_map<std::string, SegmentReadContribution> read_contrib;
    
    // track all "going out" intervals seen so far
    vector<const ReadInterval*> going_out_intervals;
    
    // single loop through intervals
    for (const ReadInterval& interval : intervals) {
        if (interval.is_short_segment) {
            if (debug_mode) {
                print_short_segment_skipped(interval);
            }
            continue;
        }
 
        // handle "going in" intervals first
        if (path.is_pointing_in(interval)) {
            string entry_side;
            double entry_mutation_percent;
            if (process_interval_side(interval, "entry", debug_mode, read_contrib, entry_side, entry_mutation_percent)) {
                if (!interval.is_short_segment) {
                    for (const ReadInterval* exit_interval : going_out_intervals) {
                        if (!exit_interval->is_short_segment) {
                            create_association(*exit_interval, interval, debug_mode, read_contrib, read_id);
                        }
                    }
                }
            }
        }
 
        // handle "going out" intervals after processing entries
        if (path.is_pointing_out(interval) && !interval.is_short_segment) {
            string exit_side;
            double exit_mutation_percent;
            if (process_interval_side(interval, "exit", debug_mode, read_contrib, exit_side, exit_mutation_percent)) {
                going_out_intervals.push_back(&interval);
            }
        }
    }
    
    for (const auto& kv : read_contrib) {
        const string& seg_id = kv.first;
        const SegmentReadContribution& contrib = kv.second;
        SegmentStats& stats = segment_stats[seg_id];
        if (contrib.total_left) {
            stats.total_read_count_left++;
        }
        if (contrib.total_right) {
            stats.total_read_count_right++;
        }
        if (contrib.associated_left) {
            stats.associated_read_count_left++;
        }
        if (contrib.associated_right) {
            stats.associated_read_count_right++;
        }
        
        // track cluster read contributions (unique reads per cluster side)
        if (has_clusters) {
            track_cluster_read_contribution(seg_id, contrib, read_id);
        }
    }
    
    if (debug_mode) {
        cout << "finished processing interval sequence" << endl;
    }
}

void SegMatrix::track_cluster_read_contribution(const string& seg_id, 
                                                 const SegmentReadContribution& contrib,
                                                 const string& read_id)
{
    auto cluster_it = segment_to_cluster.find(seg_id);
    if (cluster_it == segment_to_cluster.end()) {
        return;
    }
    
    const string& cluster_id = cluster_it->second;
    auto strand_it = segment_to_strand.find(seg_id);
    string strand = (strand_it != segment_to_strand.end()) ? strand_it->second : "+";
    
    ClusterStats& stats = cluster_stats[cluster_id];
    
    // determine cluster sides based on segment sides and strand
    if (contrib.total_left) {
        string cluster_side = (strand == "-") ? "right" : "left";
        if (cluster_side == "left") {
            stats.total_reads_left.insert(read_id);
        } else {
            stats.total_reads_right.insert(read_id);
        }
    }
    if (contrib.total_right) {
        string cluster_side = (strand == "-") ? "left" : "right";
        if (cluster_side == "left") {
            stats.total_reads_left.insert(read_id);
        } else {
            stats.total_reads_right.insert(read_id);
        }
    }
    if (contrib.associated_left) {
        string cluster_side = (strand == "-") ? "right" : "left";
        if (cluster_side == "left") {
            stats.associated_reads_left.insert(read_id);
        } else {
            stats.associated_reads_right.insert(read_id);
        }
    }
    if (contrib.associated_right) {
        string cluster_side = (strand == "-") ? "left" : "right";
        if (cluster_side == "left") {
            stats.associated_reads_left.insert(read_id);
        } else {
            stats.associated_reads_right.insert(read_id);
        }
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// process_read
////////////////////////////////////////////////////////////////////////////////////////////////////

void SegMatrix::process_read(uint32_t read_index)
{
    vector<const Alignment*> alignments_before;
    vector<const Alignment*> alignments;
    vector<ReadInterval> all_intervals;
    path.build_read_path(read_index, alignments_before, alignments, all_intervals);

    if (alignments_before.empty()) {
        return;
    }

    string read_id = store.get_read_id(read_index);
    
    // determine debug mode
    string debug_type = "read";  // "off", "few", or "read"
    bool debug_mode = false;
    if (debug_type == "read") {
        debug_mode = (read_id == "m84221_250708_233611_s3/221643819/ccs");
    } else if (debug_type == "few") {
        debug_mode = (debug_read_count < 10) && read_covers_seam(alignments);
    }
    
    // debug: print read info, alignments, and intervals
    if (debug_mode) {
        print_read_debug_info(read_index, read_id, alignments_before, alignments, all_intervals);
    }
    
    // process interval sequence
    process_interval_sequence(all_intervals, debug_mode, read_id);
    
    // increment debug counter only for reads with multiple intervals that we debugged
    if (debug_mode) {
        debug_read_count++;
    }
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// compute (main entry point)
////////////////////////////////////////////////////////////////////////////////////////////////////

void SegMatrix::compute(const string& ifn_segments,
                       const string& odir,
                       double max_mutation_percent_param,
                       uint32_t max_adjacency_distance_param,
                       uint32_t max_margin_param,
                       int min_indel_length_param,
                       uint32_t side_length_param,
                       uint32_t side_margin_param,
                       bool output_read_details,
                       int max_side_indel_bp_param,
                       const string& ifn_segment_clusters)
{
    max_adjacency_distance = max_adjacency_distance_param;
    path.set_path_parameters(max_mutation_percent_param, max_margin_param, min_indel_length_param,
                             side_length_param, side_margin_param, max_side_indel_bp_param);
    massert(side_length_param > 0, "side_length must be positive");
    output_read_details_flag = output_read_details;
    
    segment_stats.clear();
    adjacency_matrix.clear();
    reach_matrix.clear();
    adjacency_reads.clear();
    reach_reads.clear();
    cluster_stats.clear();
    cluster_adjacency_reads.clear();
    cluster_reach_reads.clear();
    debug_read_count = 0;
    
    path.load_segments(ifn_segments);
    load_cluster_mapping(ifn_segment_clusters);

    if (has_clusters) {
        for (const auto& seg : path.get_segments()) {
            if (segment_to_cluster.find(seg.id) == segment_to_cluster.end()) {
                massert(false, "segment %s does not have a cluster", seg.id.c_str());
            }
        }
    }

    path.build_contig_to_segments_map();
    path.load_library();
    
    // initialize local align if needed (hardcoded: clip_mode=all)
    init_local_align_if_needed(store, ClipMode::ALL);
    
    // process all reads
    const vector<Read>& reads = store.get_reads();
    cout << "processing " << reads.size() << " reads..." << endl;
    
    uint32_t processed = 0;
    for (uint32_t i = 0; i < reads.size(); ++i) {
        process_read(i);
        processed++;
        
        if (processed % 100000 == 0) {
            cout << "processed " << processed << "/" << reads.size() << " reads" << endl;
        }
    }
    
    cout << "finished processing reads" << endl;
    cout << "adjacency matrix entries: " << adjacency_matrix.size() << endl;
    cout << "reach matrix entries: " << reach_matrix.size() << endl;
    
    write_matrices(odir);
    write_segment_summary(odir);
    
    if (output_read_details_flag) {
        write_read_details(odir);
    }
    
    if (has_clusters) {
        compute_cluster_matrices();
        write_cluster_matrices(odir);
        write_cluster_summary(odir);
    }
}

bool SegMatrix::read_covers_seam(const vector<const Alignment*>& alignments) const
{
    if (alignments.size() != 2) {
        return false;
    }
 
    size_t contig_index = alignments[0]->contig_index;
    if (alignments[1]->contig_index != contig_index) {
        return false;
    }
 
    const auto& contigs = store.get_contigs();
    massert(contig_index < contigs.size(), "invalid contig_index %zu", contig_index);
    uint32_t contig_length = contigs[contig_index].length;
    if (contig_length <= 100000) {
        return false;
    }
 
    bool has_start_cover = false;
    bool has_end_cover = false;

    for (const Alignment* aln : alignments) {
        if (!has_start_cover && aln->contig_start <= 10) {
            has_start_cover = true;
        }
        if (!has_end_cover && aln->contig_end >= (contig_length - 10)) {
            has_end_cover = true;
        }
    }

    return has_start_cover && has_end_cover;
}

std::tuple<std::string, std::string, std::string, std::string> 
SegMatrix::canonize_key(const std::string& seg_src, const std::string& seg_tgt,
                       const std::string& side_src, const std::string& side_tgt) const
{
    // compare pairs lexicographically
    if (std::make_pair(seg_src, side_src) > std::make_pair(seg_tgt, side_tgt)) {
        return std::make_tuple(seg_tgt, seg_src, side_tgt, side_src);
    }
    return std::make_tuple(seg_src, seg_tgt, side_src, side_tgt);
}

////////////////////////////////////////////////////////////////////////////////////////////////////
// cluster matrix computation
////////////////////////////////////////////////////////////////////////////////////////////////////

void SegMatrix::compute_cluster_matrices()
{
    // cluster matrices are already computed during read processing
    // (cluster_adjacency_reads and cluster_reach_reads track unique reads)
    // this function is a placeholder for any additional computation needed
    cout << "cluster adjacency pairs: " << cluster_adjacency_reads.size() << endl;
    cout << "cluster reach pairs: " << cluster_reach_reads.size() << endl;
}

void SegMatrix::write_cluster_matrices(const string& odir)
{
    // write cluster adjacency matrix
    string adjacency_file = odir + "/cluster_adjacency_matrix.txt";
    ofstream out_adj(adjacency_file);
    massert(out_adj.is_open(), "could not open file %s", adjacency_file.c_str());
    
    out_adj << "cluster_src\tcluster_tgt\tside_src\tside_tgt\ttotal_read_count\tassociated_read_count\tcount" << endl;
    
    for (const auto& entry : cluster_adjacency_reads) {
        const auto& key = entry.first;
        const unordered_set<string>& reads = entry.second;
        uint32_t count = reads.size();
        
        const string& cluster_src = get<0>(key);
        const string& cluster_tgt = get<1>(key);
        const string& side_src = get<2>(key);
        const string& side_tgt = get<3>(key);
        
        uint64_t total = 0;
        uint64_t assoc = 0;
        auto stats_it = cluster_stats.find(cluster_src);
        if (stats_it != cluster_stats.end()) {
            const ClusterStats& stats = stats_it->second;
            total = (side_src == "left") ? stats.total_reads_left.size() : stats.total_reads_right.size();
            assoc = (side_src == "left") ? stats.associated_reads_left.size() : stats.associated_reads_right.size();
        }
        
        out_adj << cluster_src << "\t" << cluster_tgt << "\t"
                << side_src << "\t" << side_tgt << "\t"
                << total << "\t" << assoc << "\t"
                << count << endl;
    }
    
    // write reverse entries (for symmetry)
    for (const auto& entry : cluster_adjacency_reads) {
        const auto& key = entry.first;
        const unordered_set<string>& reads = entry.second;
        uint32_t count = reads.size();
        
        const string& cluster_src = get<0>(key);
        const string& cluster_tgt = get<1>(key);
        if (cluster_src == cluster_tgt) {
            continue;
        }
        const string& side_src = get<2>(key);
        const string& side_tgt = get<3>(key);
        
        uint64_t total = 0;
        uint64_t assoc = 0;
        auto stats_it = cluster_stats.find(cluster_tgt);
        if (stats_it != cluster_stats.end()) {
            const ClusterStats& stats = stats_it->second;
            total = (side_tgt == "left") ? stats.total_reads_left.size() : stats.total_reads_right.size();
            assoc = (side_tgt == "left") ? stats.associated_reads_left.size() : stats.associated_reads_right.size();
        }
        
        out_adj << cluster_tgt << "\t" << cluster_src << "\t"
                << side_tgt << "\t" << side_src << "\t"
                << total << "\t" << assoc << "\t"
                << count << endl;
    }
    
    out_adj.close();
    cout << "wrote cluster adjacency matrix: " << adjacency_file << " (" 
         << cluster_adjacency_reads.size() << " entries)" << endl;
    
    // write cluster reach matrix
    string reach_file = odir + "/cluster_reach_matrix.txt";
    ofstream out_reach(reach_file);
    massert(out_reach.is_open(), "could not open file %s", reach_file.c_str());
    
    out_reach << "cluster_src\tcluster_tgt\tside_src\tside_tgt\ttotal_read_count\tassociated_read_count\tcount" << endl;
    
    for (const auto& entry : cluster_reach_reads) {
        const auto& key = entry.first;
        const unordered_set<string>& reads = entry.second;
        uint32_t count = reads.size();
        
        const string& cluster_src = get<0>(key);
        const string& cluster_tgt = get<1>(key);
        const string& side_src = get<2>(key);
        const string& side_tgt = get<3>(key);
        
        uint64_t total = 0;
        uint64_t assoc = 0;
        auto stats_it = cluster_stats.find(cluster_src);
        if (stats_it != cluster_stats.end()) {
            const ClusterStats& stats = stats_it->second;
            total = (side_src == "left") ? stats.total_reads_left.size() : stats.total_reads_right.size();
            assoc = (side_src == "left") ? stats.associated_reads_left.size() : stats.associated_reads_right.size();
        }
        
        out_reach << cluster_src << "\t" << cluster_tgt << "\t"
                  << side_src << "\t" << side_tgt << "\t"
                  << total << "\t" << assoc << "\t"
                  << count << endl;
    }
    
    // write reverse entries (for symmetry)
    for (const auto& entry : cluster_reach_reads) {
        const auto& key = entry.first;
        const unordered_set<string>& reads = entry.second;
        uint32_t count = reads.size();
        
        const string& cluster_src = get<0>(key);
        const string& cluster_tgt = get<1>(key);
        if (cluster_src == cluster_tgt) {
            continue;
        }
        const string& side_src = get<2>(key);
        const string& side_tgt = get<3>(key);
        
        uint64_t total = 0;
        uint64_t assoc = 0;
        auto stats_it = cluster_stats.find(cluster_tgt);
        if (stats_it != cluster_stats.end()) {
            const ClusterStats& stats = stats_it->second;
            total = (side_tgt == "left") ? stats.total_reads_left.size() : stats.total_reads_right.size();
            assoc = (side_tgt == "left") ? stats.associated_reads_left.size() : stats.associated_reads_right.size();
        }
        
        out_reach << cluster_tgt << "\t" << cluster_src << "\t"
                  << side_tgt << "\t" << side_src << "\t"
                  << total << "\t" << assoc << "\t"
                  << count << endl;
    }
    
    out_reach.close();
    cout << "wrote cluster reach matrix: " << reach_file << " (" 
         << cluster_reach_reads.size() << " entries)" << endl;
}

void SegMatrix::write_cluster_summary(const string& odir)
{
    string summary_file = odir + "/cluster_summary.txt";
    
    ofstream out(summary_file);
    massert(out.is_open(), "could not open file %s", summary_file.c_str());
    
    out << "cluster\ttotal_read_count_left\ttotal_read_count_right\tassociated_read_count_left\tassociated_read_count_right\tassociated_cluster_count_left\tassociated_cluster_count_right" << endl;
    
    // collect all unique clusters from segment_to_cluster to ensure we output all of them
    unordered_set<string> all_clusters;
    for (const auto& kv : segment_to_cluster) {
        all_clusters.insert(kv.second);
    }
    
    // iterate through all clusters to ensure we output all of them
    for (const string& cluster_id : all_clusters) {
        auto stats_it = cluster_stats.find(cluster_id);
        
        uint64_t total_left = 0;
        uint64_t total_right = 0;
        uint64_t assoc_left = 0;
        uint64_t assoc_right = 0;
        uint64_t assoc_cluster_left = 0;
        uint64_t assoc_cluster_right = 0;
        
        if (stats_it != cluster_stats.end()) {
            const ClusterStats& stats = stats_it->second;
            total_left = stats.total_reads_left.size();
            total_right = stats.total_reads_right.size();
            assoc_left = stats.associated_reads_left.size();
            assoc_right = stats.associated_reads_right.size();
            assoc_cluster_left = stats.associated_clusters_left.size();
            assoc_cluster_right = stats.associated_clusters_right.size();
        }
        
        out << cluster_id << "\t" << total_left << "\t" << total_right
            << "\t" << assoc_left << "\t" << assoc_right
            << "\t" << assoc_cluster_left << "\t" << assoc_cluster_right
            << endl;
    }
    
    out.close();
    cout << "wrote cluster summary: " << summary_file << " (" 
         << all_clusters.size() << " clusters)" << endl;
}

