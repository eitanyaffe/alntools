#include "SegJunctions.h"
#include "utils.h"
#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

using namespace std;

SegJunctions::SegJunctions(AlignmentStore& store_ref)
    : path(store_ref)
    , store(store_ref)
{
}

static string flank_key(const string& seg, const string& side)
{
    return seg + "\t" + side;
}

void SegJunctions::load_flanks(const string& ifn_flanks)
{
    ifstream file(ifn_flanks);
    massert(file.is_open(), "could not open file %s", ifn_flanks.c_str());

    string line;
    int seg_ind = -1;
    int side_ind = -1;

    if (getline(file, line)) {
        istringstream header_iss(line);
        string header;
        int col = 0;
        while (getline(header_iss, header, '\t')) {
            if (header == "segment") seg_ind = col;
            else if (header == "side") side_ind = col;
            col++;
        }
        massert(seg_ind >= 0, "column 'segment' not found in %s", ifn_flanks.c_str());
        massert(side_ind >= 0, "column 'side' not found in %s", ifn_flanks.c_str());
    }

    flank_keys.clear();
    while (getline(file, line)) {
        if (line.empty()) continue;
        istringstream iss(line);
        vector<string> fields;
        string field;
        while (getline(iss, field, '\t')) {
            fields.push_back(field);
        }
        if (fields.size() == 0) continue;
        string seg = fields[seg_ind];
        string side = fields[side_ind];
        massert(side == "left" || side == "right", "invalid side '%s' for segment %s", side.c_str(), seg.c_str());
        flank_keys.insert(flank_key(seg, side));
    }
}

void SegJunctions::load_middles(const string& ifn_middles)
{
    ifstream file(ifn_middles);
    massert(file.is_open(), "could not open file %s", ifn_middles.c_str());

    string line;
    int seg_ind = -1;
    int group_ind = -1;
    int strand_ind = -1;

    if (getline(file, line)) {
        istringstream header_iss(line);
        string header;
        int col = 0;
        while (getline(header_iss, header, '\t')) {
            if (header == "segment") seg_ind = col;
            else if (header == "group") group_ind = col;
            else if (header == "strand") strand_ind = col;
            col++;
        }
        massert(seg_ind >= 0, "column 'segment' not found in %s", ifn_middles.c_str());
        massert(group_ind >= 0, "column 'group' not found in %s", ifn_middles.c_str());
        massert(strand_ind >= 0, "column 'strand' not found in %s", ifn_middles.c_str());
    }

    middle_map.clear();
    while (getline(file, line)) {
        if (line.empty()) continue;
        istringstream iss(line);
        vector<string> fields;
        string field;
        while (getline(iss, field, '\t')) {
            fields.push_back(field);
        }
        if (fields.empty()) continue;
        string seg = fields[seg_ind];
        massert(middle_map.find(seg) == middle_map.end(),
                "duplicate middle segment %s in %s", seg.c_str(), ifn_middles.c_str());
        MiddleInfo info;
        info.group = fields[group_ind];
        info.strand = fields[strand_ind];
        massert(info.strand == "+" || info.strand == "-",
                "invalid strand '%s' for middle segment %s", info.strand.c_str(), seg.c_str());
        middle_map[seg] = info;
    }
}

void SegJunctions::validate_tables() const
{
    for (const string& key : flank_keys) {
        size_t tab = key.find('\t');
        string seg = key.substr(0, tab);
        massert(path.find_segment(seg) != nullptr, "flank segment %s not in segment table", seg.c_str());
    }
    for (const auto& kv : middle_map) {
        massert(path.find_segment(kv.first) != nullptr,
                "middle segment %s not in segment table", kv.first.c_str());
    }
}

bool SegJunctions::is_middle(const string& segment_id) const
{
    return middle_map.find(segment_id) != middle_map.end();
}

bool SegJunctions::is_junction_middle(const ReadInterval& interval) const
{
    if (!is_middle(interval.segment_id)) {
        return false;
    }
    // a middle interval no longer than end_margin is alignment spill-over at a junction
    return interval.contig_end - interval.contig_start > static_cast<uint32_t>(end_margin);
}

bool SegJunctions::in_flank_set(const string& seg, const string& side) const
{
    return flank_keys.find(flank_key(seg, side)) != flank_keys.end();
}

string SegJunctions::exit_side(const ReadInterval& interval)
{
    return interval.is_reverse ? "left" : "right";
}

string SegJunctions::entry_side(const ReadInterval& interval)
{
    return interval.is_reverse ? "right" : "left";
}

string SegJunctions::alignment_strand(bool is_reverse)
{
    return is_reverse ? "-" : "+";
}

double SegJunctions::exit_mutation_percent(const ReadInterval& interval) const
{
    if (interval.is_reverse) {
        return interval.left_mutation_percent;
    }
    return interval.right_mutation_percent;
}

double SegJunctions::entry_mutation_percent(const ReadInterval& interval) const
{
    if (interval.is_reverse) {
        return interval.right_mutation_percent;
    }
    return interval.left_mutation_percent;
}

bool SegJunctions::is_flank_exit(const ReadInterval& interval) const
{
    if (interval.is_short_segment) {
        return false;
    }
    if (!path.is_pointing_out(interval)) {
        return false;
    }
    string side = exit_side(interval);
    if (exit_mutation_percent(interval) > path.get_max_mutation_percent()) {
        return false;
    }
    return in_flank_set(interval.segment_id, side);
}

bool SegJunctions::is_flank_entry(const ReadInterval& interval) const
{
    if (interval.is_short_segment) {
        return false;
    }
    if (!path.is_pointing_in(interval)) {
        return false;
    }
    string side = entry_side(interval);
    if (entry_mutation_percent(interval) > path.get_max_mutation_percent()) {
        return false;
    }
    return in_flank_set(interval.segment_id, side);
}

size_t SegJunctions::next_junction_interval(const vector<ReadInterval>& intervals, size_t i) const
{
    // intervals that are neither a flank entry nor a middle are passed over; the read gap bounds what is skipped
    for (size_t j = i + 1; j < intervals.size(); ++j) {
        if (is_flank_entry(intervals[j]) || is_junction_middle(intervals[j])) {
            return j;
        }
    }
    return intervals.size();
}

bool SegJunctions::find_junction_insertion(const Alignment& aln,
                                           bool forward_coords,
                                           const ReadInterval& src,
                                           const ReadInterval& tgt,
                                           int& out_length,
                                           string& out_seq) const
{
    uint32_t lo;
    uint32_t hi;
    if (forward_coords) {
        lo = src.contig_end;
        hi = tgt.contig_start;
    } else {
        lo = tgt.contig_end;
        hi = src.contig_start;
    }

    int best_len = 0;
    string best_seq;
    for (uint32_t mut_idx : aln.mutations) {
        const Mutation& mutation = store.get_mutation(aln.contig_index, mut_idx);
        if (mutation.type != MutationType::INSERTION) {
            continue;
        }
        int ins_len = static_cast<int>(mutation.nts.length());
        if (ins_len < min_event_length) {
            continue;
        }
        uint32_t p = mutation.position;
        if (p + static_cast<uint32_t>(junction_margin) < lo) {
            continue;
        }
        if (p > hi + static_cast<uint32_t>(junction_margin)) {
            continue;
        }
        if (ins_len > best_len) {
            best_len = ins_len;
            best_seq = mutation.nts;
        }
    }
    if (best_len == 0) {
        return false;
    }
    out_length = best_len;
    out_seq = to_upper(best_seq);
    return true;
}

bool SegJunctions::find_middle_deletion(const Alignment& aln,
                                        const string& middle_seg_id,
                                        int& out_length) const
{
    const SegMatrixSegment* seg = path.find_segment(middle_seg_id);
    massert(seg != nullptr, "middle segment %s not found", middle_seg_id.c_str());
    uint32_t seg_start0 = seg->start - 1;
    uint32_t seg_end0 = seg->end;

    for (uint32_t mut_idx : aln.mutations) {
        const Mutation& mutation = store.get_mutation(aln.contig_index, mut_idx);
        if (mutation.type != MutationType::DELETION) {
            continue;
        }
        uint32_t del_start = mutation.position;
        uint32_t del_end = mutation.position + static_cast<uint32_t>(mutation.nts.length());
        int d_start = static_cast<int>(del_start) - static_cast<int>(seg_start0);
        int d_end = static_cast<int>(del_end) - static_cast<int>(seg_end0);
        if (abs(d_start) <= junction_margin && abs(d_end) <= junction_margin) {
            out_length = static_cast<int>(mutation.nts.length());
            return true;
        }
    }
    return false;
}

string SegJunctions::compute_group_side_src(const ReadInterval& middle_interval) const
{
    auto it = middle_map.find(middle_interval.segment_id);
    massert(it != middle_map.end(), "middle segment %s not in table", middle_interval.segment_id.c_str());
    string entry = middle_interval.is_reverse ? "right" : "left";
    if (it->second.strand == "-") {
        entry = (entry == "left") ? "right" : "left";
    }
    return entry;
}

uint32_t SegJunctions::count_distinct_aln_ordinals(const vector<const ReadInterval*>& ivals) const
{
    unordered_set<size_t> ords;
    for (const ReadInterval* iv : ivals) {
        if (iv != nullptr) {
            ords.insert(iv->aln_ordinal);
        }
    }
    return static_cast<uint32_t>(ords.size());
}

uint32_t SegJunctions::compute_read_unaligned_bp(uint32_t read_length,
                                                 const vector<const Alignment*>& selected,
                                                 const unordered_set<size_t>& used_ordinals) const
{
    vector<pair<uint32_t, uint32_t>> ranges;
    for (size_t ord : used_ordinals) {
        if (ord >= selected.size()) {
            continue;
        }
        const Alignment* aln = selected[ord];
        ranges.push_back({aln->read_start, aln->read_end});
    }
    sort(ranges.begin(), ranges.end());
    uint32_t covered = 0;
    uint32_t cur_start = 0;
    uint32_t cur_end = 0;
    bool have = false;
    for (const auto& r : ranges) {
        if (!have) {
            cur_start = r.first;
            cur_end = r.second;
            have = true;
            continue;
        }
        if (r.first <= cur_end) {
            cur_end = max(cur_end, r.second);
        } else {
            covered += cur_end - cur_start;
            cur_start = r.first;
            cur_end = r.second;
        }
    }
    if (have) {
        covered += cur_end - cur_start;
    }
    if (read_length <= covered) {
        return 0;
    }
    return read_length - covered;
}

void SegJunctions::emit_row(const JunctionRow& row)
{
    rows.push_back(row);
    string key = row.between + "/" + row.structure;
    count_by_type[key]++;
}

void SegJunctions::process_read(uint32_t read_index)
{
    vector<const Alignment*> all_alignments;
    vector<const Alignment*> selected;
    vector<ReadInterval> intervals;
    path.build_read_path(read_index, all_alignments, selected, intervals);

    if (intervals.empty()) {
        return;
    }

    const Read& read = store.get_reads()[read_index];
    string read_id = store.get_read_id(read_index);
    uint32_t read_length = read.length;
    uint32_t n_aln_total = static_cast<uint32_t>(all_alignments.size());
    uint32_t n_aln_selected = static_cast<uint32_t>(selected.size());
    uint32_t insert_counter = 0;

    for (size_t i = 0; i < intervals.size(); ++i) {
        const ReadInterval& src_iv = intervals[i];
        if (!is_flank_exit(src_iv)) {
            continue;
        }

        size_t j = next_junction_interval(intervals, i);
        if (j >= intervals.size()) {
            continue;
        }

        const ReadInterval& next_iv = intervals[j];

        JunctionRow row;
        row.read_id = read_id;
        row.read_length = read_length;
        row.seg_src = src_iv.segment_id;
        row.side_src = exit_side(src_iv);
        row.strand_src = alignment_strand(src_iv.is_reverse);
        row.n_aln_total = n_aln_total;
        row.n_aln_selected = n_aln_selected;
        row.event_length = 0;
        row.gap_tgt = 0;
        row.insert_id = "NA";

        if (is_flank_entry(next_iv)) {
            if (path.read_gap(src_iv, next_iv) > static_cast<uint64_t>(max_adjacency_distance)) {
                continue;
            }
            row.seg_tgt = next_iv.segment_id;
            row.side_tgt = entry_side(next_iv);
            row.strand_tgt = alignment_strand(next_iv.is_reverse);
            row.gap_src = path.read_gap(src_iv, next_iv);
            row.gap_tgt = 0;
            row.middle = "NA";
            row.group = "NA";
            row.group_side_src = "NA";
            row.middle_complete = "NA";
            row.middle_mutation_percent = "NA";
            row.middle_indel_bp = "NA";

            vector<const ReadInterval*> used = {&src_iv, &next_iv};
            row.n_aln_used = count_distinct_aln_ordinals(used);
            unordered_set<size_t> used_ords;
            used_ords.insert(src_iv.aln_ordinal);
            used_ords.insert(next_iv.aln_ordinal);
            row.read_unaligned_bp = compute_read_unaligned_bp(read_length, selected, used_ords);

            bool same_aln = (src_iv.aln_ordinal == next_iv.aln_ordinal);
            if (same_aln) {
                massert(src_iv.aln != nullptr, "missing alignment pointer");
                bool forward_coords = !src_iv.is_reverse;
                int ins_len = 0;
                string ins_seq;
                if (find_junction_insertion(*src_iv.aln, forward_coords, src_iv, next_iv, ins_len, ins_seq)) {
                    row.between = "insertion";
                    row.structure = "single";
                    row.event_length = static_cast<uint32_t>(ins_len);
                    insert_counter++;
                    row.insert_id = read_id + "|" + to_string(insert_counter);
                    // INSERTION nts follow minimap2 cs on the contig forward strand (see paf_reader add_mutations)
                    insertion_sequences.push_back({row.insert_id, ins_seq});
                } else {
                    row.between = "none";
                    row.structure = "single";
                }
            } else {
                row.between = "none";
                row.structure = "split";
            }
            emit_row(row);
            continue;
        }

        if (path.read_gap(src_iv, next_iv) > static_cast<uint64_t>(max_adjacency_distance)) {
            continue;
        }

        size_t k = next_junction_interval(intervals, j);
        if (k >= intervals.size() || !is_flank_entry(intervals[k])) {
            continue;
        }

        const ReadInterval& mid_iv = next_iv;
        const ReadInterval& tgt_iv = intervals[k];

        if (path.read_gap(mid_iv, tgt_iv) > static_cast<uint64_t>(max_adjacency_distance)) {
            continue;
        }

        row.seg_tgt = tgt_iv.segment_id;
        row.side_tgt = entry_side(tgt_iv);
        row.strand_tgt = alignment_strand(tgt_iv.is_reverse);
        row.gap_src = path.read_gap(src_iv, mid_iv);
        row.gap_tgt = path.read_gap(mid_iv, tgt_iv);
        row.middle = mid_iv.segment_id;
        auto mid_it = middle_map.find(mid_iv.segment_id);
        massert(mid_it != middle_map.end(), "middle segment %s", mid_iv.segment_id.c_str());
        row.group = mid_it->second.group;
        row.group_side_src = compute_group_side_src(mid_iv);

        vector<const ReadInterval*> used = {&src_iv, &mid_iv, &tgt_iv};
        row.n_aln_used = count_distinct_aln_ordinals(used);
        unordered_set<size_t> used_ords;
        used_ords.insert(src_iv.aln_ordinal);
        used_ords.insert(mid_iv.aln_ordinal);
        used_ords.insert(tgt_iv.aln_ordinal);
        row.read_unaligned_bp = compute_read_unaligned_bp(read_length, selected, used_ords);

        bool all_same = (src_iv.aln_ordinal == mid_iv.aln_ordinal && mid_iv.aln_ordinal == tgt_iv.aln_ordinal);
        if (all_same) {
            massert(src_iv.aln != nullptr, "missing alignment pointer");
            int del_len = 0;
            if (find_middle_deletion(*src_iv.aln, mid_iv.segment_id, del_len)) {
                row.between = "deletion";
                row.structure = "single";
                row.event_length = static_cast<uint32_t>(del_len);
                row.middle_complete = "NA";
                row.middle_mutation_percent = "NA";
                row.middle_indel_bp = "NA";
            } else {
                row.between = "middle";
                row.structure = "single";
                row.event_length = 0;
            }
        } else {
            row.between = "middle";
            row.structure = "split";
            row.event_length = 0;
        }
        if (row.between == "middle") {
            const SegMatrixSegment* seg = path.find_segment(mid_iv.segment_id);
            massert(seg != nullptr, "segment %s", mid_iv.segment_id.c_str());
            uint32_t seg_start0 = seg->start - 1;
            uint32_t seg_end0 = seg->end;
            bool complete = (abs(static_cast<int>(mid_iv.contig_start) - static_cast<int>(seg_start0)) <= end_margin
                             && abs(static_cast<int>(mid_iv.contig_end) - static_cast<int>(seg_end0)) <= end_margin);
            row.middle_complete = complete ? "T" : "F";
            massert(mid_iv.aln != nullptr, "missing alignment pointer");
            double mut_pct = path.compute_mutation_percent(*mid_iv.aln, mid_iv.contig_start, mid_iv.contig_end);
            int indel_bp = path.compute_indel_bp_in_region(*mid_iv.aln, mid_iv.contig_start, mid_iv.contig_end);
            ostringstream oss_mut;
            oss_mut << fixed << setprecision(4) << mut_pct;
            row.middle_mutation_percent = oss_mut.str();
            row.middle_indel_bp = to_string(indel_bp);
        }
        row.insert_id = "NA";
        emit_row(row);
    }
}

void SegJunctions::write_junctions(const string& odir) const
{
    string ofn = odir + "/junctions.txt";
    ofstream out(ofn);
    massert(out.is_open(), "could not open file %s", ofn.c_str());
    out << "read_id\tread_length\tseg_src\tside_src\tstrand_src\tseg_tgt\tside_tgt\tstrand_tgt\t"
        << "between\tstructure\tmiddle\tgroup\tgroup_side_src\tevent_length\tinsert_id\t"
        << "middle_complete\tmiddle_mutation_percent\tmiddle_indel_bp\tgap_src\tgap_tgt\t"
        << "n_aln_used\tn_aln_selected\tn_aln_total\tread_unaligned_bp\n";
    for (const JunctionRow& row : rows) {
        out << row.read_id << "\t" << row.read_length << "\t"
            << row.seg_src << "\t" << row.side_src << "\t" << row.strand_src << "\t"
            << row.seg_tgt << "\t" << row.side_tgt << "\t" << row.strand_tgt << "\t"
            << row.between << "\t" << row.structure << "\t"
            << row.middle << "\t" << row.group << "\t" << row.group_side_src << "\t"
            << row.event_length << "\t" << row.insert_id << "\t"
            << row.middle_complete << "\t" << row.middle_mutation_percent << "\t" << row.middle_indel_bp << "\t"
            << row.gap_src << "\t" << row.gap_tgt << "\t"
            << row.n_aln_used << "\t" << row.n_aln_selected << "\t" << row.n_aln_total << "\t"
            << row.read_unaligned_bp << "\n";
    }
    out.close();
    cout << "wrote junctions: " << ofn << " (" << rows.size() << " rows)" << endl;
}

void SegJunctions::write_insertions_fasta(const string& odir) const
{
    string ofn = odir + "/insertions.fasta";
    ofstream out(ofn);
    massert(out.is_open(), "could not open file %s", ofn.c_str());
    for (const auto& kv : insertion_sequences) {
        out << ">" << kv.first << "\n" << kv.second << "\n";
    }
    out.close();
    cout << "wrote insertions fasta: " << ofn << " (" << insertion_sequences.size() << " records)" << endl;
}

void SegJunctions::print_summary() const
{
    cout << "junction rows by between/structure:" << endl;
    for (const auto& kv : count_by_type) {
        cout << "  " << kv.first << ": " << kv.second << endl;
    }
}

void SegJunctions::compute(const string& ifn_segments,
                           const string& ifn_flanks,
                           const string& ifn_middles,
                           const string& odir,
                           double max_mutation_percent,
                           uint32_t max_adjacency_distance_param,
                           uint32_t max_margin,
                           int min_indel_length,
                           uint32_t side_length,
                           uint32_t side_margin,
                           int max_side_indel_bp,
                           int end_margin_param,
                           int junction_margin_param,
                           int min_event_length_param)
{
    max_adjacency_distance = max_adjacency_distance_param;
    end_margin = end_margin_param;
    junction_margin = junction_margin_param;
    min_event_length = min_event_length_param;

    path.set_path_parameters(max_mutation_percent, max_margin, min_indel_length,
                             side_length, side_margin, max_side_indel_bp);
    massert(side_length > 0, "side_length must be positive");

    rows.clear();
    insertion_sequences.clear();
    count_by_type.clear();

    path.load_segments(ifn_segments);
    load_flanks(ifn_flanks);
    load_middles(ifn_middles);
    validate_tables();
    path.build_contig_to_segments_map();
    path.load_library();

    init_local_align_if_needed(store, ClipMode::ALL);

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
    cout << "processed " << processed << " reads" << endl;

    write_junctions(odir);
    write_insertions_fasta(odir);
    print_summary();
}