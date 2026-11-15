#include "SegPath.h"
#include "utils.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <cmath>

using namespace std;

SegPath::SegPath(AlignmentStore& store_ref)
    : store(store_ref)
    , max_mutation_percent(1.0)
    , max_margin(10)
    , min_indel_length(3)
    , side_length(1000)
    , side_margin(200)
    , min_segment_length(1200)
    , max_side_indel_bp(100)
{
}

void SegPath::set_path_parameters(double max_mutation_percent_param,
                                  uint32_t max_margin_param,
                                  int min_indel_length_param,
                                  uint32_t side_length_param,
                                  uint32_t side_margin_param,
                                  int max_side_indel_bp_param)
{
    max_mutation_percent = max_mutation_percent_param;
    max_margin = max_margin_param;
    min_indel_length = min_indel_length_param;
    side_length = side_length_param;
    side_margin = side_margin_param;
    min_segment_length = side_length + side_margin;
    max_side_indel_bp = max_side_indel_bp_param;
}

void SegPath::load_segments(const string& ifn_segments)
{
    ifstream file(ifn_segments);
    massert(file.is_open(), "could not open file %s", ifn_segments.c_str());

    string line;
    int seg_ind = -1, contig_ind = -1, start_ind = -1, end_ind = -1;

    segment_index_map.clear();
    segments.clear();

    if (getline(file, line)) {
        istringstream header_iss(line);
        string header;
        int col_index = 0;
        while (getline(header_iss, header, '\t')) {
            if (header == "segment") seg_ind = col_index;
            else if (header == "contig") contig_ind = col_index;
            else if (header == "start") start_ind = col_index;
            else if (header == "end") end_ind = col_index;
            col_index++;
        }

        massert(seg_ind >= 0, "column 'segment' not found in %s", ifn_segments.c_str());
        massert(contig_ind >= 0, "column 'contig' not found in %s", ifn_segments.c_str());
        massert(start_ind >= 0, "column 'start' not found in %s", ifn_segments.c_str());
        massert(end_ind >= 0, "column 'end' not found in %s", ifn_segments.c_str());
    }

    while (getline(file, line)) {
        if (line.empty()) continue;

        istringstream iss(line);
        vector<string> fields;
        string field;
        while (getline(iss, field, '\t')) {
            fields.push_back(field);
        }

        if (fields.empty()) continue;

        SegMatrixSegment seg;
        seg.id = fields[seg_ind];
        seg.contig = fields[contig_ind];
        seg.start = atoi(fields[start_ind].c_str());
        seg.end = atoi(fields[end_ind].c_str());
        seg.length = seg.end - seg.start + 1;
        seg.index = segments.size();

        uint32_t seg_start_0based = seg.start - 1;
        uint32_t seg_end_0based = seg.end;
        if (seg.length >= min_segment_length) {
            uint32_t left_start = seg_start_0based + side_margin;
            uint32_t left_end = left_start + side_length;
            uint32_t right_end = seg_end_0based > side_margin ? seg_end_0based - side_margin : seg_end_0based;
            uint32_t right_start = right_end > side_length ? right_end - side_length : seg_start_0based;
            seg.left_side_start = left_start;
            seg.left_side_end = left_end;
            seg.right_side_start = right_start;
            seg.right_side_end = right_end;
        } else {
            seg.left_side_start = seg.left_side_end = seg_start_0based;
            seg.right_side_start = seg.right_side_end = seg_end_0based;
        }

        segments.push_back(seg);
        segment_index_map[seg.id] = seg.index;
    }
}

void SegPath::load_library()
{
    store.count_short_indels(min_indel_length);

    if (!store.is_read_alignment_index_built()) {
        store.init_read_alignment_index();
    }

    cout << "using alignment store with " << store.get_read_count() << " reads and "
         << store.get_alignment_count() << " alignments" << endl;
}

void SegPath::build_contig_to_segments_map()
{
    contig_to_segments.clear();
    for (size_t i = 0; i < segments.size(); ++i) {
        contig_to_segments[segments[i].contig].push_back(i);
    }
    cout << "built contig to segments map for " << contig_to_segments.size() << " contigs" << endl;
}

const SegMatrixSegment* SegPath::find_segment(const string& id) const
{
    auto it = segment_index_map.find(id);
    if (it == segment_index_map.end()) {
        return nullptr;
    }
    return &segments[it->second];
}

vector<const Alignment*> SegPath::get_sorted_alignments_for_read(uint32_t read_index)
{
    vector<const Alignment*> result;

    const auto& read_to_alignment_indices = store.get_read_to_alignment_indices();
    auto it = read_to_alignment_indices.find(read_index);
    if (it == read_to_alignment_indices.end()) {
        return result;
    }

    const vector<size_t>& alignment_indices = it->second;
    const vector<Alignment>& all_alignments = store.get_alignments();

    for (size_t idx : alignment_indices) {
        result.push_back(&all_alignments[idx]);
    }

    return result;
}

bool SegPath::is_better_alignment(const Alignment* a, const Alignment* b)
{
    if (!a) return false;
    if (!b) return true;

    uint32_t a_read_span = a->read_end - a->read_start;
    uint32_t b_read_span = b->read_end - b->read_start;
    if (a_read_span != b_read_span) {
        return a_read_span > b_read_span;
    }

    uint32_t a_contig_span = a->contig_end - a->contig_start;
    uint32_t b_contig_span = b->contig_end - b->contig_start;
    if (a_contig_span != b_contig_span) {
        return a_contig_span > b_contig_span;
    }

    if (a->mutations.size() != b->mutations.size()) {
        return a->mutations.size() < b->mutations.size();
    }

    if (a->read_start != b->read_start) {
        return a->read_start < b->read_start;
    }

    return a->contig_index < b->contig_index;
}

vector<const Alignment*> SegPath::filter_candidates_by_quality(const vector<const Alignment*>& alignments)
{
    vector<const Alignment*> filtered;

    for (const Alignment* aln : alignments) {
        uint32_t contig_span = aln->contig_end - aln->contig_start;
        if (contig_span < side_length) {
            continue;
        }

        double mutation_percent = compute_mutation_percent(*aln, aln->contig_start, aln->contig_end);
        if (mutation_percent > max_mutation_percent) {
            continue;
        }

        filtered.push_back(aln);
    }

    return filtered;
}

bool SegPath::has_excessive_overlap(const Alignment* aln, const vector<const Alignment*>& selected)
{
    for (const Alignment* sel : selected) {
        uint32_t overlap_start = max(aln->read_start, sel->read_start);
        uint32_t overlap_end = min(aln->read_end, sel->read_end);

        if (overlap_end > overlap_start) {
            uint32_t overlap = overlap_end - overlap_start;
            if (overlap > max_margin) {
                return true;
            }
        }
    }
    return false;
}

const Alignment* SegPath::find_top_alignment(const vector<const Alignment*>& candidates,
                                             const map<uint32_t, uint32_t>& contig_to_read_length)
{
    if (candidates.empty()) {
        return nullptr;
    }

    vector<pair<uint32_t, uint32_t>> sorted_contigs;
    for (const auto& kv : contig_to_read_length) {
        sorted_contigs.push_back({kv.first, kv.second});
    }
    sort(sorted_contigs.begin(), sorted_contigs.end(),
         [](const pair<uint32_t, uint32_t>& a, const pair<uint32_t, uint32_t>& b) {
             return a.second > b.second;
         });

    for (const auto& contig_pair : sorted_contigs) {
        uint32_t contig_index = contig_pair.first;
        const Alignment* best = nullptr;

        for (const Alignment* cand : candidates) {
            if (cand->contig_index == contig_index) {
                if (is_better_alignment(cand, best)) {
                    best = cand;
                }
            }
        }

        if (best) {
            return best;
        }
    }

    const Alignment* best = nullptr;
    for (const Alignment* cand : candidates) {
        if (is_better_alignment(cand, best)) {
            best = cand;
        }
    }

    return best;
}

vector<const Alignment*> SegPath::get_parsimony_read_alignments(const vector<const Alignment*>& alignments)
{
    if (alignments.empty()) {
        return alignments;
    }

    vector<const Alignment*> candidates = filter_candidates_by_quality(alignments);
    vector<const Alignment*> selected;
    map<uint32_t, uint32_t> contig_to_read_length;

    while (!candidates.empty()) {
        const Alignment* top = find_top_alignment(candidates, contig_to_read_length);

        if (!top) {
            break;
        }

        if (!has_excessive_overlap(top, selected)) {
            selected.push_back(top);
            uint32_t read_span = top->read_end - top->read_start;
            contig_to_read_length[top->contig_index] += read_span;
        }

        auto it = find(candidates.begin(), candidates.end(), top);
        if (it != candidates.end()) {
            candidates.erase(it);
        }
    }

    sort(selected.begin(), selected.end(),
         [](const Alignment* a, const Alignment* b) { return a->read_start < b->read_start; });

    return selected;
}

void SegPath::build_read_path(uint32_t read_index,
                              vector<const Alignment*>& all_alignments,
                              vector<const Alignment*>& selected,
                              vector<ReadInterval>& intervals)
{
    all_alignments = get_sorted_alignments_for_read(read_index);
    selected = get_parsimony_read_alignments(all_alignments);
    intervals.clear();

    for (size_t ord = 0; ord < selected.size(); ++ord) {
        const Alignment* aln = selected[ord];
        vector<ReadInterval> aln_intervals = intersect_alignment_with_segments(*aln);
        for (ReadInterval& interval : aln_intervals) {
            compute_side_coverage_and_mutations(interval, *aln);
            interval.aln_ordinal = ord;
            interval.aln = aln;
            intervals.push_back(interval);
        }
    }
}

vector<ReadInterval> SegPath::intersect_alignment_with_segments(const Alignment& aln)
{
    vector<ReadInterval> result;

    string contig_id = store.get_contig_id(aln.contig_index);
    auto contig_segments_it = contig_to_segments.find(contig_id);
    if (contig_segments_it == contig_to_segments.end()) {
        return result;
    }

    const vector<size_t>& seg_indices = contig_segments_it->second;

    uint32_t aln_contig_start = aln.contig_start;
    uint32_t aln_contig_end = aln.contig_end;

    for (size_t seg_idx : seg_indices) {
        const SegMatrixSegment& seg = segments[seg_idx];

        uint32_t seg_start_0based = seg.start - 1;
        uint32_t seg_end_0based = seg.end;

        uint32_t intersection_start = max(aln_contig_start, seg_start_0based);
        uint32_t intersection_end = min(aln_contig_end, seg_end_0based);

        if (intersection_end > intersection_start) {
            ReadInterval interval;
            interval.segment_id = seg.id;
            interval.contig = contig_id;
            interval.contig_start = intersection_start;
            interval.contig_end = intersection_end;
            interval.is_reverse = aln.is_reverse;
            interval.is_short_segment = (seg.length < min_segment_length);
            interval.segment_index = seg_idx;

            uint32_t read_start_precise = contig_to_read_coord(aln, intersection_start, store);
            uint32_t read_end_precise = contig_to_read_coord(aln, intersection_end, store);

            interval.read_start_est = min(read_start_precise, read_end_precise);
            interval.read_end_est = max(read_start_precise, read_end_precise);

            result.push_back(interval);
        }
    }

    if (aln.is_reverse) {
        reverse(result.begin(), result.end());
    }

    return result;
}

int SegPath::compute_indel_bp_in_region(const Alignment& aln, uint32_t region_start, uint32_t region_end) const
{
    int affected_bp = 0;
    for (uint32_t mut_idx : aln.mutations) {
        const Mutation& mutation = store.get_mutation(aln.contig_index, mut_idx);
        int indel_len = static_cast<int>(mutation.nts.length());
        if (indel_len < min_indel_length)
            continue;
        if (mutation.type == MutationType::DELETION) {
            uint32_t del_end = mutation.position + static_cast<uint32_t>(indel_len);
            uint32_t overlap_start = max(mutation.position, region_start);
            uint32_t overlap_end = min(del_end, region_end);
            if (overlap_end > overlap_start)
                affected_bp += static_cast<int>(overlap_end - overlap_start);
        } else if (mutation.type == MutationType::INSERTION) {
            if (mutation.position >= region_start && mutation.position < region_end)
                affected_bp += indel_len;
        }
    }
    return affected_bp;
}

double SegPath::compute_mutation_percent(const Alignment& aln, uint32_t contig_start, uint32_t contig_end)
{
    uint32_t mutation_count = 0;
    uint32_t region_length = contig_end - contig_start;

    if (region_length == 0) {
        return 0.0;
    }

    for (uint32_t mutation_index : aln.mutations) {
        if (should_skip_short_indel(store, aln.contig_index, mutation_index)) {
            continue;
        }

        const Mutation& mutation = store.get_mutation(aln.contig_index, mutation_index);
        uint32_t mut_pos = mutation.position;

        if (mut_pos >= contig_start && mut_pos < contig_end) {
            mutation_count++;
        }
    }

    return (static_cast<double>(mutation_count) / static_cast<double>(region_length)) * 100.0;
}

void SegPath::compute_side_coverage_and_mutations(ReadInterval& interval, const Alignment& aln)
{
    if (interval.segment_index >= segments.size()) {
        return;
    }

    const SegMatrixSegment& seg = segments[interval.segment_index];

    if (seg.length < min_segment_length) {
        return;
    }

    uint32_t seg_start_0based = seg.start - 1;
    uint32_t seg_end_0based = seg.end;

    uint32_t left_side_start = seg.left_side_start;
    uint32_t left_side_end = seg.left_side_end;
    uint32_t right_side_start = seg.right_side_start;
    uint32_t right_side_end = seg.right_side_end;

    bool left_region_valid = left_side_end > left_side_start && left_side_end <= seg_end_0based;
    bool right_region_valid = right_side_end > right_side_start && right_side_start >= seg_start_0based;

    if (left_region_valid && interval.contig_start <= left_side_start && interval.contig_end >= left_side_end) {
        if (compute_indel_bp_in_region(aln, left_side_start, left_side_end) <= max_side_indel_bp) {
            interval.covers_left_side = true;
            interval.left_mutation_percent = compute_mutation_percent(aln, left_side_start, left_side_end);
        }
    }

    if (right_region_valid && interval.contig_start <= right_side_start && interval.contig_end >= right_side_end) {
        if (compute_indel_bp_in_region(aln, right_side_start, right_side_end) <= max_side_indel_bp) {
            interval.covers_right_side = true;
            interval.right_mutation_percent = compute_mutation_percent(aln, right_side_start, right_side_end);
        }
    }
}

bool SegPath::is_pointing_out(const ReadInterval& interval) const
{
    if (interval.is_reverse) {
        return interval.covers_left_side;
    }
    return interval.covers_right_side;
}

bool SegPath::is_pointing_in(const ReadInterval& interval) const
{
    if (interval.is_reverse) {
        return interval.covers_right_side;
    }
    return interval.covers_left_side;
}

uint64_t SegPath::read_gap(const ReadInterval& interval1, const ReadInterval& interval2) const
{
    uint32_t start1 = interval1.read_start_est;
    uint32_t end1 = interval1.read_end_est;
    uint32_t start2 = interval2.read_start_est;
    uint32_t end2 = interval2.read_end_est;

    if (start2 < start1) {
        swap(start1, start2);
        swap(end1, end2);
    }

    uint64_t gap = 0;
    if (end1 < start2) {
        gap = static_cast<uint64_t>(start2) - static_cast<uint64_t>(end1);
    } else if (end2 < start1) {
        gap = static_cast<uint64_t>(start1) - static_cast<uint64_t>(end2);
    }

    return gap;
}