#include "SegIntervals.h"
#include "utils.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numeric>

using namespace std;

SegIntervals::SegIntervals(const map<string, uint32_t>& contig_lengths,
                           int max_margin, int min_support, double max_mutations_percent,
                           int min_interval_length, int min_flank_length, int min_segment_length,
                           bool weight_by_libraries, double weight_length_power)
    : contig_lengths(contig_lengths)
    , max_margin(max_margin)
    , min_support(min_support)
    , max_mutations_percent(max_mutations_percent)
    , min_interval_length(min_interval_length)
    , min_flank_length(min_flank_length)
    , min_segment_length(min_segment_length)
    , weight_by_libraries(weight_by_libraries)
    , weight_length_power(weight_length_power)
{
}

void SegIntervals::add_library(const string& lib_id, const AlignmentStore& store)
{
    massert(library_ids.size() < UINT16_MAX, "too many libraries");
    uint16_t lib = static_cast<uint16_t>(library_ids.size());
    library_ids.push_back(lib_id);

    const vector<Contig>& contigs = store.get_contigs();
    const vector<Read>& reads = store.get_reads();
    const uint32_t margin = static_cast<uint32_t>(max_margin);
    const uint32_t flank = static_cast<uint32_t>(min_flank_length);

    // record vector of each contig of the store, null when the contig is not in the contig table
    vector<vector<Record>*> contig_vectors(contigs.size(), nullptr);
    vector<uint32_t> lengths(contigs.size(), 0);
    for (size_t i = 0; i < contigs.size(); ++i) {
        auto it = contig_lengths.find(contigs[i].id);
        if (it == contig_lengths.end()) {
            continue;
        }
        lengths[i] = it->second;
        contig_vectors[i] = &contig_records[contigs[i].id];
    }

    uint64_t lib_kept = 0;
    for (const Alignment& aln : store.get_alignments()) {
        if (contig_vectors[aln.contig_index] == nullptr) {
            continue;
        }
        n_alignments++;

        uint32_t length = aln.contig_end - aln.contig_start;
        if (length < static_cast<uint32_t>(min_interval_length)) {
            n_short++;
            continue;
        }

        double mutations_percent = 100.0 * static_cast<double>(aln.get_total_mutations()) /
            static_cast<double>(length);
        if (mutations_percent > max_mutations_percent) {
            n_diverged++;
            continue;
        }

        // an end counts where the aligned contig continues past it, or at the end of the contig
        if (flank > 0) {
            uint32_t contig_length = lengths[aln.contig_index];
            uint32_t read_length = reads[aln.read_index].length;
            uint32_t before = aln.read_start;
            uint32_t after = read_length > aln.read_end ? read_length - aln.read_end : 0;
            uint32_t past_start = aln.is_reverse ? after : before;
            uint32_t past_end = aln.is_reverse ? before : after;
            bool start_ok = past_start >= flank || aln.contig_start <= margin;
            bool end_ok = past_end >= flank || aln.contig_end + margin >= contig_length;
            if (!start_ok || !end_ok) {
                n_query_end++;
                continue;
            }
        }

        contig_vectors[aln.contig_index]->push_back({ aln.contig_start, aln.contig_end, lib });
        lib_kept++;
    }
    n_kept += lib_kept;
    cout << "library " << lib_id << ": kept " << lib_kept << " of "
         << store.get_alignment_count() << " alignments" << endl;
}

// most frequent coordinate of (coordinate, count) items sorted by coordinate; among equally
// frequent ones the closest to the median, then the lower
static uint32_t mode_coord(const vector<pair<uint32_t, uint64_t>>& items)
{
    uint64_t total = 0;
    for (const auto& item : items) {
        total += item.second;
    }
    uint32_t median = items.front().first;
    uint64_t seen = 0;
    for (const auto& item : items) {
        seen += item.second;
        if (2 * seen >= total) {
            median = item.first;
            break;
        }
    }

    uint32_t best = items.front().first;
    uint64_t best_count = 0;
    uint32_t best_dist = 0;
    for (const auto& item : items) {
        uint32_t dist = item.first > median ? item.first - median : median - item.first;
        if (item.second > best_count || (item.second == best_count && dist < best_dist)) {
            best = item.first;
            best_count = item.second;
            best_dist = dist;
        }
    }
    return best;
}

void SegIntervals::group_contig(const string& contig_id, vector<Record>& records,
                                vector<SegInterval>& candidates)
{
    const uint32_t margin = static_cast<uint32_t>(max_margin);
    const size_t words = (library_ids.size() + 63) / 64;

    sort(records.begin(), records.end(), [](const Record& a, const Record& b) {
        return a.start != b.start ? a.start < b.start : a.end < b.end;
    });

    // distinct (start, end) pairs in order, the libraries of each as a bit set, and the first pair
    // of each distinct start
    vector<Pair> pairs;
    vector<uint64_t> pair_libs;
    vector<size_t> start_first;
    for (const Record& r : records) {
        if (pairs.empty() || pairs.back().start != r.start || pairs.back().end != r.end) {
            if (pairs.empty() || pairs.back().start != r.start) {
                start_first.push_back(pairs.size());
            }
            pairs.push_back({ r.start, r.end, 0 });
            pair_libs.resize(pairs.size() * words, 0);
        }
        pairs.back().count++;
        pair_libs[(pairs.size() - 1) * words + r.lib / 64] |= (uint64_t(1) << (r.lib % 64));
    }
    start_first.push_back(pairs.size());

    // pairs are linked when both their starts and their ends are within the margin
    vector<size_t> parent(pairs.size());
    iota(parent.begin(), parent.end(), 0);
    auto find_root = [&parent](size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };

    size_t n_starts = start_first.size() - 1;
    for (size_t si = 0; si < n_starts; ++si) {
        uint32_t start = pairs[start_first[si]].start;
        for (size_t pi = start_first[si]; pi < start_first[si + 1]; ++pi) {
            uint32_t end = pairs[pi].end;
            uint32_t min_end = end > margin ? end - margin : 0;
            for (size_t sj = si; sj < n_starts && pairs[start_first[sj]].start <= start + margin; ++sj) {
                auto range_begin = pairs.begin() + start_first[sj];
                auto range_end = pairs.begin() + start_first[sj + 1];
                size_t lo = lower_bound(range_begin, range_end, min_end,
                    [](const Pair& p, uint32_t v) { return p.end < v; }) - pairs.begin();
                size_t hi = upper_bound(range_begin, range_end, end + margin,
                    [](uint32_t v, const Pair& p) { return v < p.end; }) - pairs.begin();
                for (size_t k = lo; k < hi; ++k) {
                    size_t a = find_root(pi);
                    size_t b = find_root(k);
                    if (a != b) {
                        parent[b] = a;
                    }
                }
            }
        }
    }

    // pairs of each group together, in order of start
    vector<size_t> order(pairs.size());
    iota(order.begin(), order.end(), 0);
    vector<size_t> root(pairs.size());
    for (size_t i = 0; i < pairs.size(); ++i) {
        root[i] = find_root(i);
    }
    stable_sort(order.begin(), order.end(), [&root](size_t a, size_t b) { return root[a] < root[b]; });

    vector<uint64_t> libs(words);
    vector<pair<uint32_t, uint64_t>> starts, ends;
    size_t first = 0;
    while (first < order.size()) {
        size_t last = first;
        uint64_t support = 0;
        while (last < order.size() && root[order[last]] == root[order[first]]) {
            support += pairs[order[last]].count;
            last++;
        }
        size_t group_first = first;
        first = last;
        n_groups++;
        if (support < static_cast<uint64_t>(min_support)) {
            continue;
        }

        // the interval of the group is its most frequent start and its most frequent end
        starts.clear();
        ends.clear();
        fill(libs.begin(), libs.end(), 0);
        for (size_t i = group_first; i < last; ++i) {
            const Pair& p = pairs[order[i]];
            if (!starts.empty() && starts.back().first == p.start) {
                starts.back().second += p.count;
            } else {
                starts.push_back({ p.start, p.count });
            }
            ends.push_back({ p.end, p.count });
            for (size_t w = 0; w < words; ++w) {
                libs[w] |= pair_libs[order[i] * words + w];
            }
        }
        sort(ends.begin(), ends.end());
        size_t n_ends = 0;
        for (size_t i = 0; i < ends.size(); ++i) {
            if (n_ends > 0 && ends[n_ends - 1].first == ends[i].first) {
                ends[n_ends - 1].second += ends[i].second;
            } else {
                ends[n_ends++] = ends[i];
            }
        }
        ends.resize(n_ends);

        uint32_t start = mode_coord(starts);
        uint32_t end = mode_coord(ends);
        if (end <= start || end - start < static_cast<uint32_t>(min_interval_length)) {
            continue;
        }

        int lib_count = 0;
        for (uint64_t word : libs) {
            lib_count += __builtin_popcountll(word);
        }

        SegInterval interval;
        interval.contig_id = contig_id;
        interval.start = start;
        interval.end = end;
        interval.support = static_cast<int>(support);
        interval.lib_count = lib_count;
        double count = weight_by_libraries ? lib_count : static_cast<double>(support);
        interval.weight = count * pow(static_cast<double>(end - start), weight_length_power);
        candidates.push_back(interval);
    }
}

uint32_t SegIntervals::place_end(uint32_t coord, bool is_start, const set<uint32_t>& cuts,
                                 const map<uint32_t, uint32_t>& taken, bool& called) const
{
    called = false;

    // nearest breakpoint or contig end; the two contig ends are always in the set
    auto above = cuts.lower_bound(coord);
    uint32_t nearest = 0;
    uint32_t dist = UINT32_MAX;
    if (above != cuts.begin()) {
        auto below = prev(above);
        nearest = *below;
        dist = coord - *below;
    }
    if (above != cuts.end() && *above - coord < dist) {
        nearest = *above;
        dist = *above - coord;
    }

    // the same end as one already there
    if (dist <= static_cast<uint32_t>(max_margin)) {
        return nearest;
    }

    // inside an interval taken before: the interval is trimmed to the far side of it
    auto it = taken.upper_bound(coord);
    if (it != taken.begin()) {
        --it;
        if (it->first < coord && coord < it->second) {
            return is_start ? it->second : it->first;
        }
    }

    // too close to a breakpoint for a segment of its own: the interval reaches to it
    if (dist < static_cast<uint32_t>(min_segment_length)) {
        return nearest;
    }

    called = true;
    return coord;
}

void SegIntervals::call_contig(uint32_t contig_length, vector<SegInterval>& candidates)
{
    vector<size_t> order(candidates.size());
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&candidates](size_t a, size_t b) {
        const SegInterval& x = candidates[a];
        const SegInterval& y = candidates[b];
        if (x.weight != y.weight) return x.weight > y.weight;
        uint32_t lx = x.end - x.start, ly = y.end - y.start;
        if (lx != ly) return lx > ly;
        return x.start < y.start;
    });

    // breakpoints called so far, with the two contig ends
    set<uint32_t> cuts = { 0, contig_length };
    // parts of the contig given to intervals so far, start to end, apart from each other
    map<uint32_t, uint32_t> taken;

    for (size_t i : order) {
        SegInterval& interval = candidates[i];
        bool start_called = false, end_called = false;
        uint32_t start = place_end(interval.start, true, cuts, taken, start_called);
        uint32_t end = place_end(interval.end, false, cuts, taken, end_called);

        // nothing left, or the two ends would make a segment that is too short
        if (start >= end || end - start < static_cast<uint32_t>(min_segment_length)) {
            n_dropped++;
            continue;
        }

        interval.selected = true;
        interval.start_called = start_called;
        interval.end_called = end_called;
        interval.kept_start = start;
        interval.kept_end = end;
        n_selected++;
        if (start_called != end_called) {
            n_one_end++;
        } else if (!start_called) {
            n_no_end++;
        }
        if (start_called) {
            cuts.insert(interval.start);
        }
        if (end_called) {
            cuts.insert(interval.end);
        }

        // join the new part with the parts it touches
        uint32_t lo = start, hi = end;
        auto it = taken.upper_bound(lo);
        if (it != taken.begin() && prev(it)->second >= lo) {
            --it;
        }
        while (it != taken.end() && it->first <= hi) {
            lo = min(lo, it->first);
            hi = max(hi, it->second);
            it = taken.erase(it);
        }
        taken[lo] = hi;
    }
}

void SegIntervals::detect_contig(const string& contig_id, vector<Record>& records)
{
    auto it = contig_lengths.find(contig_id);
    massert(it != contig_lengths.end(), "contig %s not in contig table", contig_id.c_str());

    vector<SegInterval> candidates;
    group_contig(contig_id, records, candidates);
    call_contig(it->second, candidates);

    for (SegInterval& interval : candidates) {
        interval.interval_id = "i" + to_string(intervals.size() + 1);
        intervals.push_back(interval);
    }
}

void SegIntervals::detect()
{
    cout << "alignments: " << n_alignments << ", shorter than " << min_interval_length << " bp: "
         << n_short << ", over " << max_mutations_percent << "% mutations: " << n_diverged
         << ", ending where the aligned contig ends: " << n_query_end << ", kept: " << n_kept << endl;

    intervals.clear();
    n_groups = 0;
    n_selected = 0;
    n_one_end = 0;
    n_no_end = 0;
    n_dropped = 0;
    for (auto& entry : contig_records) {
        detect_contig(entry.first, entry.second);
    }

    cout << "alignment groups: " << n_groups << ", intervals with support of " << min_support
         << " or more: " << intervals.size() << ", selected: " << n_selected
         << " (one end called: " << n_one_end << ", no end called: " << n_no_end
         << "), dropped inside selected intervals: " << n_dropped << endl;
}
