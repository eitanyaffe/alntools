#include "SegIntervals.h"
#include "utils.h"
#include <algorithm>
#include <cmath>
#include <iostream>

using namespace std;

SegIntervals::SegIntervals(const map<string, uint32_t>& contig_lengths,
                           int max_margin, int min_support, double max_mutations_percent,
                           int min_interval_length, int min_flank_length,
                           bool weight_by_libraries, double weight_length_power, bool select_greedy)
    : contig_lengths(contig_lengths)
    , max_margin(max_margin)
    , min_support(min_support)
    , max_mutations_percent(max_mutations_percent)
    , min_interval_length(min_interval_length)
    , min_flank_length(min_flank_length)
    , weight_by_libraries(weight_by_libraries)
    , weight_length_power(weight_length_power)
    , select_greedy(select_greedy)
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

void SegIntervals::select_in_group(vector<SegInterval>& candidates, size_t first, size_t last)
{
    const uint32_t margin = static_cast<uint32_t>(max_margin);
    auto better = [&candidates](size_t a, size_t b) {
        const SegInterval& x = candidates[a];
        const SegInterval& y = candidates[b];
        if (x.weight != y.weight) return x.weight > y.weight;
        uint32_t lx = x.end - x.start, ly = y.end - y.start;
        if (lx != ly) return lx > ly;
        return x.start < y.start;
    };
    auto apart = [&candidates, margin](size_t a, size_t b) {
        uint32_t lo = max(candidates[a].start, candidates[b].start);
        uint32_t hi = min(candidates[a].end, candidates[b].end);
        return hi <= lo + margin;
    };

    vector<size_t> order;
    for (size_t i = first; i < last; ++i) {
        order.push_back(i);
    }
    sort(order.begin(), order.end(), better);

    vector<size_t> selected;
    for (size_t i : order) {
        bool free = true;
        for (size_t j : selected) {
            if (!apart(i, j)) {
                free = false;
                break;
            }
        }
        if (!free) {
            continue;
        }
        if (!select_greedy && !selected.empty()) {
            n_dropped_apart++;
            continue;
        }
        selected.push_back(i);
        candidates[i].selected = true;
    }
}

void SegIntervals::detect_contig(const string& contig_id, vector<Record>& records)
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

    // cumulative[i] is the number of alignments in pairs before i
    vector<uint64_t> cumulative(pairs.size() + 1, 0);
    for (size_t i = 0; i < pairs.size(); ++i) {
        cumulative[i + 1] = cumulative[i] + pairs[i].count;
    }

    // intervals with enough support, in order of start
    vector<SegInterval> candidates;
    vector<pair<size_t, size_t>> ranges;
    vector<uint64_t> libs(words);
    size_t n_starts = start_first.size() - 1;
    size_t first_near = 0;
    for (size_t si = 0; si < n_starts; ++si) {
        uint32_t start = pairs[start_first[si]].start;
        while (pairs[start_first[first_near]].start + margin < start) {
            first_near++;
        }
        for (size_t pi = start_first[si]; pi < start_first[si + 1]; ++pi) {
            uint32_t end = pairs[pi].end;
            uint32_t min_end = end > margin ? end - margin : 0;

            // pairs within the margin of both ends, as one range per near start
            uint64_t support = 0;
            ranges.clear();
            for (size_t sj = first_near; sj < n_starts && pairs[start_first[sj]].start <= start + margin; ++sj) {
                auto range_begin = pairs.begin() + start_first[sj];
                auto range_end = pairs.begin() + start_first[sj + 1];
                size_t lo = lower_bound(range_begin, range_end, min_end,
                    [](const Pair& p, uint32_t v) { return p.end < v; }) - pairs.begin();
                size_t hi = upper_bound(range_begin, range_end, end + margin,
                    [](uint32_t v, const Pair& p) { return v < p.end; }) - pairs.begin();
                support += cumulative[hi] - cumulative[lo];
                ranges.push_back({ lo, hi });
            }
            if (support < static_cast<uint64_t>(min_support)) {
                continue;
            }

            fill(libs.begin(), libs.end(), 0);
            for (const auto& range : ranges) {
                for (size_t k = range.first; k < range.second; ++k) {
                    for (size_t w = 0; w < words; ++w) {
                        libs[w] |= pair_libs[k * words + w];
                    }
                }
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

    // intervals that share more than the margin, directly or through others, form a group
    size_t group_first = 0;
    while (group_first < candidates.size()) {
        size_t group_end = group_first + 1;
        uint32_t max_end = candidates[group_first].end;
        while (group_end < candidates.size()) {
            const SegInterval& next = candidates[group_end];
            if (min(max_end, next.end) <= next.start + margin) {
                break;
            }
            max_end = max(max_end, next.end);
            group_end++;
        }

        n_groups++;
        for (size_t i = group_first; i < group_end; ++i) {
            candidates[i].group = static_cast<int>(n_groups);
        }
        select_in_group(candidates, group_first, group_end);
        group_first = group_end;
    }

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
    n_dropped_apart = 0;
    for (auto& entry : contig_records) {
        detect_contig(entry.first, entry.second);
    }

    cout << "intervals with support of " << min_support << " or more: " << intervals.size()
         << ", groups: " << n_groups
         << ", dropped apart from the selected interval of their group: " << n_dropped_apart << endl;
}
