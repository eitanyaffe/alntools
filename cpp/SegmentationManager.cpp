#include "SegmentationManager.h"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <unistd.h>

using namespace std;

SegmentationManager::SegmentationManager(const map<string, AlignmentStore>& stores,
                                       const string& ifn_contig_table,
                                       int max_margin,
                                       int min_anchor_length,
                                       int min_dangle_length,
                                       double max_anchor_mutations_percent,
                                       int min_alignment_distance,
                                       int min_breakpoint_read_support,
                                       double min_breakpoint_frequency,
                                       int min_segment_length,
                                       int max_segment_length)
    : stores(stores)
    , ifn_contig_table(ifn_contig_table)
    , max_margin(max_margin)
    , min_anchor_length(min_anchor_length)
    , min_dangle_length(min_dangle_length)
    , max_anchor_mutations_percent(max_anchor_mutations_percent)
    , min_alignment_distance(min_alignment_distance)
    , min_breakpoint_read_support(min_breakpoint_read_support)
    , min_breakpoint_frequency(min_breakpoint_frequency)
    , min_segment_length(min_segment_length)
    , max_segment_length(max_segment_length)
{
    for (const auto& entry : stores) {
        library_ids.push_back(entry.first);
    }
}

void SegmentationManager::execute()
{
    cout << "executing segmentation analysis across " << library_ids.size() << " libraries..." << endl;
    
    load_contig_table();
    detect_breakpoints_per_library();
    aggregate_breakpoints_step();
    calculate_coverage();
    filter_breakpoints();
    generate_segments();
    
    cout << "segmentation analysis completed" << endl;
}

void SegmentationManager::execute_assembly(const map<string, string>& library_files,
                                           const vector<string>& library_order,
                                           int min_interval_support,
                                           double max_interval_mutations_percent,
                                           int min_interval_length,
                                           int min_flank_length,
                                           bool weight_by_libraries,
                                           double weight_length_power,
                                           const string& tmp_dir)
{
    cout << "executing assembly-style segmentation across " << library_order.size()
         << " libraries..." << endl;
    assembly_style = true;
    library_ids = library_order;

    load_contig_table();

    SegIntervals detector(contig_lengths, max_margin, min_interval_support,
                          max_interval_mutations_percent, min_interval_length, min_flank_length,
                          min_segment_length, weight_by_libraries, weight_length_power);

    for (const string& lib_id : library_order) {
        auto it = library_files.find(lib_id);
        massert(it != library_files.end(), "library %s has no alignment file", lib_id.c_str());
        string aln_file = it->second;

        // a gzipped file is unpacked to a local file for the time it is read
        bool is_gz = aln_file.size() > 3 && aln_file.compare(aln_file.size() - 3, 3, ".gz") == 0;
        string load_file = aln_file;
        if (is_gz) {
            load_file = tmp_dir + "/alntools_segments_" + to_string(getpid()) + ".aln";
            string command = "gzip -dc '" + aln_file + "' > '" + load_file + "'";
            massert(system(command.c_str()) == 0, "could not unpack %s", aln_file.c_str());
        }

        AlignmentStore store;
        store.load(load_file, true);
        if (is_gz) {
            remove(load_file.c_str());
        }
        detector.add_library(lib_id, store);
    }

    detector.detect();
    intervals = detector.get_intervals();

    set_interval_breakpoints();
    generate_segments();

    cout << "segmentation analysis completed" << endl;
}

void SegmentationManager::set_interval_breakpoints()
{
    aggregate_breakpoints.clear();
    int breakpoint_counter = 1;
    int n_selected = 0;

    // a coordinate is the last base before the cut
    for (const SegInterval& interval : intervals) {
        if (!interval.selected) {
            continue;
        }
        n_selected++;
        if (interval.start_called) {
            AggregateBreakpoint bp("b" + to_string(breakpoint_counter++), interval.contig_id,
                                   interval.start, "interval_start");
            bp.read_support = interval.support;
            bp.frequency = 1.0;
            bp.selected = true;
            aggregate_breakpoints.push_back(bp);
        }
        if (interval.end_called) {
            AggregateBreakpoint bp("b" + to_string(breakpoint_counter++), interval.contig_id,
                                   interval.end, "interval_end");
            bp.read_support = interval.support;
            bp.frequency = 1.0;
            bp.selected = true;
            aggregate_breakpoints.push_back(bp);
        }
    }

    cout << "selected intervals: " << n_selected << ", breakpoints: "
         << aggregate_breakpoints.size() << endl;
}

// rows of a tab-delimited table with a header, holding the named columns in the given order
static void read_table_columns(const string& ifn, const vector<string>& names,
                               vector<vector<string>>& rows)
{
    ifstream file(ifn);
    massert(file.is_open(), "cannot open table %s", ifn.c_str());

    string line;
    massert(static_cast<bool>(getline(file, line)), "table %s is empty", ifn.c_str());
    vector<string> header;
    istringstream header_iss(line);
    string field;
    while (getline(header_iss, field, '\t')) {
        header.push_back(field);
    }
    vector<size_t> cols;
    for (const string& name : names) {
        auto it = find(header.begin(), header.end(), name);
        massert(it != header.end(), "column %s not found in %s", name.c_str(), ifn.c_str());
        cols.push_back(it - header.begin());
    }

    rows.clear();
    while (getline(file, line)) {
        if (line.empty()) continue;
        vector<string> fields;
        istringstream iss(line);
        while (getline(iss, field, '\t')) {
            fields.push_back(field);
        }
        vector<string> row;
        for (size_t col : cols) {
            massert(col < fields.size(), "insufficient columns in %s: %s", ifn.c_str(), line.c_str());
            row.push_back(fields[col]);
        }
        rows.push_back(row);
    }
    file.close();
}

void SegmentationManager::execute_catalog(const string& ifn_breakpoints, const string& ifn_instances)
{
    cout << "executing catalog-style segmentation..." << endl;
    catalog_style = true;

    load_contig_table();
    load_breakpoints(ifn_breakpoints);
    load_instances(ifn_instances);
    set_catalog_breakpoints();
    generate_segments();
    cout << "breakpoints from reads inside an instance, left out: " << n_reads_inside << endl;
    cout << "instance ends on a breakpoint from reads: " << n_catalog_on_reads
         << ", cut on their own: " << n_catalog_added << endl;
    assign_instance_segments();

    cout << "segmentation analysis completed" << endl;
}

void SegmentationManager::load_breakpoints(const string& ifn)
{
    cout << "loading breakpoints from " << ifn << endl;
    vector<vector<string>> rows;
    read_table_columns(ifn, {"breakpoint_id", "contig", "coord", "type", "read_support",
                             "frequency", "selected"}, rows);

    aggregate_breakpoints.clear();
    int n_selected = 0;
    for (const vector<string>& row : rows) {
        massert(contig_lengths.find(row[1]) != contig_lengths.end(),
                "contig %s of breakpoint %s is not in the contig table", row[1].c_str(), row[0].c_str());
        AggregateBreakpoint bp(row[0], row[1], static_cast<uint32_t>(stoul(row[2])), row[3]);
        bp.read_support = stoi(row[4]);
        bp.frequency = stod(row[5]);
        bp.selected = (row[6] == "T");
        n_selected += bp.selected;
        aggregate_breakpoints.push_back(bp);
    }
    cout << "loaded " << aggregate_breakpoints.size() << " breakpoints, selected: " << n_selected << endl;
}

void SegmentationManager::load_instances(const string& ifn)
{
    cout << "loading instances from " << ifn << endl;
    vector<vector<string>> rows;
    read_table_columns(ifn, {"instance", "contig", "start", "end", "element"}, rows);

    contig_instances.clear();
    for (const vector<string>& row : rows) {
        auto it = contig_lengths.find(row[1]);
        massert(it != contig_lengths.end(), "contig %s of instance %s is not in the contig table",
                row[1].c_str(), row[0].c_str());
        CatalogInstance instance;
        instance.instance_id = row[0];
        instance.contig_id = row[1];
        instance.start = static_cast<uint32_t>(stoul(row[2]));
        instance.end = static_cast<uint32_t>(stoul(row[3]));
        instance.element = row[4];
        massert(instance.start >= 1 && instance.start <= instance.end && instance.end <= it->second,
                "instance %s is outside contig %s", row[0].c_str(), row[1].c_str());
        contig_instances[row[1]].push_back(instance);
    }
    for (auto& entry : contig_instances) {
        sort(entry.second.begin(), entry.second.end(),
             [](const CatalogInstance& a, const CatalogInstance& b) { return a.start < b.start; });
    }
    cout << "loaded " << rows.size() << " instances on " << contig_instances.size() << " contigs" << endl;
}

void SegmentationManager::set_catalog_breakpoints()
{
    int breakpoint_counter = 1;

    // a coordinate is the last base before the cut; a contig end needs no breakpoint
    for (const auto& entry : contig_instances) {
        auto length_it = contig_lengths.find(entry.first);
        massert(length_it != contig_lengths.end(), "contig %s is not in the contig table", entry.first.c_str());
        uint32_t contig_length = length_it->second;
        for (const CatalogInstance& instance : entry.second) {
            if (instance.start > 1) {
                AggregateBreakpoint bp("c" + to_string(breakpoint_counter++), instance.contig_id,
                                       instance.start - 1, "catalog_start");
                bp.selected = true;
                aggregate_breakpoints.push_back(bp);
            }
            if (instance.end < contig_length) {
                AggregateBreakpoint bp("c" + to_string(breakpoint_counter++), instance.contig_id,
                                       instance.end, "catalog_end");
                bp.selected = true;
                aggregate_breakpoints.push_back(bp);
            }
        }
    }
    cout << "catalog breakpoints: " << breakpoint_counter - 1 << endl;
}

void SegmentationManager::filter_catalog_contig(const string& contig_id, uint32_t contig_length,
                                                const vector<AggregateBreakpoint*>& bps,
                                                vector<AggregateBreakpoint*>& filtered_bps)
{
    uint32_t min_length = static_cast<uint32_t>(min_segment_length);
    uint32_t margin = static_cast<uint32_t>(max_margin);
    map<uint32_t, AggregateBreakpoint*> accepted;

    vector<CatalogInstance> no_instances;
    auto instance_it = contig_instances.find(contig_id);
    const vector<CatalogInstance>& instances =
        (instance_it != contig_instances.end()) ? instance_it->second : no_instances;

    // breakpoints from reads come first, taken from left to right as in the reads style. one
    // inside an instance, more than the margin from both of its ends, is left out
    size_t index = 0;
    uint32_t cover_start = 0, cover_end = 0;
    uint32_t last_coord = 0;
    for (AggregateBreakpoint* bp : bps) {
        if (bp->type.compare(0, 7, "catalog") == 0) {
            continue;
        }
        // of the instances that start at or before the cut, the one that reaches farthest
        while (index < instances.size() && instances[index].start <= bp->coord + 1) {
            if (instances[index].end > cover_end) {
                cover_start = instances[index].start;
                cover_end = instances[index].end;
            }
            index++;
        }
        if (cover_end > bp->coord + margin && bp->coord + 1 > cover_start + margin) {
            n_reads_inside++;
            continue;
        }
        if (bp->coord - last_coord >= min_length && contig_length - bp->coord >= min_length) {
            accepted[bp->coord] = bp;
            last_coord = bp->coord;
        }
    }

    // an instance end is cut as well, unless a breakpoint from reads within the margin stands for it
    vector<AggregateBreakpoint*> added;
    for (AggregateBreakpoint* bp : bps) {
        if (bp->type.compare(0, 7, "catalog") != 0) {
            continue;
        }
        auto next_it = accepted.lower_bound(bp->coord);
        bool on_reads = (next_it != accepted.end() && next_it->first - bp->coord <= margin);
        if (!on_reads && next_it != accepted.begin()) {
            on_reads = (bp->coord - prev(next_it)->first <= margin);
        }
        if (on_reads) {
            n_catalog_on_reads++;
        } else {
            added.push_back(bp);
        }
    }
    for (AggregateBreakpoint* bp : added) {
        if (accepted.find(bp->coord) == accepted.end()) {
            accepted[bp->coord] = bp;
            n_catalog_added++;
        }
    }

    for (auto& entry : accepted) {
        entry.second->is_segment_break = true;
        filtered_bps.push_back(entry.second);
    }
}

void SegmentationManager::assign_instance_segments()
{
    // segments of each contig, in the order they were made (by start)
    map<string, vector<const Segment*>> contig_segments;
    for (const Segment& seg : segments) {
        contig_segments[seg.contig_id].push_back(&seg);
    }

    uint32_t margin = static_cast<uint32_t>(max_margin);
    int n_exact = 0, n_near = 0, n_total = 0;
    for (auto& entry : contig_instances) {
        auto seg_it = contig_segments.find(entry.first);
        massert(seg_it != contig_segments.end(), "contig %s has no segments", entry.first.c_str());
        const vector<const Segment*>& segs = seg_it->second;
        for (CatalogInstance& instance : entry.second) {
            uint32_t middle = instance.start + (instance.end - instance.start) / 2;
            auto it = upper_bound(segs.begin(), segs.end(), middle,
                                  [](uint32_t coord, const Segment* seg) { return coord < seg->start; });
            massert(it != segs.begin(), "no segment holds instance %s", instance.instance_id.c_str());
            const Segment* seg = *prev(it);
            instance.segment_id = seg->segment_id;
            instance.segment_start = seg->start;
            instance.segment_end = seg->end;
            n_total++;
            n_exact += (seg->start == instance.start && seg->end == instance.end);
            uint32_t d_start = seg->start > instance.start ? seg->start - instance.start
                                                           : instance.start - seg->start;
            uint32_t d_end = seg->end > instance.end ? seg->end - instance.end
                                                     : instance.end - seg->end;
            n_near += (d_start <= margin && d_end <= margin);
        }
    }
    cout << "instances: " << n_total << ", one segment with both ends within the margin: " << n_near
         << ", of them exact: " << n_exact << endl;
}

void SegmentationManager::load_contig_table()
{
    cout << "loading contig table from " << ifn_contig_table << endl;
    
    ifstream file(ifn_contig_table);
    if (!file.is_open()) {
        cerr << "error: cannot open contig table file " << ifn_contig_table << endl;
        exit(1);
    }
    
    string line;
    int contig_col = -1, length_col = -1;
    
    // parse header
    if (getline(file, line)) {
        istringstream header_iss(line);
        string header;
        int col_index = 0;
        while (getline(header_iss, header, '\t')) {
            if (header == "contig") {
                contig_col = col_index;
            } else if (header == "length") {
                length_col = col_index;
            }
            col_index++;
        }
        
        if (contig_col == -1) {
            cerr << "error: column 'contig' not found in " << ifn_contig_table << endl;
            exit(1);
        }
        if (length_col == -1) {
            cerr << "error: column 'length' not found in " << ifn_contig_table << endl;
            exit(1);
        }
    }
    
    // parse data rows
    contig_lengths.clear();
    while (getline(file, line)) {
        if (line.empty()) continue;
        
        istringstream iss(line);
        string field;
        vector<string> fields;
        while (getline(iss, field, '\t')) {
            fields.push_back(field);
        }
        
        if (static_cast<int>(fields.size()) <= max(contig_col, length_col)) {
            cerr << "error: insufficient columns in line: " << line << endl;
            exit(1);
        }
        
        string contig_id = fields[contig_col];
        uint32_t length = static_cast<uint32_t>(stoul(fields[length_col]));
        contig_lengths[contig_id] = length;
    }
    
    file.close();
    cout << "loaded " << contig_lengths.size() << " contigs from table" << endl;
}

void SegmentationManager::detect_breakpoints_per_library()
{
    cout << "detecting breakpoints per library..." << endl;
    
    for (const string& lib_id : library_ids) {
        cout << "--------------------------------" << endl;
        cout << "processing library: " << lib_id << endl;
        
        Segmentation detector(stores.at(lib_id), min_anchor_length,
                            min_dangle_length,
                            max_anchor_mutations_percent,
                            min_alignment_distance);
        
        vector<ReadBreakpoint>& breakpoints = lib_breakpoints[lib_id];
        detector.detect_breakpoints(lib_id, breakpoints);
        
        cout << "library " << lib_id << ": found " << breakpoints.size() << " breakpoints" << endl;
    }
}

void SegmentationManager::aggregate_breakpoints_step()
{
    cout << "aggregating breakpoints across libraries..." << endl;
    
    // collect all breakpoints from all libraries
    vector<ReadBreakpoint> all_breakpoints;
    for (const auto& entry : lib_breakpoints) {
        const vector<ReadBreakpoint>& lib_bps = entry.second;
        
        for (const ReadBreakpoint& bp : lib_bps) {
            all_breakpoints.push_back(bp);
        }
    }
    
    if (all_breakpoints.empty()) {
        cout << "no breakpoints to aggregate" << endl;
        return;
    }
    
    cout << "total breakpoints before aggregation: " << all_breakpoints.size() << endl;
    
    // sort by contig, type, coord
    sort(all_breakpoints.begin(), all_breakpoints.end(),
         [](const ReadBreakpoint& a, const ReadBreakpoint& b) {
             if (a.contig_id != b.contig_id) return a.contig_id < b.contig_id;
             if (a.type != b.type) return a.type < b.type;
             return a.coord < b.coord;
         });
    
    // cluster breakpoints within margin
    aggregate_breakpoints.clear();
    int breakpoint_counter = 1;
    
    // map to store aggregate ID for each read breakpoint
    // key: lib_id + read_id + contig_id + coord + type (as string)
    map<string, string> read_bp_to_agg_id;
    
    size_t i = 0;
    while (i < all_breakpoints.size()) {
        const ReadBreakpoint& first_bp = all_breakpoints[i];
        
        // collect all breakpoints within margin
        vector<ReadBreakpoint> cluster;
        cluster.push_back(first_bp);
        
        size_t j = i + 1;
        while (j < all_breakpoints.size()) {
            const ReadBreakpoint& next_bp = all_breakpoints[j];
            
            if (next_bp.contig_id != first_bp.contig_id || 
                next_bp.type != first_bp.type) {
                break;
            }
            
            int32_t coord_diff = abs(static_cast<int32_t>(next_bp.coord) - 
                                    static_cast<int32_t>(first_bp.coord));
            if (coord_diff > max_margin) {
                break;
            }
            
            cluster.push_back(next_bp);
            j++;
        }
        
        // find coord with most support (mode of coords)
        map<uint32_t, int> coord_counts;
        for (const ReadBreakpoint& bp : cluster) {
            coord_counts[bp.coord]++;
        }
        
        uint32_t best_coord = first_bp.coord;
        int max_count = 0;
        for (const auto& entry : coord_counts) {
            if (entry.second > max_count) {
                max_count = entry.second;
                best_coord = entry.first;
            }
        }
        
        // create aggregate breakpoint
        string bp_id = "b" + to_string(breakpoint_counter++);
        AggregateBreakpoint agg_bp(bp_id, first_bp.contig_id, best_coord, first_bp.type);
        agg_bp.read_support = cluster.size();
        
        // count support per library and map read breakpoints to aggregate ID
        for (const ReadBreakpoint& bp : cluster) {
            agg_bp.lib_support[bp.lib_id]++;
            string key = bp.lib_id + "\t" + bp.read_id + "\t" + bp.contig_id + "\t" + 
                        to_string(bp.coord) + "\t" + bp.type;
            read_bp_to_agg_id[key] = bp_id;
        }
        
        aggregate_breakpoints.push_back(agg_bp);
        i = j;
    }
    
    // update original read breakpoints with aggregate IDs
    for (auto& entry : lib_breakpoints) {
        vector<ReadBreakpoint>& lib_bps = entry.second;
        for (ReadBreakpoint& bp : lib_bps) {
            string key = bp.lib_id + "\t" + bp.read_id + "\t" + bp.contig_id + "\t" + 
                        to_string(bp.coord) + "\t" + bp.type;
            auto it = read_bp_to_agg_id.find(key);
            if (it != read_bp_to_agg_id.end()) {
                bp.aggregate_breakpoint_id = it->second;
            }
        }
    }
    
    cout << "created " << aggregate_breakpoints.size() << " aggregated breakpoints" << endl;
}

void SegmentationManager::calculate_coverage()
{
    cout << "calculating coverage for breakpoints..." << endl;
    
    for (AggregateBreakpoint& bp : aggregate_breakpoints) {
        int total_coverage = 0;
        
        for (const string& lib_id : library_ids) {
            int lib_cov = calculate_breakpoint_coverage(bp, lib_id);
            bp.lib_coverage[lib_id] = lib_cov;
            total_coverage += lib_cov;
        }
        
        // calculate frequency
        if (total_coverage > 0) {
            bp.frequency = static_cast<double>(bp.read_support) / static_cast<double>(total_coverage);
        } else {
            bp.frequency = 0.0;
        }
    }
    
    cout << "coverage calculation completed" << endl;
}

int SegmentationManager::calculate_breakpoint_coverage(const AggregateBreakpoint& bp, 
                                                      const string& lib_id) const
{
    const AlignmentStore& store = stores.at(lib_id);
    
    if (!store.has_contig_id(bp.contig_id)) {
        return 0;
    }
    
    // create interval around breakpoint coordinate
    uint32_t coord_0based = bp.coord > 0 ? bp.coord - 1 : 0;
    Interval interval(bp.contig_id, coord_0based, coord_0based + 1);
    
    auto alignments = store.get_alignments_intersecting_interval(interval);
    
    // collect unique read IDs that pass mutation filter
    set<string> reads;
    
    for (const auto& alignment_ref : alignments) {
        const Alignment& aln = alignment_ref.get();
        
        uint32_t alignment_length = aln.read_end - aln.read_start;
        double mutation_percent = (static_cast<double>(aln.get_mutation_count()) / 
            static_cast<double>(alignment_length)) * 100.0;
        
        if (mutation_percent <= max_anchor_mutations_percent) {
            string read_id = store.get_read_id(aln.read_index);
            reads.insert(read_id);
        }
    }
    
    return static_cast<int>(reads.size());
}

void SegmentationManager::filter_breakpoints()
{
    cout << "filtering breakpoints..." << endl;
    
    int selected_count = 0;
    int selected_global = 0;
    int selected_per_lib = 0;
    
    for (AggregateBreakpoint& bp : aggregate_breakpoints) {
        bool passes_global = (bp.read_support >= min_breakpoint_read_support && 
                             bp.frequency >= min_breakpoint_frequency);
        
        // check per-library thresholds
        bool passes_per_lib = false;
        for (const string& lib_id : library_ids) {
            auto support_it = bp.lib_support.find(lib_id);
            auto coverage_it = bp.lib_coverage.find(lib_id);
            
            if (support_it == bp.lib_support.end() || coverage_it == bp.lib_coverage.end()) {
                continue;
            }
            
            int lib_support = support_it->second;
            int lib_coverage = coverage_it->second;
            
            if (lib_coverage == 0) {
                continue;
            }
            
            double lib_frequency = static_cast<double>(lib_support) / static_cast<double>(lib_coverage);
            
            if (lib_support >= min_breakpoint_read_support && 
                lib_frequency >= min_breakpoint_frequency) {
                passes_per_lib = true;
                break;
            }
        }
        
        if (passes_global || passes_per_lib) {
            bp.selected = true;
            selected_count++;
            if (passes_global) selected_global++;
            if (passes_per_lib) selected_per_lib++;
        } else {
            bp.selected = false;
        }
    }
    
    cout << "selected " << selected_count << " / " << aggregate_breakpoints.size() 
         << " breakpoints" << endl;
    cout << "  (global threshold: " << selected_global << ", per-library threshold: " 
         << selected_per_lib << ")" << endl;
}

void SegmentationManager::add_artificial_coords(vector<uint32_t>& coords, uint32_t contig_length)
{
    // skip splitting if max_segment_length is 0
    if (max_segment_length == 0) {
        return;
    }
    
    vector<uint32_t> augmented_coords;
    
    // handle gap from contig start to first coordinate
    uint32_t prev_coord = 1;
    
    for (uint32_t coord : coords) {
        uint32_t gap_length = coord - prev_coord;
        
        // check if gap requires splitting
        if (gap_length > static_cast<uint32_t>(max_segment_length)) {
            // calculate number of segments needed
            int num_segments = static_cast<int>((gap_length + max_segment_length - 1) / max_segment_length);
            
            // calculate even segment size
            double segment_size = static_cast<double>(gap_length) / num_segments;
            
            // add artificial breakpoints
            for (int i = 1; i < num_segments; ++i) {
                uint32_t artificial_coord = prev_coord + static_cast<uint32_t>(i * segment_size);
                augmented_coords.push_back(artificial_coord);
            }
        }
        
        augmented_coords.push_back(coord);
        prev_coord = coord;
    }
    
    // handle gap from last coordinate to contig end
    uint32_t last_coord = coords.empty() ? 1 : coords.back();
    uint32_t final_gap = contig_length - last_coord;
    
    if (final_gap > static_cast<uint32_t>(max_segment_length)) {
        int num_segments = static_cast<int>((final_gap + max_segment_length - 1) / max_segment_length);
        double segment_size = static_cast<double>(final_gap) / num_segments;
        
        for (int i = 1; i < num_segments; ++i) {
            uint32_t artificial_coord = last_coord + static_cast<uint32_t>(i * segment_size);
            augmented_coords.push_back(artificial_coord);
        }
    }
    
    coords = augmented_coords;
}

void SegmentationManager::create_segments_from_coords(const vector<uint32_t>& coords,
                                                      const map<uint32_t, string>& coord_to_bp_id,
                                                      const string& contig_id,
                                                      uint32_t contig_length,
                                                      int& segment_counter)
{
    if (coords.empty()) {
        // no breakpoints, create single segment for entire contig
        string seg_id = "s" + to_string(segment_counter++);
        Segment seg(seg_id, contig_id, 1, contig_length, "", "");
        segments.push_back(seg);
        return;
    }
    
    // create segment from start to first coordinate
    if (coords[0] > 1) {
        string seg_id = "s" + to_string(segment_counter++);
        // end breakpoint is at coords[0]
        string end_bp_id = "";
        auto end_it = coord_to_bp_id.find(coords[0]);
        if (end_it != coord_to_bp_id.end()) {
            end_bp_id = end_it->second;
        }
        Segment seg(seg_id, contig_id, 1, coords[0], "", end_bp_id);
        segments.push_back(seg);
    }
    
    // create segments between consecutive coordinates
    for (size_t i = 0; i + 1 < coords.size(); ++i) {
        if (coords[i] == coords[i + 1]) {
            continue;
        }
        string seg_id = "s" + to_string(segment_counter++);
        uint32_t seg_start = coords[i] + 1;
        uint32_t seg_end = coords[i + 1];
        // start breakpoint is at coords[i], end breakpoint is at coords[i+1]
        string start_bp_id = "";
        auto start_it = coord_to_bp_id.find(coords[i]);
        if (start_it != coord_to_bp_id.end()) {
            start_bp_id = start_it->second;
        }
        string end_bp_id = "";
        auto end_it = coord_to_bp_id.find(coords[i + 1]);
        if (end_it != coord_to_bp_id.end()) {
            end_bp_id = end_it->second;
        }
        Segment seg(seg_id, contig_id, seg_start, seg_end, start_bp_id, end_bp_id);
        segments.push_back(seg);
    }
    
    // create segment from last coordinate to end
    if (coords.back() < contig_length) {
        string seg_id = "s" + to_string(segment_counter++);
        uint32_t seg_start = coords.back() + 1;
        // start breakpoint is at coords.back()
        string start_bp_id = "";
        auto start_it = coord_to_bp_id.find(coords.back());
        if (start_it != coord_to_bp_id.end()) {
            start_bp_id = start_it->second;
        }
        Segment seg(seg_id, contig_id, seg_start, contig_length, start_bp_id, "");
        segments.push_back(seg);
    }
}

void SegmentationManager::generate_segments()
{
    cout << "generating segments..." << endl;
    
    segments.clear();
    
    // get all selected breakpoints
    vector<AggregateBreakpoint*> selected_bps;
    for (AggregateBreakpoint& bp : aggregate_breakpoints) {
        if (bp.selected) {
            selected_bps.push_back(&bp);
        }
    }
    
    // group selected breakpoints by contig
    map<string, vector<AggregateBreakpoint*>> contig_breakpoints;
    for (AggregateBreakpoint* bp : selected_bps) {
        contig_breakpoints[bp->contig_id].push_back(bp);
    }
    
    int segment_counter = 1;
    
    // process each contig from loaded contig table
    for (const auto& entry : contig_lengths) {
        const string& contig_id = entry.first;
        uint32_t contig_length = entry.second;
        
        // check if this contig has selected breakpoints
        auto bp_it = contig_breakpoints.find(contig_id);
        
        if (bp_it == contig_breakpoints.end()) {
            // no selected breakpoints for this contig - create single segment
            string seg_id = "s" + to_string(segment_counter++);
            Segment seg(seg_id, contig_id, 1, contig_length, "", "");
            segments.push_back(seg);
            continue;
        }
        
        // contig has selected breakpoints - process them
        vector<AggregateBreakpoint*>& bps = bp_it->second;
        
        // sort by coordinate
        sort(bps.begin(), bps.end(),
             [](const AggregateBreakpoint* a, const AggregateBreakpoint* b) {
                 return a->coord < b->coord;
             });
        
        // filter breakpoints based on min_segment_length
        vector<AggregateBreakpoint*> filtered_bps;
        uint32_t last_accepted_coord = 0;
        
        for (AggregateBreakpoint* bp : bps) {
            if (catalog_style) {
                break;
            }
            uint32_t segment_length = bp->coord - last_accepted_coord;
            
            if (segment_length >= static_cast<uint32_t>(min_segment_length)) {
                // check that this breakpoint also leaves enough space to contig end
                uint32_t remaining_length = contig_length - bp->coord;
                
                if (remaining_length >= static_cast<uint32_t>(min_segment_length)) {
                    filtered_bps.push_back(bp);
                    bp->is_segment_break = true;
                    last_accepted_coord = bp->coord;
                }
            }
        }
        if (catalog_style) {
            filter_catalog_contig(contig_id, contig_length, bps, filtered_bps);
        }
        
        // extract coordinates from filtered breakpoints and create coordinate-to-breakpoint-ID mapping
        vector<uint32_t> coords;
        map<uint32_t, string> coord_to_bp_id;
        coords.reserve(filtered_bps.size());
        for (const AggregateBreakpoint* bp : filtered_bps) {
            coords.push_back(bp->coord);
            coord_to_bp_id[bp->coord] = bp->breakpoint_id;
        }
        
        // add artificial coordinates where gaps exceed max_segment_length
        add_artificial_coords(coords, contig_length);
        
        // create segments from all coordinates (artificial coordinates won't be in coord_to_bp_id map)
        create_segments_from_coords(coords, coord_to_bp_id, contig_id, contig_length, segment_counter);
    }
    
    // report segments shorter than threshold
    int short_segments = 0;
    uint32_t min_length = UINT32_MAX;
    
    for (const Segment& seg : segments) {
        if (seg.length < static_cast<uint32_t>(min_segment_length)) {
            short_segments++;
            if (seg.length < min_length) {
                min_length = seg.length;
            }
        }
    }
    
    cout << "generated " << segments.size() << " segments" << endl;
    
    if (short_segments > 0) {
        cout << "warning: " << short_segments << " segments are shorter than min_segment_length (" 
             << min_segment_length << " bp), minimum length: " << min_length << " bp" << endl;
    }
}

void SegmentationManager::write_to_csv(const string& odir)
{
    cout << "writing output files to directory: " << odir << endl;
    
    // read-level tables exist only when breakpoints come from reads
    if (assembly_style) {
        write_intervals_file(odir);
    } else if (catalog_style) {
        write_instance_segments_file(odir);
    } else {
        write_read_breakpoints_file(odir);
        write_support_matrix_file(odir);
        write_coverage_matrix_file(odir);
    }
    write_aggregate_breakpoints_file(odir);
    write_segments_file(odir);
    
    cout << "output files written" << endl;
}

void SegmentationManager::write_read_breakpoints_file(const string& odir)
{
    string filename = odir + "/read_breakpoints.txt";
    ofstream file;
    safe_open_file_for_writing(filename, file);
    
    // header
    file << "lib_id\tread_id\tcontig\tcoord\ttype\tanchor_length\tanchor_mutations\taggregate_breakpoint_id" << endl;
    
    // write all read breakpoints
    for (const auto& entry : lib_breakpoints) {
        const vector<ReadBreakpoint>& breakpoints = entry.second;
        
        for (const ReadBreakpoint& bp : breakpoints) {
            file << bp.lib_id << "\t"
                 << bp.read_id << "\t"
                 << bp.contig_id << "\t"
                 << bp.coord << "\t"
                 << bp.type << "\t"
                 << bp.anchor_length << "\t"
                 << bp.anchor_mutations << "\t"
                 << bp.aggregate_breakpoint_id << endl;
        }
    }
    
    file.close();
    cout << "wrote " << filename << endl;
}

void SegmentationManager::write_aggregate_breakpoints_file(const string& odir)
{
    string filename = odir + "/breakpoints.txt";
    ofstream file;
    safe_open_file_for_writing(filename, file);
    
    // header
    file << "breakpoint_id\tcontig\tcoord\ttype\tread_support\tfrequency\tselected\tis_segment_break" << endl;
    
    for (const AggregateBreakpoint& bp : aggregate_breakpoints) {
        file << bp.breakpoint_id << "\t"
             << bp.contig_id << "\t"
             << bp.coord << "\t"
             << bp.type << "\t"
             << bp.read_support << "\t"
             << fixed << setprecision(4) << bp.frequency << "\t"
             << (bp.selected ? "T" : "F") << "\t"
             << (bp.is_segment_break ? "T" : "F") << endl;
    }
    
    file.close();
    cout << "wrote " << filename << endl;
}

void SegmentationManager::write_support_matrix_file(const string& odir)
{
    string filename = odir + "/breakpoints_support.txt";
    ofstream file;
    safe_open_file_for_writing(filename, file);
    
    // header
    file << "breakpoint_id";
    for (const string& lib_id : library_ids) {
        file << "\t" << lib_id;
    }
    file << endl;
    
    // data rows
    for (const AggregateBreakpoint& bp : aggregate_breakpoints) {
        file << bp.breakpoint_id;
        for (const string& lib_id : library_ids) {
            auto it = bp.lib_support.find(lib_id);
            int count = (it != bp.lib_support.end()) ? it->second : 0;
            file << "\t" << count;
        }
        file << endl;
    }
    
    file.close();
    cout << "wrote " << filename << endl;
}

void SegmentationManager::write_coverage_matrix_file(const string& odir)
{
    string filename = odir + "/breakpoints_coverage.txt";
    ofstream file;
    safe_open_file_for_writing(filename, file);
    
    // header
    file << "breakpoint_id";
    for (const string& lib_id : library_ids) {
        file << "\t" << lib_id;
    }
    file << endl;
    
    // data rows
    for (const AggregateBreakpoint& bp : aggregate_breakpoints) {
        file << bp.breakpoint_id;
        for (const string& lib_id : library_ids) {
            auto it = bp.lib_coverage.find(lib_id);
            int count = (it != bp.lib_coverage.end()) ? it->second : 0;
            file << "\t" << count;
        }
        file << endl;
    }
    
    file.close();
    cout << "wrote " << filename << endl;
}

void SegmentationManager::write_intervals_file(const string& odir)
{
    string filename = odir + "/intervals.txt";
    ofstream file;
    safe_open_file_for_writing(filename, file);

    file << "interval\tcontig\tstart\tend\tlength\tsupport\tlibraries\tweight\tselected"
         << "\tstart_called\tend_called\tkept_start\tkept_end" << endl;

    // coordinates are 1-based and inclusive, as in the segment table
    for (const SegInterval& interval : intervals) {
        file << interval.interval_id << "\t"
             << interval.contig_id << "\t"
             << interval.start + 1 << "\t"
             << interval.end << "\t"
             << interval.end - interval.start << "\t"
             << interval.support << "\t"
             << interval.lib_count << "\t"
             << interval.weight << "\t"
             << (interval.selected ? "T" : "F") << "\t"
             << (interval.start_called ? "T" : "F") << "\t"
             << (interval.end_called ? "T" : "F") << "\t";
        if (interval.selected) {
            file << interval.kept_start + 1 << "\t" << interval.kept_end << endl;
        } else {
            file << "NA\tNA" << endl;
        }
    }

    file.close();
    cout << "wrote " << filename << endl;
}

void SegmentationManager::write_instance_segments_file(const string& odir)
{
    string filename = odir + "/instance_segments.txt";
    ofstream file;
    safe_open_file_for_writing(filename, file);

    file << "instance\telement\tcontig\tstart\tend\tsegment\tsegment_start\tsegment_end" << endl;

    for (const auto& entry : contig_instances) {
        for (const CatalogInstance& instance : entry.second) {
            file << instance.instance_id << "\t"
                 << instance.element << "\t"
                 << instance.contig_id << "\t"
                 << instance.start << "\t"
                 << instance.end << "\t"
                 << instance.segment_id << "\t"
                 << instance.segment_start << "\t"
                 << instance.segment_end << endl;
        }
    }

    file.close();
    cout << "wrote " << filename << endl;
}

void SegmentationManager::write_segments_file(const string& odir)
{
    string filename = odir + "/segments.txt";
    ofstream file;
    safe_open_file_for_writing(filename, file);
    
    // header
    file << "segment\tcontig\tstart\tend\tlength\tstart_breakpoint_id\tend_breakpoint_id" << endl;
    
    for (const Segment& seg : segments) {
        file << seg.segment_id << "\t"
             << seg.contig_id << "\t"
             << seg.start << "\t"
             << seg.end << "\t"
             << seg.length << "\t"
             << seg.start_breakpoint_id << "\t"
             << seg.end_breakpoint_id << endl;
    }
    
    file.close();
    cout << "wrote " << filename << endl;
}

