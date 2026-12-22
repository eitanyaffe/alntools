#ifndef SEGMENTATION_MANAGER_H
#define SEGMENTATION_MANAGER_H

#include "alignment_store.h"
#include "Segmentation.h"
#include "SegIntervals.h"
#include <map>
#include <string>
#include <vector>

// structure to represent an aggregated breakpoint
struct AggregateBreakpoint {
    std::string breakpoint_id;
    std::string contig_id;
    uint32_t coord;
    std::string type;
    int read_support;
    double frequency;
    bool selected;
    bool is_segment_break;
    std::map<std::string, int> lib_support;
    std::map<std::string, int> lib_coverage;
    
    AggregateBreakpoint(const std::string& id = "", const std::string& contig = "",
                       uint32_t coord = 0, const std::string& type = "")
        : breakpoint_id(id), contig_id(contig), coord(coord), type(type),
          read_support(0), frequency(0.0), selected(false), is_segment_break(false) {}
};

// structure to represent a segment
struct Segment {
    std::string segment_id;
    std::string contig_id;
    uint32_t start;
    uint32_t end;
    uint32_t length;
    std::string start_breakpoint_id;
    std::string end_breakpoint_id;
    
    Segment(const std::string& id = "", const std::string& contig = "",
           uint32_t start = 0, uint32_t end = 0,
           const std::string& start_bp_id = "", const std::string& end_bp_id = "")
        : segment_id(id), contig_id(contig), start(start), end(end),
          length(end >= start ? end - start + 1 : 0), start_breakpoint_id(start_bp_id), end_breakpoint_id(end_bp_id) {}
};

// an occurrence of a catalog element on a contig; coordinates are 1-based and inclusive
struct CatalogInstance {
    std::string instance_id;
    std::string contig_id;
    uint32_t start;
    uint32_t end;
    std::string element;
    // the base segment that holds the middle of the instance; the instance is used if it lies
    // within that segment, and is then cut at cut_start and cut_end
    std::string base_segment_id;
    bool used;
    uint32_t cut_start;
    uint32_t cut_end;
    // the segment that holds the middle of the instance
    std::string segment_id;
    uint32_t segment_start;
    uint32_t segment_end;

    CatalogInstance() : start(0), end(0), used(false), cut_start(0), cut_end(0),
                        segment_start(0), segment_end(0) {}
};

// a segment of the earlier reads-style run; catalog style cuts only inside these
struct BaseSegment {
    std::string segment_id;
    uint32_t start;
    uint32_t end;
};

// a segment with the base segment that contains it
struct SegmentMapRow {
    std::string segment_id;
    std::string base_segment_id;
    std::string type;
    std::string instance_id;
    std::string element;
};

// main segmentation manager class
class SegmentationManager {
private:
    const std::map<std::string, AlignmentStore>& stores;
    std::vector<std::string> library_ids;
    
    // contig table
    std::string ifn_contig_table;
    std::map<std::string, uint32_t> contig_lengths;
    
    // parameters
    int max_margin;
    int min_anchor_length;
    int min_dangle_length;
    double max_anchor_mutations_percent;
    int min_alignment_distance;
    int min_breakpoint_read_support;
    double min_breakpoint_frequency;
    int min_segment_length;
    int max_segment_length;
    
    // results
    std::map<std::string, std::vector<ReadBreakpoint>> lib_breakpoints;
    std::vector<AggregateBreakpoint> aggregate_breakpoints;
    std::vector<Segment> segments;

    // assembly style: intervals found from alignments of contigs, and whether the style is on
    std::vector<SegInterval> intervals;
    bool assembly_style = false;

    // prefix of the segment identifiers
    std::string segment_prefix = "s";

    // catalog style: base segments and instances, by contig and sorted by start
    std::map<std::string, std::vector<BaseSegment>> contig_base_segments;
    std::map<std::string, std::vector<CatalogInstance>> contig_instances;
    std::vector<SegmentMapRow> segment_map;
    bool catalog_style = false;
    int n_catalog_added = 0;

public:
    SegmentationManager(const std::map<std::string, AlignmentStore>& stores,
                       const std::string& ifn_contig_table,
                       int max_margin = 20,
                       int min_anchor_length = 1000,
                       int min_dangle_length = 1000,
                       double max_anchor_mutations_percent = 0.001,
                       int min_alignment_distance = 200,
                       int min_breakpoint_read_support = 2,
                       double min_breakpoint_frequency = 0.2,
                       int min_segment_length = 200,
                       int max_segment_length = 0);
    
    // main execution function
    void execute();

    // assembly style: each library holds contigs of an assembly aligned to the contigs; libraries
    // are loaded one at a time, and the ends of the selected intervals are the breakpoints
    void execute_assembly(const std::map<std::string, std::string>& library_files,
                          const std::vector<std::string>& library_order,
                          int min_interval_support,
                          double max_interval_mutations_percent,
                          int min_interval_length,
                          int min_flank_length,
                          bool weight_by_libraries,
                          double weight_length_power,
                          const std::string& tmp_dir);
    
    void set_segment_prefix(const std::string& prefix) { segment_prefix = prefix; }

    // catalog style: the segments of an earlier reads-style run (base segments) are kept as
    // they are. an instance that lies within one base segment is cut out of it; an instance
    // end within max_margin of an end of the base segment is that end
    void execute_catalog(const std::string& ifn_breakpoints, const std::string& ifn_instances,
                         const std::string& ifn_base_segments);

    // output functions
    void write_to_csv(const std::string& odir);
    
    // getters for results
    const std::map<std::string, std::vector<ReadBreakpoint>>& get_lib_breakpoints() const { 
        return lib_breakpoints; 
    }
    const std::vector<AggregateBreakpoint>& get_aggregate_breakpoints() const { 
        return aggregate_breakpoints; 
    }
    const std::vector<Segment>& get_segments() const { 
        return segments; 
    }

private:
    // workflow steps
    void load_contig_table();
    void detect_breakpoints_per_library();
    void aggregate_breakpoints_step();
    void calculate_coverage();
    void filter_breakpoints();
    void generate_segments();
    
    // helper functions
    void cluster_breakpoints(std::vector<ReadBreakpoint>& all_breakpoints);
    int calculate_breakpoint_coverage(const AggregateBreakpoint& bp, const std::string& lib_id) const;
    
    // segment generation helpers
    void add_artificial_coords(std::vector<uint32_t>& coords, uint32_t contig_length);
    void create_segments_from_coords(const std::vector<uint32_t>& coords, 
                                     const std::map<uint32_t, std::string>& coord_to_bp_id,
                                     const std::string& contig_id,
                                     uint32_t contig_length,
                                     int& segment_counter);
    
    // output file writers
    void write_read_breakpoints_file(const std::string& odir);
    void write_aggregate_breakpoints_file(const std::string& odir);
    void write_support_matrix_file(const std::string& odir);
    void write_coverage_matrix_file(const std::string& odir);
    void write_segments_file(const std::string& odir);
    void write_intervals_file(const std::string& odir);

    // breakpoints at the interval ends that were called
    void set_interval_breakpoints();

    // catalog style
    void load_breakpoints(const std::string& ifn);
    void load_instances(const std::string& ifn);
    void load_base_segments(const std::string& ifn);
    void place_instances();
    void set_catalog_breakpoints();
    void filter_catalog_contig(const std::string& contig_id, uint32_t contig_length,
                               const std::vector<AggregateBreakpoint*>& bps,
                               std::vector<AggregateBreakpoint*>& filtered_bps);
    void assign_instance_segments();
    void build_segment_map();
    void write_instance_segments_file(const std::string& odir);
    void write_segment_map_file(const std::string& odir);
};

#endif // SEGMENTATION_MANAGER_H

