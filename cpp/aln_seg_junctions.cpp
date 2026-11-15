#include "SegJunctions.h"
#include "alignment_store.h"
#include "Params.h"
#include <filesystem>
#include <iostream>

using namespace std;

void seg_junctions_params(const char* name, int argc, char** argv, Parameters& params)
{
    params.add_parser("ifn_aln", new ParserFilename("input ALN file"), true);
    params.add_parser("ifn_segments", new ParserFilename("segment table with segment, contig, start, end columns"), true);
    params.add_parser("ifn_flanks", new ParserFilename("flank table with segment and side columns"), true);
    params.add_parser("ifn_middles", new ParserFilename("middle table with segment, group, strand columns"), true);
    params.add_parser("odir", new ParserFilename("output directory"), true);
    params.add_parser("max_mutation_percent", new ParserDouble("maximum mutation percentage for side coverage (default 1.0)", 1.0), false);
    params.add_parser("max_adjacency_distance", new ParserInteger("maximum distance for adjacency in bp (default 200)", 200), false);
    params.add_parser("max_margin", new ParserInteger("maximum overlap between alignments to skip in bp (default 10)", 10), false);
    params.add_parser("min_indel_length", new ParserInteger("minimum indel length to include in mutation density calculations (default 3)", 3), false);
    params.add_parser("side_length", new ParserInteger("side length in bp for segment coverage analysis (default 1000)", 1000), false);
    params.add_parser("side_margin", new ParserInteger("margin in bp between segment edge and side region (default 200)", 200), false);
    params.add_parser("max_side_indel_bp", new ParserInteger("maximum total indel bp within a side region to accept coverage (default 100)", 100), false);
    params.add_parser("end_margin", new ParserInteger("margin for complete middle traversal (default 100)", 100), false);
    params.add_parser("junction_margin", new ParserInteger("margin for junction insertion/deletion detection (default 10)", 10), false);
    params.add_parser("min_event_length", new ParserInteger("minimum insertion length to report (default 100)", 100), false);

    if (argc == 1) {
        params.usage(name);
        exit(1);
    }

    params.read(argc, argv);
    params.parse();
    params.verify_mandatory();
    params.print(cout);
}

int seg_junctions_main(const char* name, int argc, char** argv)
{
    Parameters params;
    seg_junctions_params(name, argc, argv, params);

    string ifn_aln = params.get_string("ifn_aln");
    string ifn_segments = params.get_string("ifn_segments");
    string ifn_flanks = params.get_string("ifn_flanks");
    string ifn_middles = params.get_string("ifn_middles");
    string odir = params.get_string("odir");
    double max_mutation_percent = params.get_double("max_mutation_percent");
    int max_adjacency_distance = params.get_int("max_adjacency_distance");
    int max_margin = params.get_int("max_margin");
    int min_indel_length = params.get_int("min_indel_length");
    int side_length = params.get_int("side_length");
    int side_margin = params.get_int("side_margin");
    int max_side_indel_bp = params.get_int("max_side_indel_bp");
    int end_margin = params.get_int("end_margin");
    int junction_margin = params.get_int("junction_margin");
    int min_event_length = params.get_int("min_event_length");

    {
        std::error_code ec;
        std::filesystem::create_directories(odir, ec);
        if (ec) {
            cerr << "error: could not create output directory " << odir << ": " << ec.message() << endl;
            exit(1);
        }
    }

    cout << "loading alignment store: " << ifn_aln << endl;
    AlignmentStore store;
    store.load(ifn_aln);
    cout << "loaded " << store.get_read_count() << " reads and "
         << store.get_alignment_count() << " alignments" << endl;

    SegJunctions seg_junctions(store);
    seg_junctions.compute(ifn_segments, ifn_flanks, ifn_middles, odir,
                          max_mutation_percent, static_cast<uint32_t>(max_adjacency_distance),
                          static_cast<uint32_t>(max_margin), min_indel_length,
                          static_cast<uint32_t>(side_length), static_cast<uint32_t>(side_margin),
                          max_side_indel_bp, end_margin, junction_margin, min_event_length);

    cout << "seg_junctions command completed successfully" << endl;
    return 0;
}