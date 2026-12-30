//
// Created by Patrick Flege on 23/07/2025.
//

#include "load/load_annotated_graph.hpp"
#include <filesystem>
#include <iostream>

#include "load/load_graph.hpp"
#include "graph_glue.hpp"

#include "DeBruijnGraphWrapper.h"
#include "SequenceRetriever.h"
#include "graph/annotated_dbg.hpp"
#include "graph/representation/succinct/dbg_succinct.hpp"

#include <spdlog/sinks/stdout_color_sinks.h>

#include "common/logger.hpp"
#include "common/algorithms.hpp"
#include "cli/config/config.hpp"
#include "cli/build.hpp"
#include "cli/annotate.hpp"
#include "cli/align.hpp"
#include "cli/transform_annotation.hpp"
#include "external/KmerClassifier.hpp"
#include "external/ReadMapper.h"

#include <chrono>
#include <ranges>

using namespace mtg::graph;
namespace fs = std::filesystem;
using namespace std;
using node_index = SequenceGraph::node_index;
extern "C"{
    unsigned long get_maximum_kmer_frequency(char * database_path) {

        auto start_time = std::chrono::high_resolution_clock::now();
        std::cout << "get_maximum_kmer_frequency in C++!" << std::endl;
        std::string data_path = std::string(database_path);
        graph_glue glue = graph_glue(0, NULL);

        long maximum_freq_par  = glue.calculate_maximum_kmer_frequency_parallel(database_path);
        auto end_time_parallel = std::chrono::high_resolution_clock::now();
        auto time_parallel = end_time_parallel - start_time;

        //start_time = std::chrono::high_resolution_clock::now();
        //long maximum_freq_ser  = glue.calculate_maximum_kmer_frequency(database_path);

        //auto end_time_serial  = std::chrono::high_resolution_clock::now();
        //auto time_ser = end_time_serial - start_time;

        std::cout << "Parallel result:" << time_parallel.count() << std::endl;
        //std::cout << "Serial result:" << time_ser.count() << std::endl;

        //bool same_freqs = maximum_freq_par == maximum_freq_ser;
        //std::cout << "Frequencies the same? " << same_freqs << boolalpha << std::endl;

        return maximum_freq_par;
    }
}

extern "C"{
    __attribute__((visibility("default")))
    __attribute__((used))
    int get_very_special_secret_message() {
        graph_glue glue = graph_glue(0, NULL);
        glue.load_dbg();
        return 42;
    }
}

extern "C"{
    __attribute__((visibility("default")))
    __attribute__((used))
    int receive_and_return_double_secret_message(const int x) {
        int y = 2*x;
        return y;
    }
}

struct HitsPerSequence {
    int* hitsPerSequence;
    int* sequenceOffsets;
    HitsPerSequence() = default;
    explicit HitsPerSequence(int* arr, int* offsets ) { hitsPerSequence = arr; sequenceOffsets = offsets; };
};

extern "C"{
    HitsPerSequence* retrieve_hits_for_genome(char * database, char * genome_name, int* sequence_lengths, int no_of_sequences, char * read) {
        // for (int i = 0; i < no_of_sequences; i++) {
        //     //std::cout << sequence_lengths[i] << std::endl;
        // }
        graph_glue glue = graph_glue(0, NULL);
        static std::shared_ptr<AnnotatedDBG> graph = glue.load_coord_dbg(database);
        HitsPerSequence* results = new HitsPerSequence();
        glue.do_pantools_work(genome_name, sequence_lengths, no_of_sequences, results, read, graph);

        return results;
    }

    struct SequenceInfo {
        int** seqLengths;
        int* seqsPerGenome;
    };

    struct HitsPerGenomes {
        int* hitFreqPerGenome{};
        HitsPerSequence* hitsPerSequence{};
    };


    NativeStructures::HitsPerGenomes* retrieve_hits_for_genome_all(char * database, int* seqsPerGenome,
                                                  int* seqLengths,  char * read) {

        graph_glue glue = graph_glue(0, NULL);
        static std::shared_ptr<AnnotatedDBG> graph = glue.load_coord_dbg(database);
        auto wrapper = DeBruijnGraphWrapper(*graph);

        ReadMapper read_mapper(wrapper);

        //td::cout << seqLengths << std::endl;
        read_mapper.initialize_all_fields(seqLengths, seqsPerGenome);
        read_mapper.set_read(std::string_view{read});

        read_mapper.read_mapping_forward_col();
        read_mapper.read_mapping_backward_col();

        //read_mapper.read_mapping_forward();
        //read_mapper.read_mapping_backward();

        NativeStructures::HitsPerGenomes* hitsPerGenome {read_mapper.transform_to_native_output()};
        //std::cout << "Address when calling: " << hitsPerGenome << std::endl;
        return hitsPerGenome;
    }

    void free_hits(HitsPerSequence* hits, int size_of_array) {
        for (int i = 0; i < size_of_array; i++) {
            delete hits[i].hitsPerSequence;
            delete hits[i].sequenceOffsets;
        }
        delete[] hits;
    }

    void free_hits_pangenome(NativeStructures::HitsPerGenomes* hit) {
        //std::cout << "free_hits_pangenome called" << std::endl;
        //std::cout << "Address: " << hit << std::endl;
        //std::cout.flush();
        delete hit;
        //std::cout << "DONE with it! "<< std::endl;
    }
}

extern "C"{
    const char * retrieve_sequence_for_coordinates_with_anchor(char * anchor_sequence, long anchor_position, char * genome_name, long start, long end) {
        graph_glue glue = graph_glue(0, NULL);
        static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg();
        AnnotatedDBG* graph_ptr = graph.get();
        DeBruijnGraphWrapper wrapper(*graph_ptr);// =  new DeBruijnGraphWrapper(*graph_ptr);
        SequenceRetriever retriever(wrapper);
        retriever.setGenome(genome_name);
        retriever.setAnchorPosition(anchor_position);
        retriever.setSequenceStart(start);
        retriever.setSequenceEnd(end);

        uint64_t start_id = retriever.retrieveAnchorId(anchor_sequence);
        uint64_t end_id = retriever.retrieveStartId(start_id);

        //std::cout << "END_ID: " << end_id << std::endl;
        std::string seq_end_id = graph_ptr->get_graph().get_node_sequence(end_id);
        //std::cout << "Sequence end ID: " << seq_end_id << std::endl;

        std::string retrieved_sequence = retriever.retrieveRegionForRange(end_id);
        std::cout << "Retrieved sequence: " << retrieved_sequence << std::endl;

        char * c_str_retrieved_sequence = (char*)malloc(retrieved_sequence.length() + 1);
        std::strcpy(c_str_retrieved_sequence, retrieved_sequence.c_str());
        return c_str_retrieved_sequence;
    }

}





extern "C"{
    __attribute__((visibility("default")))
    __attribute__((used))
    const char *  retrieve_sequence_for_coordinates(char * genome_name, long start, long end) {
        // graph_glue glue = graph_glue(0, NULL);
        // static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg();
        // std::string seq = graph->get_sequence_for_coords(genome_name, start, end);
        // std::cout << "Checking genome: " << std::endl;
        // std::cout << genome_name << std::endl;
        // char * result = (char*)malloc(seq.length() + 1);
        // std::strcpy(result, seq.c_str());
        return "r";
    }
}

extern "C"{
    void construct_graph_from_pantools() {

        /*

        build
-v
-p
4
-k
19
-o
graph
../pecto_dickeya_input/genomes/GCF_000147055.1_ASM14705v1_genomic.fasta
../pecto_dickeya_input/genomes/GCF_000803215.1_ASM80321v1_genomic.fasta
../pecto_dickeya_input/genomes/GCF_000808115.1_ASM80811v1_genomic.fasta
../pecto_dickeya_input/genomes/GCF_000808375.1_ASM80837v1_genomic.fasta
../pecto_dickeya_input/genomes/GCF_002904195.1_ASM290419v1_genomic.fasta
../pecto_dickeya_input/genomes/GCF_003595035.1_ASM359503v1_genomic.fasta
         */
        int argc = 14;
        char** argv = (char**)malloc(argc * sizeof(const char*));
        argv[0] = (char *) "/Users/patrick_flege/git/metagraph/metagraph/cmake-build-debug/metagraph_DNA5";
        argv[1] = (char *)"build";
        argv[2] = (char *)"-v";
        argv[3] = (char *)"-p";
        argv[4] = (char *)"4";
        argv[5] = (char *) "-k";
        argv[6] = (char *)"19";
        argv[7] = (char *)"-o";
        argv[8] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_output/graph_ara";
        argv[9] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_028009825.2_Col-CC_genomic.fna";
        argv[10] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_051624255.1_T8_assembly_genomic.fna";
        argv[11] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_051624265.1_F8_assembly_genomic.fna";
        argv[12] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_946409825.1_Tanz-1.10024.PacbioHiFiAssembly_genomic.fna";
        argv[13] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCF_000001735.4_TAIR10.1_genomic.fna";


        /*
        argv[5] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/chloroplasts_changed_data_17_09_2025/graph.dbg";
        argv[6] = (char *)"-a";
        argv[7] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/chloroplasts_changed_data_17_09_2025/anno.column_coord.annodbg";
        argv[8] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/chloroplasts_changed_data_17_09_2025/test.fasta";
        auto config = std::make_unique<mtg::cli::Config>(argc, argv);
        std::string filename = "/Users/patrick_flege/git/patrick-pan-tools/chloroplasts_changed_data_17_09_2025/graph.dbg";

        argv[5] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/succinct_data/graph.dbg";
        argv[6] = (char *)"-a";
        argv[7] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/succinct_data/anno.column_coord.annodbg";
        argv[8] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/succinct_data/test.fasta";
        auto config = std::make_unique<mtg::cli::Config>(argc, argv);
        std::string filename = "/Users/patrick_flege/git/patrick-pan-tools/succinct_data/graph.dbg";
        */

        //argv[5] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/pecto_test_dir/graph.dbg";
        //argv[6] = (char *)"-a";
        //argv[7] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/pecto_test_dir/anno.brwt_coord.annodbg";
        //argv[8] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/pecto_test_dir/test.fasta";
        auto config = std::make_unique<mtg::cli::Config>(argc, argv);
        auto beg = std::chrono::high_resolution_clock::now();
        build_graph(config.get());
        auto end = std::chrono::high_resolution_clock::now();

        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - beg);
        std::cout << "Graph CONSTRUCTION TIME: " << duration.count() << " microseconds" << std::endl;
    }
}

extern "C"{
    void create_graph_external(int cmd_arg_number, char** cmd_args) {
        graph_glue glue = graph_glue(cmd_arg_number, cmd_args);

        CommandLineInterfaceCaller caller = CommandLineInterfaceCaller();
        AbstractCommandLineInterface * caller_interface = &caller;
        glue.set_cli_caller(*caller_interface);


        char* arg_app = (char*) fs::current_path().parent_path().append("metagraph").append("metagraph").append("cmake-build-debug").append("metagraph_DNA5").c_str();
        std::cout <<"Testing getting path metagraph:!" << std::endl;
        std::cout << arg_app << std::endl;


        std::unique_ptr<Config> config = glue.create_config();

        std::cout << "CALL SUCCESSFUL! " << std::endl;
        auto beg = std::chrono::high_resolution_clock::now();
        glue.call_cmdline_flow(config);
        auto end = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - beg);
        std::cout << "Graph ANNOTATION TIME FROM PANTOOLS: " << duration.count() << " microseconds" << std::endl;
    }
}

extern "C"{
    __attribute__((visibility("default")))
    void annotate_from_pantools() {
        int argc = 14;

        char** argv = (char**)malloc(argc * sizeof(const char*));
        argv[0] = (char *)"/Users/patrick_flege/git/metagraph/metagraph/cmake-build-debug/metagraph_DNA5";
        argv[1] = (char *)"annotate";
        argv[2] = (char *)"-v";
        argv[3] = (char *)"-i";
        argv[4] = (char *) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_output/graph_ara.dbg";
        argv[5] = (char *)"--anno-filename";
        argv[6] = (char *)"--coordinates";
        argv[7] = (char *)"-o";
        argv[8] = (char *) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_output/annotation";
        argv[9] = (char *) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_028009825.2_Col-CC_genomic.fna";
        argv[10] = (char *) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_051624255.1_T8_assembly_genomic.fna";
        argv[11] = (char *) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_051624265.1_F8_assembly_genomic.fna";
        argv[12] = (char *) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCA_946409825.1_Tanz-1.10024.PacbioHiFiAssembly_genomic.fna";
        argv[13] = (char *) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_input/GCF_000001735.4_TAIR10.1_genomic.fna";
        auto config = std::make_unique<mtg::cli::Config>(argc, argv);
        auto beg = std::chrono::high_resolution_clock::now();
        annotate_graph(config.get());
        auto end = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - beg);
        std::cout << "Graph ANNOTATION TIME FROM PANTOOLS: " << duration.count() << " microseconds" << std::endl;
    }
}

extern "C"{
    __attribute__((visibility("default")))
        void compress_annotation_with_pantools() {

        int argc = 12;
        char** argv = (char**)malloc(argc * sizeof(const char*));

        argv[0] = (char*) "/Users/patrick_flege/git/metagraph/metagraph/cmake-build-debug/metagraph_DNA5";
        argv[1] = (char*) "transform_anno";
        argv[2] = (char*) "-v";
        argv[3] = (char*) "-p";
        argv[4] = (char*) "18";
        argv[5] = (char*) "--anno-type";
        argv[6] = (char*) "brwt_coord";
        argv[7] = (char*) "--greedy";
        argv[8] = (char*) "-o";
        argv[9] = (char*) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_output/anno";
        argv[10] = (char*) "--coordinates";
        argv[11] = (char*) "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_output/annotation.column.annodbg";


        auto config = std::make_unique<mtg::cli::Config>(argc, argv);
        auto beg = std::chrono::high_resolution_clock::now();
        transform_annotation(config.get());
        //std::vector<string> fname_vec = {"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_output/annotation.column.annodbg"};
        //config->fnames = fname_vec;
        auto end = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - beg);
        std::cout << "Annotation COMPRESSION TIME: " << duration.count() << " microseconds" << std::endl;
    }
}

extern "C"{
    const char *  retrieve_kmer_for_coordinates(int genome, int start) {
        // std::cout << "Checking genome: " << std::endl;
        // std::cout << genome << std::endl;
        // std::cout << start << std::endl;
        // graph_glue glue(0, NULL);
        // static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg();
        // std::string genome_name = graph->get_annotator().get_label_encoder().get_labels()[genome];
        // std::string kmer = graph->get_kmer_for_coords(genome_name, start);
        // char * result = (char*)malloc(kmer.length() + 1);
        // std::strcpy(result, kmer.c_str());
        return "result";
    }

    void free_memory(const char* str) {
        free((void*)str);
    }
}

graph_glue::graph_glue(int argcount, char** argv) {
    //std::cout << "Creating Graph glue!" << std::endl;
    cmd_arguments = (char**)calloc(argcount, sizeof(const char*));
    argc = argcount;
    for (int i = 0; i < argc; i++) {
        cmd_arguments[i] = strdup(argv[i]);
        std::cout << "Arg " << i << " is: " << cmd_arguments[i] << std::endl;
    }
    //int external_arg_counter = 0;
    //for (int i = 0; argv[i] != nullptr; i++) {
    //    external_arg_counter++;
    //}
    //assert(external_arg_counter == argcount);
}

graph_glue::~graph_glue() {
    //std::cout << "Destroying Graph glue!" << std::endl;

    for (int i = 0; i < argc; i++) {
        free(cmd_arguments[i]);
        cmd_arguments[i] = nullptr; //to avoid dangling pointer
    }
    free(cmd_arguments);
    cmd_arguments = nullptr;
}

void graph_glue::set_cli_caller(AbstractCommandLineInterface& cli) {
    cli_caller = &cli;
}


void graph_glue::do_pantools_work(char* genome_name,
             int* sequence_lengths,
             int no_of_sequences,
             HitsPerSequence*& results,
                      const char* read_ptr, const std::shared_ptr<AnnotatedDBG>& graph) {
    // //I should simply be able to retrieve all genome-names, and return the below ordered.
    //
    // //static std::shared_ptr<AnnotatedDBG> graph = load_dbg();
    // std::string_view read = read_ptr;
    //     //"AGTACCAGAGATTCCTAGAGGCATAC";
    // // std::string_view genome = "../succinct_data/zapdos.fasta";
    // std::string_view genome = std::string_view(genome_name);
    // std::vector<int> sequence_lengths_vector;
    // for (int i = 0; i < no_of_sequences; i++) {
    //     sequence_lengths_vector.push_back(sequence_lengths[i]);
    // }
    // //std::cout << "GENOME IS: " << genome << std::endl;
    // //std::vector<std::array<int, 2>> foundInGenome
    // //        = graph->read_mapping_pantools(read, genome, sequence_lengths_vector);
    //
    //
    // // here, simply change the return type to a map or so. Should give all outputs for all genomes for a read.
    // // Simply save the current genome-name, and later insert the results in a map.
    // using foundHitsPerGenome =  std::vector<std::array<int, 2>>;
    // std::map<std::string, foundHitsPerGenome> genome_hits_map;
    //
    // //TODO: Starts here...
    // std::vector<std::array<int, 2>> foundInGenome = graph->read_mapping_pantools_both_sides(read, genome, sequence_lengths_vector);
    // for (int i = 0; i < (int)foundInGenome.size(); i++) {
    // }
    // //std::cout << "Readmapping DONE!" << std::endl;
    // //results = new HitsPerSequence[no_of_sequences];
    // std::vector<int> tmp_hits;
    // std::vector<int> seq_offsets;
    // //*results = new HitsPerSequence();
    // int* offsets = new int[no_of_sequences];
    //
    // for (int i = 0; i < no_of_sequences; i++) { // Goes through all sequences, and adds results...
    //     //std::cout << sequence_lengths[i] << std::endl;
    //     int counter = 0;
    //     for (int j = 0; j < (int)foundInGenome.size(); j++) {
    //         //std::cout << "SEQUENCE: " << foundInGenome[j][0] << std::endl;
    //         if (foundInGenome[j][0] == i + 1) { // Checks if the offsets
    //             tmp_hits.push_back(foundInGenome[j][1]);
    //             counter++;
    //             //std::cout << "Sequence: " << foundInGenome[j][0]
    //             //          << ", Position: " << foundInGenome[j][1] << std::endl;
    //         }
    //     }
    //     seq_offsets.push_back(counter);
    // }
    // int* arraymarray = new int[tmp_hits.size()];
    // std::copy(tmp_hits.begin(), tmp_hits.end(), arraymarray);
    // std::copy(seq_offsets.begin(), seq_offsets.end(), offsets);
    // results[0].hitsPerSequence = arraymarray;
    // results[0].sequenceOffsets = offsets;

}


unsigned long graph_glue::calculate_maximum_kmer_frequency(char * database_path) {
    std::cout << "get_maximum_kmer_frequency in C++!" << std::endl;
    std::string data_path = std::string(database_path);
    graph_glue glue = graph_glue(0, NULL);

    unsigned long long num_top_labels = 4294967295;
    const double discovery_fraction = 0.699999999999996;
    const double presence_fraction = 0.0;

    static std::shared_ptr<AnnotatedDBG> graph_coord = glue.load_coord_dbg(data_path);


    // // --------- Testing acquiring coordinates ------ //
    //
    // auto deg_kmer = std::string_view("GGTMTTT");
    // auto deg_stuff = graph_coord->get_kmer_coordinates(deg_kmer,num_top_labels, discovery_fraction, presence_fraction);
    // std::cout << "Number of M DEG k-mers: " << deg_stuff.size() << std::endl;
    // for (int i = 0; i < (int) deg_stuff.size(); i++) {
    //     std::cout << std::get<0>(deg_stuff[i]) << std::endl;
    // }
    //
    // // --------- Testing acquiring coordinates ------ //


    static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg(data_path);
    uint64 number_of_kmers = graph->get_graph().num_nodes();

    uint64 current = 1;
    unsigned long max_freq = 0;
    auto wrapper = DeBruijnGraphWrapper(*graph);
    // auto kmerClassifier = KmerClassifier(wrapper, 3, 1);
    // int num_genomes = kmerClassifier.get_num_genomes();
    // kmerClassifier.set_num_genomes(num_genomes);
    // kmerClassifier.create_kmer_classification_matrix();
    // auto kmer_matrix = kmerClassifier.get_total_kmer_matrix();
    // for (size_t i = 0; i < kmer_matrix.size(); i++) {
    //     for (size_t j = 0; j < kmer_matrix[i].size(); j++) {
    //         std::cout << "Kmer entry at :" << i << j << "--" << kmer_matrix[i][j] << std::endl;
    //     }
    // }

    while (current < number_of_kmers/2) {
        unsigned long sum_total = 0;
        auto single_node_vec = std::vector<node_index>{current};
        auto kmer_seq{graph->get_graph().get_node_sequence(current)};
        auto count_vector = graph->get_kmer_counts(kmer_seq, num_top_labels, discovery_fraction,
                                              presence_fraction);
        for (int i = 0; i < (int) count_vector.size(); i++) {
            //i =  number of hits for the kmer
           // std::cout << "Count vector size is: " << count_vector.size() << std::endl;
            //std::cout << "LABEL IS: " << std::get<0>(count_vector[i]) << std::endl;
            auto kmer_counts = std::get<2>(count_vector[i]).to_dense();
            for (int j = 0; j < (int) kmer_counts.size(); j++) {
                //j = stuff that I do not understand. Probably only useful when I query several nodes at the same time.

                //if (stuff[j] > 20) {
                    //std::cout << "Quantity IS: " << kmer_counts[j] << std::endl;
                    //std::cout << "Quantity at ZERO IS: " << kmer_counts[0] << std::endl;

                    //std::cout << "LABEL IS: " << std::get<0>(count_vector[i]) << std::endl;
                //}

                sum_total += kmer_counts[j];
            }
        }

        max_freq = sum_total > max_freq ? sum_total : max_freq;
        current += 1;
    }
    return max_freq;
}

unsigned long graph_glue::calculate_maximum_kmer_frequency_parallel(char * database_path) {
    std::cout << "get_maximum_kmer_frequency in C++!" << std::endl;
    std::string data_path = std::string(database_path);
    graph_glue glue = graph_glue(0, NULL);

    unsigned long long num_top_labels = 4294967295;
    const double discovery_fraction = 0.699999999999996;
    const double presence_fraction = 0.0;

    //static std::shared_ptr<AnnotatedDBG> graph_coord = glue.load_coord_dbg(data_path);


    // // --------- Testing acquiring coordinates ------ //
    //
    // auto deg_kmer = std::string_view("GGTMTTT");
    // auto deg_stuff = graph_coord->get_kmer_coordinates(deg_kmer,num_top_labels, discovery_fraction, presence_fraction);
    // std::cout << "Number of M DEG k-mers: " << deg_stuff.size() << std::endl;
    // for (int i = 0; i < (int) deg_stuff.size(); i++) {
    //     std::cout << std::get<0>(deg_stuff[i]) << std::endl;
    // }
    //
    // // --------- Testing acquiring coordinates ------ //


    static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg(data_path);
    uint64 number_of_kmers = graph->get_graph().num_nodes();

    //uint64 current = 1;
    unsigned long max_freq = 0;
    auto wrapper = DeBruijnGraphWrapper(*graph);
    // auto kmerClassifier = KmerClassifier(wrapper, 3, 1);
    // int num_genomes = kmerClassifier.get_num_genomes();
    // kmerClassifier.set_num_genomes(num_genomes);
    // kmerClassifier.create_kmer_classification_matrix();
    // auto kmer_matrix = kmerClassifier.get_total_kmer_matrix();
    // for (size_t i = 0; i < kmer_matrix.size(); i++) {
    //     for (size_t j = 0; j < kmer_matrix[i].size(); j++) {
    //         std::cout << "Kmer entry at :" << i << j << "--" << kmer_matrix[i][j] << std::endl;
    //     }
    // }
    #pragma omp parallel for reduction(max:max_freq)
    for (uint64 current = 1; current < number_of_kmers/2; current++) {
        unsigned long sum_total = 0;
        auto single_node_vec = std::vector<node_index>{current};
        auto kmer_seq{graph->get_graph().get_node_sequence(current)};
        auto count_vector = graph->get_kmer_counts(kmer_seq, num_top_labels, discovery_fraction,
                                              presence_fraction);

        for (int i = 0; i < (int) count_vector.size(); i++) {
            auto kmer_counts = std::get<2>(count_vector[i]).to_dense();
            for (int j = 0; j < (int) kmer_counts.size(); j++) {
                sum_total += kmer_counts[j];
            }
        }

        max_freq = sum_total > max_freq ? sum_total : max_freq;
        current += 1;
    }
    return max_freq;
}

std::shared_ptr<AnnotatedDBG> graph_glue::load_dbg() {
    int argc = 9;
    char** argv = (char**)malloc(argc * sizeof(const char*));
    // char* arg_app = (char*)
    // fs::current_path().parent_path().append("metagraph").append("metagraph").append("cmake-build-debug").append("metagraph_DNA5").c_str();
    char* arg_app = (char*)fs::current_path()
                            .parent_path()
                            .append("metagraph")
                            .append("metagraph")
                            .append("build")
                            .append("metagraph_DNA5")
                            .c_str();

    std::cout << arg_app << std::endl;
    argv[0] = arg_app;
    // argv[0] = (char *) "/Users/patrick_flege/git/metagraph/metagraph/cmake-build-debug/metagraph_DNA5";
    argv[1] = (char*)"query";
    argv[2] = (char*)"--query-mode";
    argv[3] = (char*)"coords";
    argv[4] = (char*)"-i";

    // LUSTRE, SERVER
    /*
    argv[5] = (char *)"/lustre/BIF/nobackup/flege001/patrick-pan-tools/chloroplast_DB/graph.dbg";
    argv[6] = (char*)"-a";
    argv[7] = (char *)"/lustre/BIF/nobackup/flege001/patrick-pan-tools/chloroplast_DB/anno.column_coord.annodbg";
    argv[8] = (char *)"/lustre/BIF/nobackup/flege001/patrick-pan-tools/chloroplast_DB/test.fasta";
    */

    // LOCAL, on MAC:
    argv[5] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_20_DB/graph.dbg";
    argv[6] = (char*)"-a";
    argv[7] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_20_DB/transformed.row_diff_brwt_coord.annodbg";
    argv[8] = (char *)"/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_20_DB/test.fasta";
    auto config = std::make_unique<mtg::cli::Config>(argc, argv);
    // std::string filename
    //        = "/lustre/BIF/nobackup/flege001/patrick-pan-tools/chloroplast_DB/graph.dbg";

    std::string filename
            = "/Users/patrick_flege/git/patrick-pan-tools/a_thaliana_20_DB/graph.dbg";

    std::shared_ptr<DBGSuccinct> boss_graph
            = mtg::cli::load_critical_graph_from_file<DBGSuccinct>(config->infbase);
    std::shared_ptr<DeBruijnGraph> dbg = mtg::cli::load_critical_dbg(filename);
    std::shared_ptr<AnnotatedDBG> anno_graph
            = mtg::cli::initialize_annotated_dbg(dbg, *config);
    //
    return anno_graph;
}

string graph_glue::extract_child_from_build_dir(const std::string& endpoint) {
    auto path_string =  std::string(fs::current_path()
            .parent_path()
            .append("metagraph")
            .append("metagraph")
            .append("build")
            .append(endpoint)
            .string());
    return path_string;
}

string graph_glue::extract_child_from_current_dir(const std::string& endpoint,
                                                  const std::string& database_path) {
    auto path_string
            = std::string(fs::current_path().append(database_path).append(endpoint));
    return path_string;
}

char** graph_glue::assemble_configuration_args(int argc,
                                             char* arg_app,
                                             char* arg_graph,
                                             char* arg_annotation) {
    char** argv = (char**)malloc(argc * sizeof(const char*));
    argv[0] = arg_app;
    argv[1] = (char*)"query";
    argv[2] = (char*)"--query-mode";
    argv[3] = (char*)"coords";
    argv[4] = (char*)"-i";
    argv[5] = arg_graph;
    argv[6] = (char*)"-a";
    argv[7] = arg_annotation;
    argv[8] = (char*) "/lustre/BIF/nobackup/flege001/patrick-pan-tools/chloroplast_DB/test.fasta";
    return argv;
}

DeBruijnGraphWrapper graph_glue::load_dbg_count_wrapper(std::string database_path) {
    std::cout << "Loading database from " << database_path << std::endl;
    int argc = 9;
    const std::string app_name("metagraph_DNA");
    const std::string graph_name("main_graph_primary.dbg");

    auto app_string = extract_child_from_build_dir(app_name);
    char* arg_app = (char*) app_string.c_str();

    auto graph_string = extract_child_from_current_dir(graph_name, database_path);
    char* arg_graph = (char*) graph_string.c_str();

    auto annotation_string = extract_child_from_current_dir("count_brwt.int_brwt.annodbg", database_path);
    char* arg_annotation = (char*) annotation_string.c_str();

    std::string filename_local = fs::current_path().append(database_path).append("main_graph_primary.dbg");

    char** argv  = assemble_configuration_args(argc, arg_app, arg_graph, arg_annotation);
    auto config = std::make_unique<mtg::cli::Config>(argc, argv);

    std::cout << config->infbase << std::endl;
    std::cout << "FILE LOADING" << std::endl;

    std::shared_ptr<DBGSuccinct> boss_graph = mtg::cli::load_critical_graph_from_file<DBGSuccinct>(config->infbase);
    std::cout << "POINTER LOADING" << std::endl;
    std::shared_ptr<DeBruijnGraph> dbg = mtg::cli::load_critical_dbg(filename_local);
    static std::shared_ptr<AnnotatedDBG> anno_graph = mtg::cli::initialize_annotated_dbg(dbg, *config);
    auto dbg_wrapper = DeBruijnGraphWrapper{*anno_graph, dbg};
    return dbg_wrapper;
}



std::shared_ptr<AnnotatedDBG> graph_glue::load_dbg(std::string database_path) {
    std::cout << "Loading database from " << database_path << std::endl;
    int argc = 9;
    const std::string app_name("metagraph_DNA");
    const std::string graph_name("main_graph_primary.dbg");

    auto app_string = extract_child_from_build_dir(app_name);
    char* arg_app = (char*) app_string.c_str();

    auto graph_string = extract_child_from_current_dir(graph_name, database_path);
    char* arg_graph = (char*) graph_string.c_str();

    auto annotation_string = extract_child_from_current_dir("count_brwt.int_brwt.annodbg", database_path);
    char* arg_annotation = (char*) annotation_string.c_str();

    std::string filename_local = fs::current_path().append(database_path).append("main_graph_primary.dbg");

    char** argv  = assemble_configuration_args(argc, arg_app, arg_graph, arg_annotation);
    auto config = std::make_unique<mtg::cli::Config>(argc, argv);

    std::cout << config->infbase << std::endl;
    std::cout << "FILE LOADING" << std::endl;

    std::shared_ptr<DBGSuccinct> boss_graph = mtg::cli::load_critical_graph_from_file<DBGSuccinct>(config->infbase);
    std::cout << "POINTER LOADING" << std::endl;
    std::shared_ptr<DeBruijnGraph> dbg = mtg::cli::load_critical_dbg(filename_local);
    std::shared_ptr<AnnotatedDBG> anno_graph = mtg::cli::initialize_annotated_dbg(dbg, *config);

     return anno_graph;
 }

std::shared_ptr<AnnotatedDBG> graph_glue::load_coord_dbg(std::string database_path) {
    std::cout << "Loading database from " << database_path << std::endl;
    std::cout <<"LOADING COORDS" << std::endl;
    int argc = 9;
    const std::string app_name("metagraph_DNA5");
    const std::string graph_name("graph.dbg");

    auto app_string = extract_child_from_build_dir(app_name);
    char* arg_app = (char*) app_string.c_str();

    auto graph_string = extract_child_from_current_dir(graph_name, database_path);
    char* arg_graph = (char*) graph_string.c_str();

    auto annotation_string = extract_child_from_current_dir("anno.brwt_coord.annodbg", database_path);
    //auto annotation_string = extract_child_from_current_dir("transformed.row_diff_brwt_coord.annodbg", database_path);

    char* arg_annotation = (char*) annotation_string.c_str();

    std::string filename_local = fs::current_path().append(database_path).append("graph.dbg");

    char** argv  = assemble_configuration_args(argc, arg_app, arg_graph, arg_annotation);
    auto config = std::make_unique<mtg::cli::Config>(argc, argv);

    std::cout << config->infbase << std::endl;

    std::shared_ptr<DBGSuccinct> boss_graph = mtg::cli::load_critical_graph_from_file<DBGSuccinct>(config->infbase);
    std::shared_ptr<DeBruijnGraph> dbg = mtg::cli::load_critical_dbg(filename_local);
    std::shared_ptr<AnnotatedDBG> anno_graph = mtg::cli::initialize_annotated_dbg(dbg, *config);

    return anno_graph;
}

 char** graph_glue::get_cmd_arguments() {
     return cmd_arguments;
 }

 void graph_glue::set_cmd_arguments(char *arguments[]) {
     for (int i = 0; arguments[i] != NULL; i++) {
         cmd_arguments[i] = arguments[i];
     }
}

int graph_glue::get_cmd_arg_count() {
    return argc;
}

unique_ptr<mtg::cli::Config> graph_glue::create_config() {
    return cli_caller->get_config(argc, cmd_arguments);
}

void graph_glue::call_cmdline_flow(const std::unique_ptr<mtg::cli::Config>& config) {
     cli_caller->call_flow(config);
 }