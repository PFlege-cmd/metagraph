//
// Created by Patrick Flege on 16/09/2026.
//

#include "PangenomeStructureAdapter.h"

#include "KmerClassifier.hpp"
#include "PangenomeStructureClassifier.h"
#include "Unitigs.h"
#include "file_coordinates.h"
#include "cli/DeBruijnGraphWrapper.h"
#include "cli/GraphWrapper.hpp"
#include "cli/graph_glue.hpp"

#include <string>
namespace NativeStructures {
struct PangenomeStructureKmerMatrix;
}
extern "C" {
typedef PangenomeStructureAdapter::PangenomeStructureCollector kmerCollector;
/**
 * @brief Calculates kmer-based pangenome structure.
 *
 * This class runs, in parallel, the estimation of pangenome structure with increasing
 * numbers of genomes. It returns a specialized matrix having, for each loop iteration,
 * the number of core-, accessory-, or unique kmers. Each estimation into these categories
 * is done, for n genomes, in random combinations starting from n to 2 genomes. This
 * serves to later calculate pangenome-openness, based on Heap's Law
 *
 * @param database_path path to genome-database
 * @param loops number of times to loop over different random combinations of genomes
 * @return PangenomeStructureKmerMatrix for core-, accessory-, and unique kmers.
 */
NativeStructures::PangenomeStructureKmerMatrix* calculate_pangenome_structure(char * database_path, int loops) {
    std::string data_path = std::string(database_path);
    graph_glue glue = graph_glue(0, NULL);

    static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg(data_path);

    DeBruijnGraphWrapper graph_wrapper{*graph};

    int num_genomes{graph_wrapper.get_num_genomes()};
    std::cout << "num_genomes = " << num_genomes << std::endl;
    std::vector genome_labels{graph_wrapper.get_genome_labels()};
    unsigned long long number_nodes_primary_graph{graph_wrapper.get_number_nodes()/2 + 1};
    std::cout << "number_nodes_primary_graph = " << number_nodes_primary_graph << std::endl;

    std::vector<unsigned long long> all_nodes(graph_wrapper.get_number_nodes()/2);
    std::vector<long long> accessory_or_unique_node_ids{};
    std::iota(all_nodes.begin(), all_nodes.end(), 1);

    int core_threshold{num_genomes};
    int unique_threshold{1};
    KmerClassifier kmer_classifier{graph_wrapper, core_threshold, unique_threshold, num_genomes};

    kmerCollector collector;
    collector.core_loops = std::vector<std::vector<int>>(loops, std::vector<int>(num_genomes - 1, 0));
    collector.accessory_loops = std::vector<std::vector<int>>(loops, std::vector<int>(num_genomes - 1, 0));
    collector.unique_loops = std::vector<std::vector<int>>(loops, std::vector<int>(num_genomes - 1, 0));
    auto bit_freqs {boost::dynamic_bitset<>(num_genomes*all_nodes.size())};
    collector.freqs = std::move(bit_freqs);
    collector.number_nodes = all_nodes.size();
    //TODO: Modify Kmer-classfifier to avoid useless creation of vectors
    auto frequencies_and_collector{kmer_classifier.initialize_kmer_frequencies_bitvector(collector, all_nodes)};

    PangenomeStructureClassifier pangenome_classifier{graph_wrapper, num_genomes, loops};

    std::vector<std::vector<int>> combinations{pangenome_classifier.generate_genome_combinations_for_loop()};
    collector = pangenome_classifier.loop_for_increasing_pangenome_size(collector, combinations);

    auto kmerMatrix{PangenomeStructureAdapter::export_matrix(collector)};
    return kmerMatrix;
}
}
extern "C" {
 NativeStructures::PangenomeStructureKmerMatrix*  call_unitigs(char * database_path, int genome_number) {
     int loops{100};
     const std::string app_name("metagraph_DNA");
     const std::string graph_name("main_graph_primary.dbg");
     std::cout << database_path << std::endl;
     auto app_string [[maybe_unused]]= graph_glue::extract_child_from_build_dir(app_name);
     std::cout << app_string << std::endl;

     auto graph_string[[maybe_unused]] = graph_glue::extract_child_from_current_dir(graph_name, database_path);
     //char* arg_graph = (char*) graph_string.c_str();
     int argc = 10;
     //char** argv = (char**)malloc(argc * sizeof(const char*)
     //         transform
     // -v
     // --to-fasta
     // --unitigs
     // -o
     // /Users/patrick_flege/git/patrick-pan-tools/yeast_10_DB/unitiggy
     // -p
     // 12
     // /Users/patrick_flege/git/patrick-pan-tools/yeast_10_DB/main_graph_primary.dbg
     char** argv = (char**)malloc(argc * sizeof(const char*));
     //argv[0] = arg_app;
     argv[0] = (char*)"/Users/patrick_flege/git/metagraph/metagraph/build/metagraph_DNA";
     argv[1] = (char*)"transform";
     argv[2] = (char*)"-v";
     argv[3] = (char*)"--to-fasta";
     argv[4] = (char*)"--unitigs";
     argv[5] = (char*)"-o";
     argv[6] = (char*)"/Users/patrick_flege/git/patrick-pan-tools/yeast_10_DB/unitiggy";
     argv[7] = (char*)"-p";
     argv[8] = (char*)"12";
     argv[9] = (char*)"/Users/patrick_flege/git/patrick-pan-tools/yeast_10_DB/main_graph_primary.dbg";
     //argv[9] = (char*) arg_graph;

     std::string data_path = std::string("/Users/patrick_flege/git/patrick-pan-tools/yeast_10_DB/");
     graph_glue glue = graph_glue(0, NULL);

     //static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg(data_path);

     int num_genomes = genome_number;
     static auto wrapper = glue.load_dbg_count_wrapper(data_path);


     std::string full_data_path = file_coordinates::extract_child_from_build_dir(data_path);

     auto kmerClassifier = KmerClassifier(wrapper, num_genomes, 1, num_genomes, full_data_path);

     //auto kmerClassifier = KmerClassifier(wrapper, num_genomes, 1);
     //kmerClassifier.set_num_genomes(num_genomes);

     //auto config = std::make_unique<mtg::cli::Config>(argc, argv);

     set_num_threads(12);

     std::map<std::string, int> genome_to_idx_map{};

     for (int i = 0; i < num_genomes; i++) {
         std::string full_genome{data_path  + std::to_string(i) + "_contig.fasta.gz"};
         genome_to_idx_map[full_genome] = i;
     }

     for (const auto& genome : genome_to_idx_map) {
         std::cout << genome.first << std::endl;
         std::cout << genome.second << std::endl;
     }

     std::vector<int> unitig_lengths{};
     std::vector<KmerType> kmer_types{};
     size_t numb_nodes{wrapper.get_number_nodes()};
     boost::dynamic_bitset<> bs(kmerClassifier.get_num_genomes()*numb_nodes);
        //mtg::cli::clean_graph(config.get());

     std::vector<std::vector<size_t>> kmer_counts{};
     //unitigs::extract_corrected_kmers_and_lengths_unitig(config.get(), wrapper, kmerClassifier, unitig_lengths,kmer_counts);
     unitigs::extract_presence_absence_unitigs_better(wrapper, kmerClassifier, genome_to_idx_map, kmer_types, unitig_lengths, bs);


     kmerCollector collector;
     collector.core_loops = std::vector<std::vector<int>>(loops, std::vector<int>(num_genomes - 1, 0));
     collector.accessory_loops = std::vector<std::vector<int>>(loops, std::vector<int>(num_genomes - 1, 0));
     collector.unique_loops = std::vector<std::vector<int>>(loops, std::vector<int>(num_genomes - 1, 0));
     collector.freqs = std::move(bs);
     collector.number_nodes = unitig_lengths.size();
     collector.unitig_lengths = unitig_lengths;
     //std::exit(0);
     auto frequencies_and_collector{kmerClassifier.initialize_kmer_frequencies_bitvector_unitigs(collector, kmer_types)};
     assert(kmer_types.size() == collector.unitig_lengths.size());
     PangenomeStructureClassifier pangenome_classifier{wrapper, num_genomes, loops};
    // std::exit(0);

     std::vector<std::vector<int>> combinations{pangenome_classifier.generate_genome_combinations_for_loop()};
     collector = pangenome_classifier.loop_for_increasing_pangenome_size_unitigs(collector, combinations);

     auto kmerMatrix{PangenomeStructureAdapter::export_matrix(collector)};
     return kmerMatrix;
    }
}