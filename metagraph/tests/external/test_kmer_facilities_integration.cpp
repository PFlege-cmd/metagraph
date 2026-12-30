//
// Created by Patrick Flege on 22/12/2026.
//

#include "cli/graph_glue.hpp"
#include "external/KmerClassifier.hpp"
#include "external/PangenomeStructureClassifier.h"
#include "external/Unitigs.h"
#include "external/file_coordinates.h"
#include "external/pangenome_structure.h"
#include "tests/cli/mock_graph_wrapper.h"


#include "gtest/gtest.h"
typedef PangenomeStructureAdapter::PangenomeStructureCollector kmerCollector;

TEST(integrationTest, testExploreColumnWise) {
    std::string data_path = std::string("../../../patrick-pan-tools/chloroplast_DB");
    graph_glue glue = graph_glue(0, NULL);

    static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg(data_path);
    std::map<std::string, int> genome_to_idx_map{};
    int genome_number = 4;

    for (int i = 0; i < genome_number; i++) {
        std::string full_genome{data_path  + std::to_string(i) + "_contig.fasta.gz"};
        genome_to_idx_map[full_genome] = i;
    }
    auto wrapper = DeBruijnGraphWrapper(*graph);


    std::string str_data_path = std::string("/Users/patrick_flege/git/patrick-pan-tools/chloroplast_DB/");
    std::string full_data_path = file_coordinates::extract_child_from_build_dir(str_data_path);

    auto kmerClassifier = KmerClassifier(wrapper, genome_number, 1, genome_number, full_data_path);
    kmerClassifier.set_num_genomes(genome_number);

    int kmer_size = static_cast<int>(wrapper.get_K());

    std::string_view unequal_contig{"ATATTGATTTTTAGATTCTTTTCT"};
    std::string_view unequal_large_contig{"ATTTGTATTCAATGCACTTGATCCTAATGAGACAAAATCGGGAAAAAAATCGATTGGAATAAAAG"};


    int number_kmers{(int)unequal_contig.length() - kmer_size + 1};
    int number_kmers_large{(int)unequal_large_contig.length() - kmer_size + 1};

    auto unequal_res{wrapper.get_kmer_frequencies(unequal_contig)};
    auto unequal_large_res{wrapper.get_kmer_frequencies(unequal_large_contig)};

    auto first_frequency = std::get<2>(unequal_res[0]);
    auto second_frequency = std::get<2>(unequal_res[1]);

    auto first_large_frequency = std::get<2>(unequal_large_res[0]);
    auto second_large_frequency = std::get<2>(unequal_large_res[1]);

    bool eqs = first_large_frequency == second_large_frequency;
    ASSERT_EQ(number_kmers, first_frequency.size());
    ASSERT_EQ(number_kmers, second_frequency.size());
    ASSERT_NE(eqs, true);

    ASSERT_EQ(number_kmers_large, first_large_frequency.size());
    ASSERT_EQ(number_kmers_large, second_large_frequency.size());

    std::vector<std::vector<size_t>> kmer_counts{};
    std::vector<int> unitig_lengths{};

    bool are_regular = unitigs::unitigs_are_regular(unequal_large_res);
    if (!are_regular) {
        unitigs::create_unitig_kmer_counts_irregular(unequal_large_res,
            unitig_lengths,
            kmer_counts,
            genome_number,
            kmerClassifier.get_kmer_map());
    }
    ASSERT_EQ(kmer_counts.size(), first_large_frequency.size());
    ASSERT_EQ(unitig_lengths.size(), first_large_frequency.size());
}


TEST(testUnitigKmers, testUniform) {
    std::vector<unsigned long> equal_first{2,2,3,4,5,2};
    std::vector<unsigned long> equal_second{2,2,3,4,5,2};

    ASSERT_FALSE(unitigs::unitigs_are_uniform(equal_second));

    std::vector<unsigned long> uniform_first{2,2,2,2};
    std::vector<unsigned long> uniform_second{2,2,2, 2};

    ASSERT_TRUE(unitigs::unitigs_are_uniform(uniform_first));
}

TEST(testUnitigKmers, testEquals) {

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs{};
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {1, 2, 3, 4}));
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {1, 2, 0, 4}));
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {1, 2, 3, 0}));
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {1, 2, 3, 5}));
    ASSERT_FALSE(unitigs::unitigs_are_equal(freqs));

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_eq{};
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {1, 2, 3, 4}));
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {1, 2, 3, 4}));
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {1, 2, 3, 4}));
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {1, 2, 3, 4}));
    ASSERT_TRUE(unitigs::unitigs_are_equal(freqs_eq));
}


TEST(testUnitigKmers, testCorrectlyClassifiesIrregularUnitigs) {

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs{};
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {1, 2, 3, 4}));
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {1, 2, 0, 4}));
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {1, 2, 3, 0}));
    freqs.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {1, 2, 3, 5}));

    bool are_regular{unitigs::unitigs_are_regular(freqs)};
    ASSERT_FALSE(are_regular);

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_eq{};
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {1, 2, 3, 4}));
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {1, 2, 3, 4}));
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {1, 2, 3, 4}));
    freqs_eq.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {1, 2, 3, 4}));
    are_regular = {unitigs::unitigs_are_regular(freqs_eq)};
    ASSERT_FALSE(are_regular);

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_reg{};
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {2, 2, 2, 2}));
    are_regular = {unitigs::unitigs_are_regular(freqs_reg)};
    ASSERT_TRUE(are_regular);
}

TEST(testUnitigKmers, testGetCompressedFrequenciesFromRegularUnitigs) {
    int gen_number{6};

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_reg{};
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {2, 2, 2, 2}));

    std::vector<size_t> freqs(gen_number, 0);
    std::map<std::string, int> genome_to_idx_map{
        std::make_pair("g0", 0),
        std::make_pair("g1", 1),
        std::make_pair("g2", 2),
        std::make_pair("g3", 3),
        std::make_pair("g4", 4),
        std::make_pair("g5", 5)
    };

    freqs = unitigs::count_kmer_per_genome_regular(freqs_reg, genome_to_idx_map, freqs);
    std::vector<int> expected_freqs{0,2,2,2,0,2};
    //ASSERT_EQ(freqs, expected_freqs);

    std::vector<std::vector<size_t>> kmer_counts{};
    std::vector<int> unitig_lengths{};

    unitigs::create_unitig_kmer_counts_regular(freqs_reg, unitig_lengths, kmer_counts, gen_number, genome_to_idx_map);
    ASSERT_EQ(kmer_counts.size(), 1);
    ASSERT_EQ(unitig_lengths.size(), 1);
    //ASSERT_EQ(kmer_counts[0], expected_freqs);
}


TEST(testUnitigKmers, testGetFrequenciesWithSmallVectorRegular) {
    int gen_number{6};

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_reg{};
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {2, 2, 2, 2}));

    std::vector<size_t> freqs(gen_number, 0);
    std::map<std::string, int> genome_to_idx_map{
        std::make_pair("g0", 0),
        std::make_pair("g1", 1),
        std::make_pair("g2", 2),
        std::make_pair("g3", 3),
        std::make_pair("g4", 4),
        std::make_pair("g5", 5)
    };

    //freqs = unitigs::count_kmer_per_genome_regular(freqs_reg, genome_to_idx_map, freqs);
    std::vector<size_t> expected_freqs{0,2,2,2,0,2};
    //ASSERT_EQ(freqs, expected_freqs);

    std::vector<std::vector<size_t>> kmer_counts{};
    std::vector<int> unitig_lengths{};

    unitigs::unitig unit_or{.frequencies = {0,0,0,0,0,0}, .length = -1};
    unitigs::unitig& unit{unit_or};

    unitigs::create_unitig_kmer_counts_regular(freqs_reg, unit, genome_to_idx_map);
    ASSERT_EQ(unit.frequencies, expected_freqs);
    ASSERT_EQ(unit.length, 4);
}

TEST(testUnitigKmers, testGetPresenceAbsenceKmersAccessory) {
    int gen_number{6};

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_reg{};
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {2, 2, 2, 2}));

    std::vector<size_t> freqs(gen_number, 0);
    std::map<std::string, int> genome_to_idx_map{
        std::make_pair("g0", 0),
        std::make_pair("g1", 1),
        std::make_pair("g2", 2),
        std::make_pair("g3", 3),
        std::make_pair("g4", 4),
        std::make_pair("g5", 5)
    };

    int core_threshold{6};
    int unique_threshold{1};
    int genome_number{core_threshold};

    mtg::graph::AnnotatedDBG* graph = nullptr;

    MockGraphWrapper graph_wrapper{*graph};
    KmerClassifier classifier{KmerClassifier{graph_wrapper, core_threshold, unique_threshold, genome_number}};

    std::vector<KmerType> expected_types{KmerType::CORE, KmerType::CORE, KmerType::CORE, KmerType::CORE };

    std::vector<std::vector<size_t>> kmer_counts{};
    std::vector<int> unitig_lengths{};

    boost::dynamic_bitset<> bs(1000);
    for (size_t i = 0; i < freqs_reg.size(); ++i) {
        auto kmerType = pangenome_structure::presence_absence_classification_single_kmer(freqs_reg, i, bs, i*gen_number, genome_to_idx_map, classifier);
        ASSERT_EQ(kmerType, KmerType::ACCESSORY);
    }
}


TEST(testUnitigKmers, testGetPresenceAbsenceKmersCore) {
    int gen_number{6};

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_reg{};
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g0") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g4") ,0, {2, 2, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {2, 2, 2, 2}));

    std::vector<size_t> freqs(gen_number, 0);
    std::map<std::string, int> genome_to_idx_map{
        std::make_pair("g0", 0),
        std::make_pair("g1", 1),
        std::make_pair("g2", 2),
        std::make_pair("g3", 3),
        std::make_pair("g4", 4),
        std::make_pair("g5", 5)
    };

    int core_threshold{6};
    int unique_threshold{1};
    int genome_number{core_threshold};

    mtg::graph::AnnotatedDBG* graph = nullptr;

    MockGraphWrapper graph_wrapper{*graph};
    KmerClassifier classifier{KmerClassifier{graph_wrapper, core_threshold, unique_threshold, genome_number}};

    std::vector<std::vector<size_t>> kmer_counts{};
    std::vector<int> unitig_lengths{};

    boost::dynamic_bitset<> bs(1000);
    size_t num_kmers{4};

    for (size_t i = 0; i < num_kmers; ++i) {
        auto kmerType = pangenome_structure::presence_absence_classification_single_kmer(freqs_reg, 3, bs, 3*gen_number, genome_to_idx_map, classifier);
        ASSERT_EQ(kmerType, KmerType::CORE);
    }
}

TEST(testUnitigKmers, testGetCompressedFrequenciesFromIrregularUnitigs) {
    int gen_number{6};

    std::vector<std::tuple<std::string,size_t,std::vector<size_t>>> freqs_reg{};
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g1") ,0, {2, 1, 2, 2}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g2") ,0, {2, 2, 2, 1}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g3") ,0, {2, 2, 2, 0}));
    freqs_reg.emplace_back(std::make_tuple<string, size_t, vector<size_t>>(std::string("g5") ,0, {2, 2, 2, 2}));

    std::vector<int> freqs(gen_number, 0);
    std::map<std::string, int> genome_to_idx_map{
        std::make_pair("g0", 0),
        std::make_pair("g1", 1),
        std::make_pair("g2", 2),
        std::make_pair("g3", 3),
        std::make_pair("g4", 4),
        std::make_pair("g5", 5)
    };


    std::vector<size_t> expected_freqs_1{0,2,2,2,0,2};
    std::vector<size_t> expected_freqs_2{0,1,2,2,0,2};

    std::vector<size_t> expected_freqs_3{0,2,2,2,0,2};
    std::vector<size_t> expected_freqs_4{0,2,1,0,0,2};

    std::vector<std::vector<size_t>> expected_freqs_vec{
        expected_freqs_1, expected_freqs_2, expected_freqs_3, expected_freqs_4
    };

    std::vector<std::vector<size_t>> kmer_counts{};
    std::vector<int> unitig_lengths{};

    unitigs::unitig unit_or{.frequencies = {0,0,0,0,0,0}, .length = -1};
    unitigs::unitig& unit{unit_or};
    size_t num_kmers{4};
    for (size_t i = 0; i < num_kmers; ++i) {
        unit = unitigs::create_unitig_kmer_counts_irregular(freqs_reg, unit,  genome_to_idx_map, i);
        ASSERT_EQ(unit.frequencies, expected_freqs_vec[i]);
        ASSERT_EQ(unit.length, 1);
    }
}




TEST(testUnitigKmers, totalIntegration) {
    int loops{100};
    std::string data_path_str = std::string("/Users/patrick_flege/git/patrick-pan-tools/yeast_10_DB/");

     const std::string app_name("metagraph_DNA");
     const std::string graph_name("main_graph_primary.dbg");
     std::cout << data_path_str << std::endl;
     auto app_string [[maybe_unused]]= graph_glue::extract_child_from_build_dir(app_name);
     //char* arg_app = (char*) app_string.c_str();
     std::cout << app_string << std::endl;

     auto graph_string[[maybe_unused]] = graph_glue::extract_child_from_current_dir(graph_name, data_path_str);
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
     argv[0] = (char*)"/Users/patrick_flege/git/metagraph/metagraph/build/metagraph_DNA5";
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

     static auto wrapper = glue.load_dbg_count_wrapper(data_path);

     int num_genomes = 10;
     //auto wrapper = DeBruijnGraphWrapper(*graph);

     std::string full_data_path = file_coordinates::extract_child_from_build_dir(data_path);

     auto kmerClassifier = KmerClassifier(wrapper, num_genomes, 1, num_genomes, full_data_path);

     //auto kmerClassifier = KmerClassifier(wrapper, num_genomes, 1);
     //kmerClassifier.set_num_genomes(num_genomes);

     auto config = std::make_unique<mtg::cli::Config>(argc, argv);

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
     //ASSERT_NE(kmerMatrix, nullptr);
}