//
// Created by Patrick Flege on 16/03/2026.
//

#include "cli/DeBruijnGraphWrapper.h"
#include "cli/GraphWrapper.hpp"
#include "cli/graph_glue.hpp"
#include "external/KmerClassifier.hpp"
#include "tests/cli/mock_annotated_dbg.h"
#include "tests/cli/mock_graph_wrapper.h"
#include "tests/external/kmer_classifier_auxiliary.h"

#include "boost/dynamic_bitset.hpp"
#include "cli/clean.hpp"
#include "external/KmerClassifierAdapter.h"

#include "gtest/gtest.h"


struct KmerMatrix;
using node_index_kmer = GraphWrapper::node_index_kmer;
using Label =  mtg::graph::AnnotatedSequenceGraph::Label;
using kmer_frequencies = GraphWrapper::kmer_frequencies;
typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple;
typedef PangenomeStructureAdapter::PangenomeStructureCollector kmerCollector;

std::vector<kmer_frequencies> createMockKmerFreqs() {

    Label genome_one_name = std::string("/0_contig/t");
    Label genome_two_name = std::string("/1_contig/t");
    Label genome_three_name = std::string("/3_contig");

    size_t genome_one_kmer_count = 3;
    size_t genome_two_kmer_count = 4;
    size_t genome_three_kmer_count = 5;

    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));
    auto third_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_three_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple>({first_genome_counts, second_genome_counts, third_genome_counts});

    Label genome_one_name_freq_2 = std::string("/0_contig/t");
    Label genome_two_name_freq_2 = std::string("/1_contig/t");
    Label genome_three_name_freq_2 = std::string("/2_contig");
    Label genome_four_name_freq_2 = std::string("/3_contig");

    size_t genome_one_kmer_count_freq_2 = 3;
    size_t genome_two_kmer_count_freq_2 = 4;
    size_t genome_three_kmer_count_freq_2 = 5;
    size_t genome_four_kmer_count_freq_2 = 5;

    auto first_genome_counts_freq_2 = std::make_tuple(genome_one_name_freq_2, 1, std::vector<size_t>({genome_one_kmer_count_freq_2}));
    auto second_genome_counts_freq_2 = std::make_tuple(genome_two_name_freq_2, 1, std::vector<size_t>({genome_two_kmer_count_freq_2}));
    auto third_genome_counts_freq_2 = std::make_tuple(genome_three_name_freq_2, 1, std::vector<size_t>({genome_three_kmer_count_freq_2}));
    auto fourth_genome_counts_freq_2 = std::make_tuple(genome_four_name_freq_2, 1, std::vector<size_t>({genome_four_kmer_count_freq_2}));

    kmer_frequencies frequencies_2 =  std::vector<kmer_tuple>({first_genome_counts_freq_2,
        second_genome_counts_freq_2,
        third_genome_counts_freq_2,
        fourth_genome_counts_freq_2});

    std::vector<kmer_frequencies> freqs{frequencies_1, frequencies_2};
    return freqs;
};

TEST(testKmerClassifier, testGetGraph) {
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper);

    EXPECT_CALL(wrapper, get_number_nodes)
        .WillOnce(testing::Return(2));
    auto node_number = kmer_classifier.get_node_number();
    ASSERT_GT(node_number, 0);
}

TEST(testKmerClassifier, testGetCoordinates) {
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper);

    kmer_frequencies frequencies =  std::vector<std::tuple<Label, size_t, std::vector<size_t>>>();
    auto node_i = std::vector<node_index_kmer>();
    //EXPECT_CALL(wrapper, get_kmer_frequencies(node_i)).WillOnce(testing::Return(frequencies));
    //kmer_classifier.get_kmer_frequencies(node_i);
}

TEST(testKmerClassifier, testGetNumberOfGenomes) {
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);

    int num_genomes_returned = 100;
    KmerClassifier kmer_classifier(wrapper);
    EXPECT_CALL(wrapper, get_num_genomes).WillOnce(testing::Return(num_genomes_returned));

    int num_genomes = kmer_classifier.get_num_genomes();
    ASSERT_GT(num_genomes, 0);
    ASSERT_EQ(num_genomes_returned, num_genomes);
}

TEST(testKmerClassifier, testGetGenomeNumberFromString) {
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);

    KmerClassifier kmer_classifier(wrapper);
    std::string genome_contig_path("/test/my/contig_path/2_contig.fasta.gz");

    int genome_number = kmer_classifier.extractGenomeNumber(genome_contig_path);
    ASSERT_EQ(genome_number, 2);
}

TEST(testKmerClassifier, testGetGenomeNumberFromStringWithTripleDigit) {
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);

    KmerClassifier kmer_classifier(wrapper);
    std::string genome_contig_path("/test/my/contig_path/202_contig.fasta.gz");

    int genome_number = kmer_classifier.extractGenomeNumber(genome_contig_path);
    ASSERT_EQ(genome_number, 202);
}

TEST(testKmerClassifier, testCalculateTotalCountMatrixOnce) {
    typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple_test;
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper, 3, 1, 4);

    Label genome_one_name = std::string("/0_contig/t");
    Label genome_two_name = std::string("/1_contig/t");
    Label genome_three_name = std::string("/2_contig");

    size_t genome_one_kmer_count = 3;
    size_t genome_two_kmer_count = 0;
    size_t genome_three_kmer_count = 5;

    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));
    auto third_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_three_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple_test>({first_genome_counts, second_genome_counts, third_genome_counts});
    auto idx = std::vector<node_index_kmer>({1});

    //EXPECT_CALL(wrapper, get_kmer_frequencies(idx)).WillOnce(testing::Return(frequencies_1));

    auto kmer_counts = kmer_classifier.count_kmer_per_genome(idx[0]);

    ASSERT_EQ(kmer_counts[0], 3);
    ASSERT_EQ(kmer_counts[1], 0);
    ASSERT_EQ(kmer_counts[2], 5);
}

TEST(testKmerClassifierWithPhenotype, testCountSharedPhenotypesCorrectly) {
    typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple_test;
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper,3,1,3);

    Label genome_one_name = std::string("/0_contig/t");
    Label genome_two_name = std::string("/1_contig/t");
    Label genome_three_name = std::string("/2_contig");

    size_t genome_one_kmer_count = 3;
    size_t genome_two_kmer_count = 4;
    size_t genome_three_kmer_count = 5;

    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));
    auto third_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_three_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple_test>({first_genome_counts, second_genome_counts, third_genome_counts});
    auto idx = std::vector<node_index_kmer>({1});

    //EXPECT_CALL(wrapper, get_kmer_frequencies(idx)).WillOnce(testing::Return(frequencies_1));

    std::vector<int> phenotype_freqs = {1, 2};
    std::map<int, int> genome_to_phenotype_map = { {0, 0}, {1, 1}, {2, 1}};
    auto pheno_classification = kmer_classifier.count_kmer_per_genome_and_classify_phenotype(idx[0], phenotype_freqs, genome_to_phenotype_map);
    PhenotypeClass type = std::get<1>(pheno_classification).first;

    ASSERT_EQ(type, PhenotypeClass::SHARED);
}

TEST(testKmerClassifierWithSpecPhenotype, testCountSpecificPhenotypesCorrectly) {
    typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple_test;
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper, 4, 1, 4);

    Label genome_one_name = std::string("/0_contig/t");
    Label genome_two_name = std::string("/1_contig/t");
    Label genome_three_name = std::string("/2_contig");

    size_t genome_one_kmer_count = 3;
    size_t genome_two_kmer_count = 4;
    size_t genome_three_kmer_count = 5;

    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));
    auto third_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_three_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple_test>({first_genome_counts, second_genome_counts, third_genome_counts});
    auto idx = std::vector<node_index_kmer>({1});

    //EXPECT_CALL(wrapper, get_kmer_frequencies(idx)).WillOnce(testing::Return(frequencies_1));

    std::vector<int> phenotype_freqs = {1, 3};
    std::map<int, int> genome_to_phenotype_map = { {0, 1}, {1, 1}, {2, 1}, {3, 0}};

    auto pheno_classification = kmer_classifier.count_kmer_per_genome_and_classify_phenotype(idx[0], phenotype_freqs, genome_to_phenotype_map);
    PhenotypeClass type = std::get<1>(pheno_classification).first;
    ASSERT_EQ(type, PhenotypeClass::SPECIFIC);
}

TEST(testKmerClassifierWithExclusivePhenotype, testCountExclusivePhenotypesCorrectly) {
    typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple_test;
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper, 4, 1, 4);

    Label genome_one_name = std::string("/0_contig/t");
    Label genome_two_name = std::string("/1_contig/t");

    size_t genome_one_kmer_count = 3;
    size_t genome_two_kmer_count = 4;

    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple_test>({first_genome_counts, second_genome_counts});
    auto idx = std::vector<node_index_kmer>({1});

    //EXPECT_CALL(wrapper, get_kmer_frequencies(idx)).WillOnce(testing::Return(frequencies_1));

    std::vector<int> phenotype_freqs = {1, 3};
    std::map<int, int> genome_to_phenotype_map = { {0, 1}, {1, 1}, {2, 1}, {3, 0}};
    auto pheno_classification = kmer_classifier.count_kmer_per_genome_and_classify_phenotype(idx[0], phenotype_freqs, genome_to_phenotype_map);
    PhenotypeClass type = std::get<1>(pheno_classification).first;
    ASSERT_EQ(type, PhenotypeClass::EXCLUSIVE);
}


TEST(testKmerClassifierWithPhenotype, testCountSharedPhenotypesCorrectly2) {
    typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple_test;
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper, 6, 1, 6);

    Label genome_one_name = std::string("/0_contig/t");
    Label genome_two_name = std::string("/1_contig/t");
    Label genome_three_name = std::string("/2_contig");
    Label genome_four_name = std::string("/3_contig/t");
    Label genome_five_name = std::string("/4_contig/t");
    Label genome_six_name = std::string("/5_contig");

    size_t genome_one_kmer_count = 0;
    size_t genome_two_kmer_count = 4;
    size_t genome_three_kmer_count = 5;
    size_t genome_four_kmer_count = 1;


    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));
    auto third_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_three_kmer_count}));
    auto fourth_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_four_kmer_count}));
    auto fifth_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto sixth_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_one_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple_test>({first_genome_counts, second_genome_counts, third_genome_counts, fourth_genome_counts, sixth_genome_counts});
    auto idx = std::vector<node_index_kmer>({1});

    //EXPECT_CALL(wrapper, get_kmer_frequencies(idx)).WillOnce(testing::Return(frequencies_1));

    std::vector<int> phenotype_freqs = {1, 2, 2, 1};
    std::map<int, int> genome_to_phenotype_map = { {0, 0}, {1, 1}, {2, 1}, {3, 4}, {4, 3}, {5, 3}};
    auto pheno_classification = kmer_classifier.count_kmer_per_genome_and_classify_phenotype(idx[0], phenotype_freqs, genome_to_phenotype_map);
    PhenotypeClass type = std::get<1>(pheno_classification).first;
    ASSERT_EQ(type, PhenotypeClass::SHARED);
}

TEST(testKmerClassifier, testThrowsExceptionAtInvalidGenomeNumber) {
    typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple_test;
    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper);

    Label genome_one_name = std::string("/0_xxx/t");
    Label genome_two_name = std::string("/1_xxx/t");
    Label genome_three_name = std::string("/2_xxg");

    size_t genome_one_kmer_count = 3;
    size_t genome_two_kmer_count = 4;
    size_t genome_three_kmer_count = 5;

    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));
    auto third_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_three_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple_test>({first_genome_counts, second_genome_counts, third_genome_counts});
    auto idx = std::vector<node_index_kmer>({1});

    //EXPECT_CALL(wrapper, get_kmer_frequencies(idx)).WillOnce(testing::Return(frequencies_1));

    ASSERT_THROW(kmer_classifier.count_kmer_per_genome(idx[0]), std::invalid_argument);
}

class TestKmerClassificationFixture : public ::testing::TestWithParam<std::tuple<KmerType, KmerClassifier::genomes_and_frequencies, std::vector<int>>> {};

INSTANTIATE_TEST_SUITE_P(
    IndividualKmerClassificationTests,
    TestKmerClassificationFixture,
    testing::Values(
        std::make_tuple<KmerType, KmerClassifier::genomes_and_frequencies, std::vector<int>>(
            KmerType::UNIQUE,
            std::vector<std::pair<int, int>>({
                std::make_pair(2, 5)}),
            std::vector<int>({0, 0, 5, 0})
            ),
        std::make_tuple(
            KmerType::CORE,
            std::vector<std::pair<int, int>>(
            {
                std::make_pair(0, 1),
                std::make_pair(1, 2),
                std::make_pair(2, 1),
                std::make_pair(3, 2)
            }),
            std::vector<int>({1, 2, 1, 2})
        ),
        std::make_tuple(
            KmerType::ACCESSORY,
            std::vector<std::pair<int, int>>(
                {std::make_pair(0, 1),
                    std::make_pair(2, 1),
                    std::make_pair(3, 2)}
                ),
                std::vector<int>({1, 0, 1, 2})
                )
                ));


TEST_P(TestKmerClassificationFixture, testClassifiersKmersCorrectly) {
    auto values = GetParam();
    auto kmer_type = std::get<0>(values);
    auto occurrences= std::get<1>(values);
    auto kmercounts = std::get<2>(values);

    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);
    KmerClassifier kmer_classifier(wrapper, 4, 1);

    auto classification = kmer_classifier.classify_kmers(kmercounts);
    KmerType kmer_type_result = std::get<0>(classification);
    KmerClassifier::genomes_and_frequencies occurrences_result = std::get<1>(classification);

    ASSERT_EQ(kmer_type_result, kmer_type);
    ASSERT_EQ(occurrences_result, occurrences);

}

TEST(TestKmerClassification, testFillCountMatrix) {

    typedef std::tuple<Label, size_t, std::vector<size_t>> kmer_tuple_test;

    Label genome_one_name = std::string("/0_contig/t");
    Label genome_two_name = std::string("/1_contig/t");
    Label genome_three_name = std::string("/3_contig");

    size_t genome_one_kmer_count = 3;
    size_t genome_two_kmer_count = 4;
    size_t genome_three_kmer_count = 5;

    auto first_genome_counts = std::make_tuple(genome_one_name, 1, std::vector<size_t>({genome_one_kmer_count}));
    auto second_genome_counts = std::make_tuple(genome_two_name, 1, std::vector<size_t>({genome_two_kmer_count}));
    auto third_genome_counts = std::make_tuple(genome_three_name, 1, std::vector<size_t>({genome_three_kmer_count}));

    kmer_frequencies frequencies_1 =  std::vector<kmer_tuple_test>({first_genome_counts, second_genome_counts, third_genome_counts});

    Label genome_one_name_freq_2 = std::string("/0_contig/t");
    Label genome_two_name_freq_2 = std::string("/1_contig/t");
    Label genome_three_name_freq_2 = std::string("/2_contig");
    Label genome_four_name_freq_2 = std::string("/3_contig");

    size_t genome_one_kmer_count_freq_2 = 3;
    size_t genome_two_kmer_count_freq_2 = 4;
    size_t genome_three_kmer_count_freq_2 = 5;
    size_t genome_four_kmer_count_freq_2 = 5;

    auto first_genome_counts_freq_2 = std::make_tuple(genome_one_name_freq_2, 1, std::vector<size_t>({genome_one_kmer_count_freq_2}));
    auto second_genome_counts_freq_2 = std::make_tuple(genome_two_name_freq_2, 1, std::vector<size_t>({genome_two_kmer_count_freq_2}));
    auto third_genome_counts_freq_2 = std::make_tuple(genome_three_name_freq_2, 1, std::vector<size_t>({genome_three_kmer_count_freq_2}));
    auto fourth_genome_counts_freq_2 = std::make_tuple(genome_four_name_freq_2, 1, std::vector<size_t>({genome_four_kmer_count_freq_2}));

    kmer_frequencies frequencies_2 =  std::vector<kmer_tuple>({first_genome_counts_freq_2,
        second_genome_counts_freq_2,
        third_genome_counts_freq_2,
        fourth_genome_counts_freq_2});


    Label genome_two_name_freq_3 = std::string("/1_contig/t");

    size_t genome_two_kmer_count_freq_3 = 111;

    auto second_genome_counts_freq_3 = std::make_tuple(genome_two_name_freq_3, 1, std::vector<size_t>({genome_two_kmer_count_freq_3}));

    kmer_frequencies frequencies_3 =  std::vector<kmer_tuple>({
        second_genome_counts_freq_3});

    auto idx = std::vector<node_index_kmer>({1});
    auto idx2 = std::vector<node_index_kmer>({2});
    auto idx3 = std::vector<node_index_kmer>({3});
    auto idx4 = std::vector<node_index_kmer>({4});

    mtg::graph::AnnotatedDBG*  graph = nullptr;
    MockGraphWrapper wrapper = MockGraphWrapper(*graph);

    EXPECT_CALL(wrapper, get_number_nodes()).WillOnce(testing::Return(
        5));

    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx))
    // .WillOnce(testing::Return(frequencies_1));
    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx2))
    // .WillOnce(testing::Return(frequencies_2));
    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx3))
    // .WillOnce(testing::Return(frequencies_1));
    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx4))
    // .WillOnce(testing::Return(frequencies_3));

    std::map<int, int*> intmap;
    std::map<int, int> intmap2;
    for (int i = 0; i < 10; i++) {
        intmap[i] = new int(i*2);
        intmap2[i] = i*2;
    }

    std::cout << *intmap[0] << std::endl;
    auto intmap3 = intmap2;
    KmerClassifier kmer_classifier(wrapper, 4, 1, 4);

    std::cout << "INTMAP" << std::endl;
    std::cout << intmap2[2] << std::endl;

    // auto kmer_map_t = kmer_classifier.get_kmer_map();
    // auto te = kmer_map_t["AAAAAAAAAAAAA"];
    //
    // kmer_classifier.create_kmer_classification_matrix();
    auto distinct_matrix = kmer_classifier.get_distinct_kmer_matrix();
    auto total_matrix = kmer_classifier.get_total_kmer_matrix();

    auto all_shared = kmer_classifier.get_all_shared_matrix();
    auto all_total = kmer_classifier.get_all_total_matrix();

    auto distinct_shared = kmer_classifier.get_distinct_shared_matrix();
    auto distinct_total = kmer_classifier.get_distinct_total_matrix();

    ASSERT_EQ(total_matrix.size(), 3);
    ASSERT_EQ(total_matrix[1][3], 10);
    ASSERT_EQ(total_matrix[2][1], 111);

    ASSERT_EQ(distinct_matrix.size(), 3);


    //testing the size of the distinct shared matrices, and whether it is triangular
    ASSERT_EQ(distinct_shared.size(), 4);
    for (int i = 0; i < (int) distinct_shared.size(); i++) {
        for (int j = 0; j < (int) distinct_shared.size(); j++) {
            ASSERT_EQ(all_shared[i][j], all_shared[j][i]);
            ASSERT_EQ(all_total[i][j], all_total[j][i]);
            ASSERT_EQ(distinct_shared[i][j], distinct_shared[j][i]);
            ASSERT_EQ(distinct_total[i][j], distinct_total[j][i]);

            GTEST_ASSERT_NE(distinct_shared[i][j], all_shared[i][j]);
        }
    }
    auto flat = kmer_classifier.flatten(distinct_shared);
    for (int i = 0; i < (int) distinct_shared.size(); i++) {
        for (int j = 0; j < (int) distinct_shared.size(); j++) {
            ASSERT_EQ(flat[i*4 + j], distinct_shared[i][j]);
        }
    }

    flat = kmer_classifier.flatten(distinct_total);
    for (int i = 0; i < (int) distinct_total.size(); i++) {
        for (int j = 0; j < (int) distinct_total.size(); j++) {
            ASSERT_EQ(flat[i*4 + j], distinct_total[i][j]);
        }
    }

    flat = kmer_classifier.flatten(all_shared);
    for (int i = 0; i < (int) all_shared.size(); i++) {
        for (int j = 0; j < (int) all_shared.size(); j++) {
            ASSERT_EQ(flat[i*4 + j], all_shared[i][j]);
        }
    }

    flat = kmer_classifier.flatten(all_total);
    for (int i = 0; i < (int) all_total.size(); i++) {
        for (int j = 0; j < (int) all_total.size(); j++) {
            ASSERT_EQ(flat[i*4 + j], all_total[i][j]);
        }
    }
}


TEST(TestKmerClassification, testGetFirstNonDummyNodeIndex) {
    std::shared_ptr<AnnotatedDBG> ptr {nullptr};
    auto graph = MockGraphWrapper(*ptr);
    //    EXPECT_CALL(wrapper, get_kmer_frequencies(idx)).WillOnce(testing::Return(frequencies_1));

    size_t idx_1{1};
    size_t idx_2{2};
    size_t idx_3{3};
    size_t idx_4{4};
    size_t idx_5{5};
    size_t idx_6{6};

    std::string firstDummy{"$$$$$"};
    std::string secondDummy{"$$$$A"};
    std::string thirdDummy{"$$$AA"};
    std::string fourthDummy{"$$AAA"};
    std::string fifthDummy{"$AAAA"};
    std::string non_dummy{"AAAAA"};

    //WillOnce(testing::Return(frequencies_3)
    EXPECT_CALL(graph, get_node_sequence(idx_1)).WillOnce(testing::Return(firstDummy));
    EXPECT_CALL(graph, get_node_sequence(idx_2)).WillOnce(testing::Return(secondDummy));
    EXPECT_CALL(graph, get_node_sequence(idx_3)).WillOnce(testing::Return(thirdDummy));
    EXPECT_CALL(graph, get_node_sequence(idx_4)).WillOnce(testing::Return(fourthDummy));
    EXPECT_CALL(graph, get_node_sequence(idx_5)).WillOnce(testing::Return(fifthDummy));
    EXPECT_CALL(graph, get_node_sequence(idx_6)).WillOnce(testing::Return(non_dummy));

    auto kmerClassifier = KmerClassifier(graph, 3, 1);

    size_t real_idx{kmerClassifier.get_first_real_node_idx()};

    ASSERT_EQ(real_idx, idx_6);
}

TEST(IntegrationTest, realTest) {
    std::string data_path = std::string("../../../patrick-pan-tools/chloroplast_DB");
        graph_glue glue = graph_glue(0, NULL);

        static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg(data_path);

        int genome_number = 4;
        auto wrapper = DeBruijnGraphWrapper(*graph);
        auto kmerClassifier = KmerClassifier(wrapper, genome_number, 1);
        kmerClassifier.set_num_genomes(genome_number);

        std::vector<node_index_kmer> vi{100, 101,102, 103, 104};
        //auto fkmers = kmerClassifier.get_kmer_frequencies(vi);
        //kmerClassifier.create_kmer_classification_matrix(); //TODO: Overload this.

        size_t initial_node_idx{kmerClassifier.get_first_real_node_idx()};
        std::cout << "Initial node index: " << initial_node_idx << std::endl;
        kmerClassifier.create_kmer_classification_matrix_parallel(initial_node_idx);

        auto e {KmerClassifierAdapter::export_matrix(kmerClassifier)};
        std::cout << e->ids[0].number_ids << std::endl;

}

TEST(testPangenomeStructureKmer, testInitializeCoreKmers) {
    //TODO: Modify this test to use bitset freqs.
    int loops{100};
    std::vector<kmer_frequencies> frequencies = createMockKmerFreqs();

    std::cout <<  "Freqs size:  " << frequencies.size() << std::endl;

    node_index idx1{2};
    node_index idx2{3};

    std::vector<node_index> idx1_vec{std::vector<node_index>({idx1})};
    std::vector<node_index> idx2_vec{std::vector<node_index>({idx2})};

    AnnotatedDBG* graph = nullptr;
    MockGraphWrapper wrapper{*graph};

    int core_threshold{4};
    int unique_threshold{1};
    int genome_number{4};
    KmerClassifier kmer_classifier(wrapper, core_threshold, unique_threshold, genome_number);

    std::vector<int> v=std::vector<int>(4, 5);

    kmerCollector collector;
    collector.core_loops = std::vector<std::vector<int>>(loops, std::vector<int>(genome_number - 1, 0));
    collector.accessory_loops = std::vector<std::vector<int>>(loops, std::vector<int>(genome_number - 1, 0));
    collector.unique_loops = std::vector<std::vector<int>>(loops, std::vector<int>(genome_number - 1, 0));
    collector.freqs = boost::dynamic_bitset<>(2*genome_number);

    const std::vector<unsigned long long> all_node_ids{idx1, idx2};

    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx1_vec)).WillOnce(testing::Return(frequencies[0]));
    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx2_vec)).WillOnce(testing::Return(frequencies[1]));
    kmerCollector acc_core_frequencies_and_collector{ kmer_classifier.initialize_kmer_frequencies(collector, all_node_ids)};


    for (size_t i = 0; i < static_cast<size_t> (loops); i++) {
        ASSERT_EQ(acc_core_frequencies_and_collector.core_loops[i][genome_number - 2], 1);
        ASSERT_EQ(acc_core_frequencies_and_collector.accessory_loops[i][genome_number - 2], 1);
    }

    std::vector<int> expected_freq_non_core{3, 4, 0, 5};
}

TEST(testPangenomeStructureKmer, testInitializeKmersWithBitvector) {
    std::vector<kmer_frequencies> frequencies = createMockKmerFreqs();
    int genome_number{4};
    AnnotatedDBG* graph = nullptr;
    MockGraphWrapper wrapper{*graph};

    int core_threshold{4};
    int unique_threshold{1};
    KmerClassifier kmer_classifier(wrapper, core_threshold, unique_threshold, genome_number);
    boost::dynamic_bitset<> bit_freqs(2*genome_number);

    node_index idx1{2};
    node_index idx2{3};

    const std::vector<unsigned long long> all_node_ids{idx1, idx2};

    std::vector<node_index> idx1_vec{std::vector<node_index>({idx1})};
    std::vector<node_index> idx2_vec{std::vector<node_index>({idx2})};

    kmerCollector collector;
    collector.core_loops = std::vector<std::vector<int>>(5, std::vector<int>(genome_number - 1, 0));
    collector.accessory_loops = std::vector<std::vector<int>>(5, std::vector<int>(genome_number - 1, 0));
    collector.unique_loops = std::vector<std::vector<int>>(5, std::vector<int>(genome_number - 1, 0));
    collector.freqs = boost::dynamic_bitset<>(2*genome_number);

    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx1_vec)).WillOnce(testing::Return(frequencies[0]));
    // EXPECT_CALL(wrapper, get_kmer_frequencies(idx2_vec)).WillOnce(testing::Return(frequencies[1]));

    kmer_classifier.initialize_kmer_frequencies_bitvector(collector, all_node_ids);

    ASSERT_EQ(collector.freqs[0], 1);
    ASSERT_EQ(collector.freqs[1], 1);
    ASSERT_EQ(collector.freqs[2], 0);
    ASSERT_EQ(collector.freqs[3], 1);

    ASSERT_EQ(collector.freqs[4], 1);
    ASSERT_EQ(collector.freqs[5], 1);
    ASSERT_EQ(collector.freqs[6], 1);
    ASSERT_EQ(collector.freqs[7], 1);
}


TEST(IntegrationTest, testGetUnitigs) {
    std::string data_path = std::string("../../../patrick-pan-tools/yeast_10_DB");
    graph_glue glue = graph_glue(0, NULL);

    static std::shared_ptr<AnnotatedDBG> graph = glue.load_dbg(data_path);

    int genome_number = 10;
    auto wrapper = DeBruijnGraphWrapper(*graph);
    auto kmerClassifier = KmerClassifier(wrapper, genome_number, 1);
    kmerClassifier.set_num_genomes(genome_number);

    // std::vector<node_index_kmer> vi{100, 101,102, 103, 104};
    // auto fkmers = kmerClassifier.get_kmer_frequencies(vi);
    // //kmerClassifier.create_kmer_classification_matrix(); //TODO: Overload this.
    //
    // size_t initial_node_idx{kmerClassifier.get_first_real_node_idx()};
    // std::cout << "Initial node index: " << initial_node_idx << std::endl;
    // kmerClassifier.create_kmer_classification_matrix_parallel(initial_node_idx);
    //
    // auto e {KmerClassifierAdapter::export_matrix(kmerClassifier)};
    // std::cout << e->ids[0].number_ids << std::endl;


    std::mutex seq_mutex;
    uint64_t num_kmers{0};
    uint64_t num_bp{0};
    uint64_t num_unitigs{0};
    std::vector<std::string> first_kmer{};
    std::vector<int> lengths{};
    unsigned int K_size{ static_cast<unsigned int>(wrapper.get_K()) };
    unsigned int num_threads{8};
    set_num_threads(num_threads);
    auto calling_function = [&](const std::string &contig, const auto &) {
                std::lock_guard<std::mutex> lock(seq_mutex);
                 //std::cout << contig << std::endl;
                 num_bp += contig.size();
                 num_kmers += contig.size() - K_size + 1;
                num_unitigs += 1;

                first_kmer.emplace_back(contig.substr(0, K_size));
                lengths.emplace_back(contig.size() - K_size + 1);
             };
    wrapper.get_graph()->get_graph().call_unitigs(calling_function, num_threads, 1,wrapper.get_graph()->get_graph().get_mode() == DeBruijnGraph::CANONICAL );
    // for (const auto &kmer : first_kmer) {
    //     std::cout << kmer << std::endl;
    // }

    auto cum_count{[&](const auto& v) {
        int cum{0};
        for (const auto& l : v) {
            cum +=l;
        }
        return cum;
    }};

    int cum_l{cum_count(lengths)};
    std::cout << "Cum length are: " << cum_l << std::endl;
}

TEST(realtest, testUnitigsunitgs) {

    const std::string app_name("metagraph_DNA");
    const std::string graph_name("main_graph_primary.dbg");
    //std::cout << database_path << std::endl;
    auto app_string [[maybe_unused]]= graph_glue::extract_child_from_build_dir(app_name);
    //char* arg_app = (char*) app_string.c_str();
    std::cout << app_string << std::endl;

    //auto graph_string[[maybe_unused]] = graph_glue::extract_child_from_current_dir(graph_name, database_path);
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
    auto config = std::make_unique<mtg::cli::Config>(argc, argv);

    mtg::cli::clean_graph(config.get());
}


TEST(test_kmer_classifier, testSetGenomeToIdxMap) {
    std::string database_path{"/path/to/genome_number/"};
    int genome_number{4};
    AnnotatedDBG* graph = nullptr;
    MockGraphWrapper wrapper{*graph};

    int core_threshold{4};
    int unique_threshold{1};
    KmerClassifier kmer_classifier(wrapper, core_threshold, unique_threshold, genome_number, database_path);
    auto g_to_idx_map{kmer_classifier.get_kmer_map()};
    for (int i = 0; i < genome_number; i++) {
        std::string key{database_path + "/" + std::to_string(i) + "_contig.fasta.gz"};
        ASSERT_EQ(g_to_idx_map[key], i);
    }
}
