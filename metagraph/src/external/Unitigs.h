//
// Created by Patrick Flege on 09/12/2026.
//

#ifndef PANTOOLS_UNITIGS_H
#define PANTOOLS_UNITIGS_H
#include "KmerClassifier.hpp"
#include "pangenome_structure.h"
#include "cli/DeBruijnGraphWrapper.h"
#include "common/threads/threading.hpp"


#include <cassert>
#include <vector>
namespace unitigs {


/**
 * @brief Helper struct to get all data for unitigs
 */
struct unitig {
    std::vector<size_t> frequencies;
    int length;
};

/**
     * @brief Counts the frequencies for regular unitigs. Returns a single vector, as all frequencies contain only single number.
     **/
inline std::vector<size_t>& count_kmer_per_genome_regular(std::vector<std::tuple<std::string, size_t, std::vector<size_t>>>& freqs,
    std::map<std::string, int>& genome_map, std::vector<size_t>& kmer_counts) {
    for (size_t i = 0; i < freqs.size(); i++) {
        auto genome_name = std::get<0>(freqs[i]);
        auto genome_no = genome_map[genome_name];
        //std::cout << genome_no << ", ";
        if (genome_no == -1)
            throw std::invalid_argument("Invalid genome number");
        auto genome_count = std::get<2>(freqs[i])[0];
        size_t genome_count_int = genome_count;
        // if (genome_no == 1)
        //     if (genome_count_int > 1)
        //         std::cout << genome_count_int << std::endl;
        //std::cout << "count: " << genome_count_int << std::endl;

        kmer_counts[genome_no] = genome_count_int;

    }
    //std::cout << "Returning regular counts!" << std::endl;
    return kmer_counts;
}


/**
     * @brief Counts the frequencies for regular unitigs. Returns a single vector, as all frequencies contain only single number.
     * @param freqs frequencies of kmers, vector of tuples of strings, size_t, and vector (actual freqs for kmer)
     * @param genome_map mapping for genome-names to indices in the kmer-count vector
     * @param kmer_counts vector to hold kmers
     * @param cur_kmer Currently iterated through kmer
     **/
inline std::vector<size_t>& count_kmer_per_genome_irregular(std::vector<std::tuple<std::string, size_t, std::vector<size_t>>>& freqs,
    std::map<std::string, int>& genome_map,
    std::vector<size_t>& kmer_counts,
    size_t cur_kmer) {

    for (size_t i = 0; i < freqs.size(); i++) {
        auto& genome_name = std::get<0>(freqs[i]);
        auto genome_no = genome_map[genome_name];
        if (genome_no == -1)
            throw std::invalid_argument("Invalid genome number");
        auto& extracted_freqs{(std::get<2>(freqs[i]))};
        auto genome_count = extracted_freqs[cur_kmer];
        size_t genome_count_int = genome_count;
        kmer_counts[genome_no] = genome_count_int;
    }
    return kmer_counts;
}

/**
* @brief Counts the frequencies for irregular unitigs. Returns a vector of vectors, as all frequencies are potentially distinct
**/
inline std::vector<std::vector<size_t>>& count_kmer_per_genome_irregular(std::vector<std::tuple<std::string, size_t, std::vector<size_t>>> freqs,
    std::map<std::string, int>& genome_map, std::vector<std::vector<size_t>>& individual_kmer_counts, int number_of_kmers) {
    for (int j = 0; j < number_of_kmers; j++) {
        for (size_t i = 0; i < freqs.size(); i++) {
            auto genome_name = std::get<0>(freqs[i]);
            auto genome_no = genome_map[genome_name];
            //std::cout << genome_name << ", ";
            //std::cout << genome_no << ", ";
            if (genome_no == -1)
                throw std::invalid_argument("Invalid genome number");
            auto genome_count = std::get<2>(freqs[i])[j];
            size_t genome_count_int = genome_count;
            // if (genome_no == 1)
            //     if (genome_count_int > 1)
            //         std::cout << genome_count_int << std::endl;
            //std::cout << "count: " << genome_count_int << std::endl;
            individual_kmer_counts[j][genome_no] = genome_count_int;
        }
        //std::cout << "Next row!" << std::endl;
    }

    //std::cout << "Returning irregular counts!" << std::endl;
    return individual_kmer_counts;
}

/**
     * @brief Fills the necessary vectors for kmer-classification.
     * @param freqs kmer-frequencies
     * @param unitig_lengths vector of lengths of unitigs
     * @param kmer_counts vector of vectors, containing the freuqencies for unitigs
     * @param genome_number number of genomes in the pangenome
     * @param genome_map mapping for genome-names to indices in the kmer-count vector
     *
     **/
inline void create_unitig_kmer_counts_regular(std::vector<std::tuple<std::string, size_t, std::vector<size_t>>>& freqs,
    std::vector<int>& unitig_lengths,
    std::vector<std::vector<size_t>>& kmer_counts,
    int genome_number,
    std::map<std::string, int>& genome_map) {
    std::vector<size_t> kmer_counts_temp(genome_number, 0);
    kmer_counts.emplace_back(count_kmer_per_genome_regular(freqs, genome_map, kmer_counts_temp));
    unitig_lengths.emplace_back(std::get<2>(freqs[0]).size());
}

/**
     * @brief Fills the necessary vectors for kmer-classification using a 'unitig' info container.
     * @param unitig transfer object holding freq- and length info
     * @param genome_map mapping for genome-names to indices in the kmer-count vector
     *
     **/
inline unitig& create_unitig_kmer_counts_regular(std::vector<std::tuple<std::string, size_t, std::vector<size_t>>>& freqs, unitig& unitig,
    std::map<std::string, int>& genome_map) {
    unitig.frequencies = count_kmer_per_genome_regular(freqs, genome_map, unitig.frequencies);
    unitig.length = std::get<2>(freqs[0]).size();
    return unitig;
}

/**
  * @brief Fills the necessary vectors for kmer-classification.
  * @param freqs kmer-frequencies
  * @param unitig_lengths vector of lengths of unitigs
  * @param kmer_counts vector of vectors, containing the freuqencies for unitigs
  * @param genome_number number of genomes in the pangenome
  * @param genome_map mapping for genome-names to indices in the kmer-count vector
  *
  **/
inline void create_unitig_kmer_counts_irregular(std::vector<std::tuple<std::string, size_t,
    std::vector<size_t>>>& freqs,
    std::vector<int>& unitig_lengths,
    std::vector<std::vector<size_t>>& kmer_counts,
    int genome_number,
    std::map<std::string, int>& genome_map) {

    int number_of_kmers = std::get<2>(freqs[0]).size();
    std::vector<std::vector<size_t>> kmer_counts_temp(
        number_of_kmers, std::vector<size_t>(genome_number, 0)
        );
    //std::cout << "Start irregular" << std::endl;
    auto individual_counts {count_kmer_per_genome_irregular(freqs, genome_map, kmer_counts_temp, number_of_kmers)};
    kmer_counts.insert(kmer_counts.end(), individual_counts.begin(), individual_counts.end());

    for (int i = 0; i < number_of_kmers; i++) {
        unitig_lengths.emplace_back(1);
    }
    //std::cout << "End irregular" << std::endl;

}
/**
  * @brief Fills the necessary vectors for kmer-classification.
  * @param freqs kmer-frequencies
  * @param unitig unitig-info container, for kmer-counts and unitig length
  * @param genome_map mapping for genome-names to indices in the kmer-count vector
  * @param kmer_idx index for looping through frequencies to get specified <it>k</it>-mer
  *
  **/
inline unitig& create_unitig_kmer_counts_irregular(std::vector<std::tuple<std::string, size_t,
    std::vector<size_t>>>& freqs,
    unitig& unitig,
    std::map<std::string, int>& genome_map,
    size_t kmer_idx) {
    //std::cout << "Start irregular:" << std::endl;
    //std::cout << freqs.size() << std::endl;
    unitig.frequencies = count_kmer_per_genome_irregular(freqs, genome_map, unitig.frequencies, kmer_idx);
    unitig.length = 1;
    return unitig;
}

/**
    @brief checks if all entries in a unitig are the same
    **/
inline bool unitigs_are_uniform(const std::vector<unsigned long>& freqs) {
    bool result{false};
    if (std::adjacent_find(freqs.begin(), freqs.end(), std::not_equal_to<int>()) == freqs.end()) {
        result = true;
    }
    return result;
}

/**
         * @brief Checks if all unitigs are regular, so all elements are equal within single unitigs, and between, for a given vector of frequencies
    */
inline bool unitigs_are_regular(const std::vector<std::tuple<std::string, size_t, std::vector<size_t>>>& freqs) {
    //std::cout << "Start regular" << std::endl;
    for (size_t i = 0; i < freqs.size(); i++) {
        if (!unitigs_are_uniform(std::get<2>(freqs[i]))) {
            return false;
        }
    }
    //std::cout << "End regular" << std::endl;

    return true;
}


inline std::vector<std::vector<size_t>>& classify_kmers(
        DeBruijnGraphWrapper& graph_wrapper,
        KmerClassifier& classifier,
        std::vector<int>& unitig_lengths, std::vector<std::vector<size_t>>& kmer_counts) {

    shared_ptr<mtg::graph::DeBruijnGraph> graph = graph_wrapper.get_graph_ptr();
    //graph = graph_wrapper.get_graph()->get_graph();
    //auto graph = std::make_shared<mtg::graph::DeBruijnGraph>(
    //(mtg::graph::DBGSuccinct)graph_wrapper.get_graph()->get_graph());


    auto call_clean_contigs = [&](auto callback, size_t num_threads) { //TODO: This is called from the 'dump_contigs' method
        graph->call_unitigs(callback,
                            num_threads,
                            1,
                            graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);


    };

    //auto unitigs_reg =unitigs::unitigs_are_regular;
    int irreg_count{0};
    auto dump_contigs_to_fasta = [&](auto&& call_contigs) {
        std::mutex seq_mutex;
        //std::string fasta_fname;


        // mtg::seq_io::FastaWriter writer(outfbase, config->header,
        //                    config->enumerate_out_sequences,
        //                    get_num_threads() > 1);
        //TODO: I suspect that thjis is the lambda/callback that is given to the call_clean_contigs, so the call_contigs is that and input is given...
        size_t num_unitigs{};
        unsigned long long node_index{1};

        classifier.initialize_classification_matrices();
        classifier.initialize_kmer_collector();

        unitig unit{.frequencies = std::vector<size_t>(classifier.get_num_genomes(), 0), .length = 0};

        call_contigs([&](const std::string &contig, const auto &) {
            auto kmer_freqs{graph_wrapper.get_kmer_frequencies(std::string_view(contig))};
            std::lock_guard<std::mutex> lock(seq_mutex);


            num_unitigs += 1;
            if (!kmer_freqs.empty()) {
                bool are_regular = unitigs_are_regular(kmer_freqs);
                if (!are_regular) {
                    //std::get<2>(freqs[0]).size()
                    size_t number_kmers{std::get<2>(kmer_freqs[0]).size()};
                    for (size_t k_idx = 0; k_idx < number_kmers; k_idx++) {
                        unitigs::create_unitig_kmer_counts_irregular(kmer_freqs, unit, classifier.get_kmer_map(), k_idx);
                        //unit = unitigs::create_unitig_kmer_counts_irregular(kmer_freqs, unit, classifier.get_kmer_map());
                        classifier.classify_kmers_with_unitigs(unit.frequencies, unit.length, node_index);
                        node_index += 1;
                        irreg_count++;
                        std::fill(unit.frequencies.begin(), unit.frequencies.end(), 0);
                        unit.length = 0;
                    }

                } else {
                    unitigs::create_unitig_kmer_counts_regular(kmer_freqs,
                        unit, classifier.get_kmer_map());
                    classifier.classify_kmers_with_unitigs(unit.frequencies, unit.length, node_index);
                    node_index += 1;
                    std::fill(unit.frequencies.begin(), unit.frequencies.end(), 0);
                    unit.length = 0;

                }
                if (node_index%2000000 == 0) {
                   std::cout << "Current node_index: " << node_index << std::endl;
               }
                num_unitigs += 1;
            }
        }, get_num_threads());
    };

    //assert(config->count_slice_quantiles.size() >= 2);
    dump_contigs_to_fasta(call_clean_contigs); //TODO: This section is where the flow for extracting the unitigs starts
    std::cout << "Number of unitigs: " << std::to_string(unitig_lengths.size()) << std::endl;
    std::cout << "Irregular unitigs: " << std::to_string(irreg_count) << std::endl;
    return kmer_counts;
}



inline int extract_presence_absence_unitigs_better(
        DeBruijnGraphWrapper& graph_wrapper,
        KmerClassifier& classifier,
        std::map<std::string, int>& genome_to_idx_map,
        std::vector<KmerType>& kmer_types,
        std::vector<int>& unitig_lengths, boost::dynamic_bitset<>& bs) {

    auto graph = graph_wrapper.get_graph_ptr();

    //auto graph = mtg::cli::load_critical_dbg(files.at(0));

    if (graph->get_mode() == mtg::graph::DeBruijnGraph::PRIMARY) {
        std::cout << "Cleaning primary graphs is not recommended."
                     " Consider building a canonical graph for cleaning instead." << std::endl;
    }

    auto call_clean_contigs = [&](auto callback, size_t num_threads) { //TODO: This is called from the 'dump_contigs' method
        graph->call_unitigs(callback,
                            num_threads,
                            1,
                            graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);

    };


    //min-tip-size = 1

    auto dump_contigs_to_fasta = [&](auto&& call_contigs) {
        std::mutex seq_mutex;


        // mtg::seq_io::FastaWriter writer(outfbase, config->header,
        //                    config->enumerate_out_sequences,
        //                    get_num_threads() > 1);
        //TODO: I suspect that thjis is the lambda/callback that is given to the call_clean_contigs, so the call_contigs is that and input is given...
        int k_size = graph->get_k();
        int total_bases{0};
        int bit_offset{0};
        call_contigs([&](const std::string &contig, const auto &) {
            //std::cout << "New contig! " << std::endl;
            const kmer_frequencies& frequencies{graph_wrapper.get_kmer_frequencies(std::string_view(contig))};
            //TODO: Make one big bitvector before based on number . Throw away rest.
            std::lock_guard<std::mutex> lock(seq_mutex);

            if (!frequencies.empty()) {
                bool are_regular = unitigs_are_regular(frequencies);
                if (!are_regular) {
                    size_t number_kmers{std::get<2>(frequencies[0]).size()};
                    for (size_t k_idx = 0; k_idx < number_kmers; k_idx++) {
                        //std::cout << "IrRegular" << std::endl;

                        //std::cout << k_idx << std::endl;
                        auto type{pangenome_structure::presence_absence_classification_single_kmer(frequencies, k_idx, bs, bit_offset, genome_to_idx_map, classifier)};
                        kmer_types.emplace_back(type);
                        unitig_lengths.emplace_back(1);
                        bit_offset++;

                    }
                } else {
                    auto type{pangenome_structure::presence_absence_classification_single_kmer(frequencies, 0, bs, bit_offset, genome_to_idx_map, classifier)};
                    kmer_types.emplace_back(type);
                    unitig_lengths.emplace_back(contig.size() - k_size  + 1);
                    bit_offset++;
                }
                if (bit_offset%2000000 == 0) {
                    std::cout << "Current bitoffset: " << bit_offset << std::endl;
                }
            }

            //
            // auto type{classifier.presence_absence_classification_kmer(frequencies, first_kmer_sv, bs, bit_offset, genome_to_idx_map)};
            // kmer_types.emplace_back(type);
            // bit_offset++;
            // num_unitigs += 1;
            //
            // //std::cout << "First kmer: " << contig.substr(0, graph->get_k()) <<  std::endl;
            // auto prev_freq = classifier.count_kmer_per_genome(contig.substr(0, graph->get_k()));
            // std::string_view contig_view{contig};
            // unsigned long prev_mid{100000};
            // //std::cout << "current contig: " << contig_view << std::endl;
            // auto kmer_freq_vec{graph_wrapper.get_kmer_frequencies(contig_view)};
            // for (auto freq_per_genome : kmer_freq_vec) {
            //     auto r = std::get<0>(freq_per_genome);
            //     // std::cout << "genome string: " << r << std::endl;
            //      //int g_idx{genome_to_idx_map[r]};
            //     auto middle = std::get<1>(freq_per_genome);
            //     // std::cout << "middle: " << middle << std::endl;
            //     // auto counts = std::get<2>(freq_per_genome);
            //     // for (auto freq : counts) {
            //     //     std::cout << "freq: " << freq << std::endl;
            //     // }
            //     if ((prev_mid != 100000 ) && prev_mid != middle) {
            //         std::cout << "Unequal freq! " << prev_mid << std::endl;
            //         std::cout << "Prev: " << prev_mid << std::endl;
            //         std::cout << "Current: " << middle << std::endl;
            //         std::cout << "Unequal contig: " << contig << std::endl;
            //     }
            //     prev_mid = middle;
            // }


            // for (size_t j = 1; j < contig.size() - k_size + 1; ++j) {
            //     auto cur_kmer{contig.substr(j, k_size)};
            //     std::cout << "Current kmer: " << cur_kmer <<  std::endl;
            //     std::ostringstream ss;
            //     auto cur_freq = classifier.count_kmer_per_genome(cur_kmer);
            //     assert(cur_freq == prev_freq);
            //     std::cout << " The same? " << boolalpha << (cur_freq == prev_freq ? "Yes" : "No") << std::endl;
            //     prev_freq = cur_freq;
            //
            //     std::copy(prev_freq.begin(), prev_freq.end() -1 , std::ostream_iterator<int>(ss, ","));
            //     ss << prev_freq.back();
            //     std::cout << ss.str() << std::endl;
            // }
            //std::cout << "Ending unitig!" << config << std::endl;
            //first_kmer.emplace_back(contig.substr(0, graph->get_k()));
            //unitig_lengths.emplace_back(contig.size() - k_size  + 1);
            total_bases += contig.size() - k_size + 1;
        }, get_num_threads());
        std::cout << "Total bases: " <<total_bases << std::endl;
    };

    //assert(config->count_slice_quantiles.size() >= 2);
    dump_contigs_to_fasta(call_clean_contigs); //TODO: This section is where the flow for extracting the unitigs starts


    return 1;
}


inline int extract_presence_absence_unitigs(mtg::cli::Config *config,
        DeBruijnGraphWrapper& graph_wrapper,
        KmerClassifier& classifier,
        std::map<std::string, int>& genome_to_idx_map,
        std::vector<KmerType>& kmer_types,
        std::vector<int>& unitig_lengths, boost::dynamic_bitset<>& bs) {

    assert(config);

    const auto &files = config->fnames;

    assert(files.size() == 1);
    assert(config->outfbase.size());

    config->min_count = std::max(1u, config->min_count);

    if (!config->to_fasta) {

        exit(1);
    }

    auto graph = mtg::cli::load_critical_dbg(files.at(0));

    if (graph->get_mode() == mtg::graph::DeBruijnGraph::PRIMARY) {
        std::cout << "Cleaning primary graphs is not recommended."
                     " Consider building a canonical graph for cleaning instead." << std::endl;
    }

    auto call_clean_contigs = [&](auto callback, size_t num_threads) { //TODO: This is called from the 'dump_contigs' method
        graph->call_unitigs(callback,
                            num_threads,
                            config->min_tip_size,
                            graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);

    };



    auto dump_contigs_to_fasta = [&](const std::string &outfbase, auto&& call_contigs) {
        std::mutex seq_mutex;
        std::string fasta_fname;


        mtg::seq_io::FastaWriter writer(outfbase, config->header,
                           config->enumerate_out_sequences,
                           get_num_threads() > 1);
        //TODO: I suspect that thjis is the lambda/callback that is given to the call_clean_contigs, so the call_contigs is that and input is given...
        int k_size = graph->get_k();
        int total_bases{0};
        int bit_offset{0};
        int num_unitigs{};
        call_contigs([&](const std::string &contig, const auto &) {
            std::cout << "New contig! " << std::endl;
            std::string_view first_kmer_sv{contig.substr(0, graph->get_k())};
            kmer_frequencies frequencies{graph_wrapper.get_kmer_frequencies(first_kmer_sv)};
            //TODO: Make one big bitvector before based on number . Throw away rest.
            std::lock_guard<std::mutex> lock(seq_mutex);
            auto type{classifier.presence_absence_classification_kmer(frequencies, first_kmer_sv, bs, bit_offset, genome_to_idx_map)};
            kmer_types.emplace_back(type);
            bit_offset++;
            num_unitigs += 1;

            //std::cout << "First kmer: " << contig.substr(0, graph->get_k()) <<  std::endl;
            auto prev_freq = classifier.count_kmer_per_genome(contig.substr(0, graph->get_k()));
            std::string_view contig_view{contig};
            unsigned long prev_mid{100000};
            //std::cout << "current contig: " << contig_view << std::endl;
            auto kmer_freq_vec{graph_wrapper.get_kmer_frequencies(contig_view)};
            for (auto freq_per_genome : kmer_freq_vec) {
                auto r = std::get<0>(freq_per_genome);
                // std::cout << "genome string: " << r << std::endl;
                 //int g_idx{genome_to_idx_map[r]};
                auto middle = std::get<1>(freq_per_genome);
                // std::cout << "middle: " << middle << std::endl;
                // auto counts = std::get<2>(freq_per_genome);
                // for (auto freq : counts) {
                //     std::cout << "freq: " << freq << std::endl;
                // }
                if ((prev_mid != 100000 ) && prev_mid != middle) {
                    std::cout << "Unequal freq! " << prev_mid << std::endl;
                    std::cout << "Prev: " << prev_mid << std::endl;
                    std::cout << "Current: " << middle << std::endl;
                    std::cout << "Unequal contig: " << contig << std::endl;
                }
                prev_mid = middle;
            }


            // for (size_t j = 1; j < contig.size() - k_size + 1; ++j) {
            //     auto cur_kmer{contig.substr(j, k_size)};
            //     std::cout << "Current kmer: " << cur_kmer <<  std::endl;
            //     std::ostringstream ss;
            //     auto cur_freq = classifier.count_kmer_per_genome(cur_kmer);
            //     assert(cur_freq == prev_freq);
            //     std::cout << " The same? " << boolalpha << (cur_freq == prev_freq ? "Yes" : "No") << std::endl;
            //     prev_freq = cur_freq;
            //
            //     std::copy(prev_freq.begin(), prev_freq.end() -1 , std::ostream_iterator<int>(ss, ","));
            //     ss << prev_freq.back();
            //     std::cout << ss.str() << std::endl;
            // }
            //std::cout << "Ending unitig!" << config << std::endl;
            //first_kmer.emplace_back(contig.substr(0, graph->get_k()));
            unitig_lengths.emplace_back(contig.size() - k_size  + 1);
            total_bases += contig.size() - k_size + 1;
        }, get_num_threads());
        std::cout << "Total bases: " <<total_bases << std::endl;
    };

    assert(config->count_slice_quantiles.size() >= 2);
    dump_contigs_to_fasta(config->outfbase, call_clean_contigs); //TODO: This section is where the flow for extracting the unitigs starts


    return 1;
}

inline std::pair<std::vector<std::string>, std::vector<int>> extract_start_kmers_and_lengths_unitig(mtg::cli::Config *config,
        DeBruijnGraphWrapper& graph_wrapper,
        KmerClassifier& classifier,
        std::vector<std::string>& first_kmers,
        std::vector<int>& unitig_lengths) {
    assert(config);

    const auto &files = config->fnames;

    assert(files.size() == 1);
    assert(config->outfbase.size());

    config->min_count = std::max(1u, config->min_count);

    if (!config->to_fasta) {

        exit(1);
    }
    std::cout << "Loaded file:" << std::endl;
    std::cout << files.at(0) << std::endl;
    shared_ptr<mtg::graph::DeBruijnGraph> graph = mtg::cli::load_critical_dbg(files.at(0));
    //auto graph = std::make_shared<mtg::graph::DeBruijnGraph>(
    //(mtg::graph::DBGSuccinct)graph_wrapper.get_graph()->get_graph());

    if (graph->get_mode() == mtg::graph::DeBruijnGraph::PRIMARY) {
        std::cout << "Cleaning primary graphs is not recommended."
                     " Consider building a canonical graph for cleaning instead." << std::endl;
    }

    auto call_clean_contigs = [&](auto callback, size_t num_threads) { //TODO: This is called from the 'dump_contigs' method
        graph->call_unitigs(callback,
                            num_threads,
                            config->min_tip_size,
                            graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);


    };



    auto dump_contigs_to_fasta = [&](const std::string &outfbase, auto&& call_contigs) {
        std::mutex seq_mutex;
        std::string fasta_fname;


        mtg::seq_io::FastaWriter writer(outfbase, config->header,
                           config->enumerate_out_sequences,
                           get_num_threads() > 1);
        //TODO: I suspect that thjis is the lambda/callback that is given to the call_clean_contigs, so the call_contigs is that and input is given...
        int k_size = graph->get_k();
        size_t num_unitigs{};
        call_contigs([&](const std::string &contig, const auto &) {
            //std::string_view first_kmer_sv{contig.substr(0, graph->get_k())};
            //kmer_frequencies frequencies{graph_wrapper.get_kmer_frequencies(first_kmer_sv)};
            //TODO: Make one big bitvector before based on number . Throw away rest.
                //std::cout << contig.substr(0, graph->get_k()) << std::endl;
            std::lock_guard<std::mutex> lock(seq_mutex);
            num_unitigs += 1;
            if (contig.find('$') < contig.length())
                std::cout << "Found degenerate!" << std::endl;
            first_kmers.emplace_back(contig.substr(0, graph->get_k()));
            unitig_lengths.emplace_back(contig.size() - k_size + 1);
            assert(first_kmers.size() == num_unitigs);
            assert(unitig_lengths.size() == num_unitigs);
        }, get_num_threads());
    };

    assert(config->count_slice_quantiles.size() >= 2);
    dump_contigs_to_fasta(config->outfbase, call_clean_contigs); //TODO: This section is where the flow for extracting the unitigs starts
    std::cout << "Number of unitigs: " << std::to_string(unitig_lengths.size()) << std::endl;
    return std::make_pair<std::vector<std::string>, std::vector<int>>(std::move(first_kmers), std::move(unitig_lengths));
}


inline std::vector<std::vector<size_t>>& extract_corrected_kmers_and_lengths_unitig(mtg::cli::Config *config,
        DeBruijnGraphWrapper& graph_wrapper,
        KmerClassifier& classifier,
        std::vector<int>& unitig_lengths, std::vector<std::vector<size_t>>& kmer_counts) {

    assert(config);

    const auto &files = config->fnames;

    assert(files.size() == 1);
    assert(config->outfbase.size());

    config->min_count = std::max(1u, config->min_count);

    if (!config->to_fasta) {

        exit(1);
    }
    std::cout << "Loaded file:" << std::endl;
    std::cout << files.at(0) << std::endl;
    shared_ptr<mtg::graph::DeBruijnGraph> graph = mtg::cli::load_critical_dbg(files.at(0));
    //auto graph = std::make_shared<mtg::graph::DeBruijnGraph>(
    //(mtg::graph::DBGSuccinct)graph_wrapper.get_graph()->get_graph());

    if (graph->get_mode() == mtg::graph::DeBruijnGraph::PRIMARY) {
        std::cout << "Cleaning primary graphs is not recommended."
                     " Consider building a canonical graph for cleaning instead." << std::endl;
    }

    auto call_clean_contigs = [&](auto callback, size_t num_threads) { //TODO: This is called from the 'dump_contigs' method
        graph->call_unitigs(callback,
                            num_threads,
                            config->min_tip_size,
                            graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);


    };

    //auto unitigs_reg =unitigs::unitigs_are_regular;
    int irreg_count{0};
    auto dump_contigs_to_fasta = [&](const std::string &outfbase, auto&& call_contigs) {
        std::mutex seq_mutex;
        std::string fasta_fname;


        mtg::seq_io::FastaWriter writer(outfbase, config->header,
                           config->enumerate_out_sequences,
                           get_num_threads() > 1);
        //TODO: I suspect that thjis is the lambda/callback that is given to the call_clean_contigs, so the call_contigs is that and input is given...
        size_t num_unitigs{};
        call_contigs([&](const std::string &contig, const auto &) {
            auto kmer_freqs{graph_wrapper.get_kmer_frequencies(std::string_view(contig))};
            std::lock_guard<std::mutex> lock(seq_mutex);
            //std::cout << contig << std::endl;
            //std::cout << "Kmer freq " << std::to_string(kmer_freqs.size()) << std::endl;

            num_unitigs += 1;
            //bool are_regular = unitigs_are_regular(kmer_freqs);
            if (!kmer_freqs.empty()) {
                bool are_regular = unitigs_are_regular(kmer_freqs);
                if (!are_regular) {
                    //std::cout << kmer_freqs.size() << std::endl;
                    unitigs::create_unitig_kmer_counts_irregular(kmer_freqs,
                    unitig_lengths,
                    kmer_counts,
                    classifier.get_num_genomes(),
                    classifier.get_kmer_map());
                    irreg_count++;
                } else {
                    //std::cout << std::to_string(kmer_freqs.size()) << std::endl;

                    unitigs::create_unitig_kmer_counts_regular(kmer_freqs,
                        unitig_lengths,
                        kmer_counts,
                        classifier.get_num_genomes(),
                        classifier.get_kmer_map());
                }
                num_unitigs += 1;
            }

            //unitig_lengths.emplace_back(contig.size() - k_size + 1);
            //assert(unitig_lengths.size() >= num_unitigs);
        }, get_num_threads());
    };

    assert(config->count_slice_quantiles.size() >= 2);
    dump_contigs_to_fasta(config->outfbase, call_clean_contigs); //TODO: This section is where the flow for extracting the unitigs starts
    std::cout << "Number of unitigs: " << std::to_string(unitig_lengths.size()) << std::endl;
    std::cout << "Irregular unitigs: " << std::to_string(irreg_count) << std::endl;
    return kmer_counts;
}




    /**
     * @brief Checks if all unitigs are having equals elements, for a given vector of frequencies
     */
    inline bool unitigs_are_equal(std::vector<std::tuple<std::string, size_t, std::vector<size_t>>>& freqs) {
        bool all_equal{true};
        for (size_t i = 1; i < freqs.size(); i++) {
            if (std::get<2>(freqs.at(i)) != std::get<2>(freqs.at(i - 1))) {
                all_equal = false;
                break;
            }
        }
        return all_equal;
    }








}
#endif // METAGRAPH_PANTOOLS_H
