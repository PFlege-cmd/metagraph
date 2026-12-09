//
// Created by Patrick Flege on 29/09/2026.
//

#ifndef METAGRAPH_PANGENOMESTRUCTURECLASSIFIER_H
#define METAGRAPH_PANGENOMESTRUCTURECLASSIFIER_H
#include "KmerClassifier.hpp"
#include "PangenomeStructureAdapter.h"
#include "cli/GraphWrapper.hpp"


class PangenomeStructureClassifier {
    //TODO: Make frequencies union-type, and part of the PangenomeCollector. Flatten std::vector<std::vector<int>> to std::vector<int>
    public:
    typedef PangenomeStructureAdapter::PangenomeStructureCollector StructureCollector;

        PangenomeStructureClassifier(GraphWrapper &graph_wrapper, int number_of_genomes, int loops)
    :
    m_number_of_genomes(number_of_genomes),
    m_loops(loops) {
            std::cout << "PangenomeStructureClassifier constructed" << std::endl;
            std::cout << "Number of genomes: " << m_number_of_genomes << std::endl;
            std::cout << "Loops: " << m_loops << std::endl;
        };

    /**@brief Calculates random combination of collection of genome indices.
     * Example: [0, 1, 2, 3] -> [2, 0, 1, 3]
     * Uses Marsenne-twister engine and uniform distribution to get pseudo-random combinations.
     * @param generator         Marsenne-twister engine for random-number generation.
     * @param distributions     Random uniform distributions, for numbers in the range 'genome_number' down to 2.
     * @return Random combination of indices in the range of the size of the number of genomes.
     */
std::vector<int> generate_genome_combinations(std::mt19937 &generator, std::vector<std::uniform_int_distribution<int>> &distributions);

    /** @brief Generates pseudo-random genome-id combinations for a number of loops (defined at construction).
     *
     * @return vector of 'loop'-pseudorandom combinations of genome-ids.
     */
std::vector<std::vector<int>> generate_genome_combinations_for_loop() const;





    /**
         * @brief For a given loop-iteration and genome (index) combination, calculate the core-, accessory- and unique-kmers of the collector.
         * @param collector Collector for distinct-kmer frequency-categories and size of (sub)-pangenome, contains bit-valued frequencies.
         * @param loop Current loop-iteration
         * @param growing_combinations current subset of powerset of all possible combinations.
    */
void integrate_frequencies_for_combination(
        StructureCollector& collector,
            int loop,
            const std::vector<int>& growing_combinations) const;

/**@brief Loops through a set of random combinations of genome-ids of the pangenome, iteratively classifying it.
 *
 * @param collector Collector for core-, accessory-, and unique kmers
 * @param combinations Combinations of genome-ids.
 * @return Updated collector.
 */
PangenomeStructureAdapter::PangenomeStructureCollector& loop_for_increasing_pangenome_size(StructureCollector& collector, std::vector<std::vector<int>>& combinations) const;
StructureCollector&
loop_for_increasing_pangenome_size_unitigs(StructureCollector& collector,
                                           std::vector<std::vector<int>>& combinations) const;
void integrate_frequencies_for_combination_unitigs(
        StructureCollector& collector,
        int loop,
        const std::vector<int>& growing_combinations) const;
static int clean_graph(mtg::cli::Config *config,
    DeBruijnGraphWrapper& graph_wrapper,
    KmerClassifier& classifier,
    std::map<std::string, int>& genome_to_idx_map,
    std::vector<KmerType>& kmer_types,
    std::vector<int>& unitig_lengths, boost::dynamic_bitset<>& bs) {

    // Sets the necessary structures




    std::cout << "FUCKING MY INVENTION!!" << std::endl;
    assert(config);

    const auto &files = config->fnames;

    assert(files.size() == 1);
    assert(config->outfbase.size());

    config->min_count = std::max(1u, config->min_count);

    if (!config->to_fasta) {

        exit(1);
    }



    auto graph = mtg::cli::load_critical_dbg(files.at(0));
    // try loading k-mer counts
    auto node_weights = graph->load_extension<mtg::graph::NodeWeights>(files.at(0));
    std::cout << "Nodez node weights... " << std::endl;
    if (node_weights) {
        if (auto *dbg_succ = dynamic_cast<mtg::graph::DBGSuccinct*>(graph.get()))
            dbg_succ->reset_mask();

        if (!node_weights->is_compatible(*graph)) {
            exit(1);
        }
    }

    if (graph->get_mode() == mtg::graph::DeBruijnGraph::PRIMARY) {
        std::cout << "Cleaning primary graphs is not recommended."
                     " Consider building a canonical graph for cleaning instead." << std::endl;
    }

    if (config->min_count > 1
            || config->max_count < std::numeric_limits<unsigned int>::max()
            || config->min_unitig_median_kmer_abundance != 1
            || config->count_slice_quantiles[0] != 0
            || config->count_slice_quantiles[1] != 1) {
        if (!node_weights) {
            exit(1);
        }

        if (config->min_unitig_median_kmer_abundance == 0) {
            // skip zero k-mer counts for dummy k-mers in DBGSuccinct
            const auto _graph = dynamic_cast<mtg::graph::DBGSuccinct*>(graph.get())
                    ? std::make_shared<mtg::graph::MaskedDeBruijnGraph>(graph,
                        [&](auto i) { return (*node_weights)[i] > 0; }, true)
                    : graph;

            uint64_t cutoff
                = estimate_min_kmer_abundance(*_graph, *node_weights,
                                              config->num_singleton_kmers,
                                              config->cleaning_threshold_percentile);

            if (cutoff != static_cast<uint64_t>(-1)) {
                config->min_unitig_median_kmer_abundance = cutoff;
            } else {
                if (config->fallback_abundance_cutoff == -1) {
                    // logger->error("Cannot estimate expected minimum k-mer abundance"
                    //               " and fallback is disabled (--fallback -1). Terminating.");
                    std::exit(129);
                }
                // logger->warn("Cannot estimate expected minimum k-mer abundance."
                //              " Using fallback value: {}", config->fallback_abundance_cutoff);
                config->min_unitig_median_kmer_abundance = config->fallback_abundance_cutoff;
            }
        }

        if (config->min_count > 1
                || config->max_count < std::numeric_limits<unsigned int>::max()) {
            const auto &weights = *graph->get_extension<mtg::graph::NodeWeights>();

            graph = std::make_shared<mtg::graph::MaskedDeBruijnGraph>(graph,
                [&](auto i) { return weights[i] >= config->min_count
                                    && weights[i] <= config->max_count; },
                true,
                graph->get_mode()
            );
            graph->add_extension(node_weights);

            assert(node_weights->is_compatible(*graph));
        }
    }


    //std::cout << "NUmber of threads in CLEAN: " << num_std::endl
    auto call_clean_contigs = [&](auto callback, size_t num_threads) { //TODO: This is called from the 'dump_contigs' method
        if (config->min_unitig_median_kmer_abundance != 1) {
            std::cout << "IF BRANCH!" << std::endl;
            assert(node_weights);
            if (!node_weights->is_compatible(*graph)) {
                exit(1);
            }



            graph->call_unitigs([&](const std::string &unitig, const auto &path) {
                if (!is_unreliable_unitig(path,
                                          *node_weights,
                                          config->min_unitig_median_kmer_abundance))
                    callback(unitig, path);
            }, num_threads, config->min_tip_size, graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);

        } else if (config->unitigs || config->min_tip_size > 1 || config->smoothing_window > 1) {
            std::cout << "ELSE IF BRANCH!" << std::endl;
            std::cout << "Single form? " << std::boolalpha << (graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL) << std::endl;

            std::cout << "Min-tip size: " << config->min_tip_size << std::endl;
            std::cout << "Num threads: " <<num_threads << std::endl;
            graph->call_unitigs(callback,
                                num_threads,
                                config->min_tip_size,
                                graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);

        } else {
            std::cout << "Suspicion confirmed!" << std::endl;
            graph->call_sequences(callback, num_threads,
                                  graph->get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);
        }
    };

    std::cout << "Address of clean-contigs: " << std::endl;
    std::cout << &call_clean_contigs << std::endl;

    auto dump_contigs_to_fasta = [&](const std::string &outfbase, auto&& call_contigs) {
        std::mutex seq_mutex;
        uint64_t num_bp = 0;
        uint64_t num_kmers = 0;
        std::string fasta_fname;
        std::cout << "DUMPING CONTIGS" << std::endl;

        if (node_weights) {

        } else {
            mtg::seq_io::FastaWriter writer(outfbase, config->header,
                               config->enumerate_out_sequences,
                               get_num_threads() > 1);
            //TODO: I suspect that thjis is the lambda/callback that is given to the call_clean_contigs, so the call_contigs is that and input is given...
            std::vector<std::string> first_kmer{};
            int k_size = graph->get_k();
            int bit_offset{0};
            int num_unitigs{};
            call_contigs([&](const std::string &contig, const auto &) {
                std::string_view first_kmer_sv{contig.substr(0, graph->get_k())};
                kmer_frequencies frequencies{graph_wrapper.get_kmer_frequencies(first_kmer_sv)};
                //TODO: Make one big bitvector before based on number . Throw away rest.
                std::lock_guard<std::mutex> lock(seq_mutex);
                auto type{classifier.presence_absence_classification_kmer(frequencies, first_kmer_sv, bs, bit_offset, genome_to_idx_map)};
                kmer_types.emplace_back(type);
                bit_offset++;
                //writer.write(contig);
                num_bp += contig.size();
                num_kmers += contig.size() - graph->get_k() + 1;
                num_unitigs += 1;
                first_kmer.emplace_back(contig.substr(0, graph->get_k()));
                unitig_lengths.emplace_back(contig.size() - k_size  + 1);
            }, get_num_threads());
            std::cout << "Address of call-contig-function inside dumping: " << std::endl;
            std::cout << &call_contigs << std::endl;
            auto cum_count{[&](const auto& v) {
                int cum{0};
                for (const auto& l : v) {
                    if (l.size() > 0)
                        cum +=1;
                }
                return cum;
            }};

            int cum_l{cum_count(first_kmer)};
            std::cout << "Cum length are: " << cum_l << std::endl;
            std::cout << first_kmer.size() << std::endl;
            // TODO: PF: So this is the definition of the lambda that is GIVEN to the the call_clean_contigs (which is 'call_contigs' here!)
        }
        // logger->trace("Extracted {} bp of sequences with {} k-mers and wrote to {}",
        //               num_bp, num_kmers, fasta_fname);
    };

    assert(config->count_slice_quantiles.size() >= 2);

    if (config->count_slice_quantiles[0] == 0
            && config->count_slice_quantiles[1] == 1) {
        std::cout << "Address of function to pass:" << std::endl;
        std::cout << &call_clean_contigs << std::endl;
        dump_contigs_to_fasta(config->outfbase, call_clean_contigs); //TODO: This section is where the flow for extracting the unitigs starts

    } else {
        if (!node_weights) {


            exit(1);
        }
        assert(node_weights->is_compatible(*graph));

        auto &weights = node_weights->get_data();

        assert(graph->max_index() + 1 == weights.size());

        // compute clean count histogram
        tsl::hopscotch_map<uint64_t, uint64_t> count_hist;

        if (config->min_unitig_median_kmer_abundance != 1 || config->min_tip_size > 1) {
            // cleaning required
            std::cout << "CLEANED UP NODES BABAY" << std::endl;
            sdsl::bit_vector removed_nodes(weights.size(), 1);

            call_clean_contigs([&](const std::string&, const auto &path) {
                for (auto i : path) {
                    assert(weights[i]);
                    count_hist[weights[i]]++;
                    removed_nodes[i] = 0;
                }
            }, get_num_threads());

            call_ones(removed_nodes, [&weights](auto i) { weights[i] = 0; });

        } else if (auto dbg_succ = std::dynamic_pointer_cast<mtg::graph::DBGSuccinct>(graph)) {
            // use entire graph without dummy BOSS edges
            graph->call_nodes([&](auto i) {
                if (uint64_t count = weights[i])
                    count_hist[count]++;
            });
        } else {
            // use entire graph
            graph->call_nodes([&](auto i) {
                assert(weights[i]);
                count_hist[weights[i]]++;
            });
        }
        // must not have any zero weights
        assert(!count_hist.count(0));

        std::vector<std::pair<uint64_t, uint64_t>> count_hist_v(count_hist.begin(),
                                                                count_hist.end());
        count_hist.clear();

        ips4o::parallel::sort(count_hist_v.begin(), count_hist_v.end(),
                              utils::LessFirst(), get_num_threads());

        #pragma omp parallel for num_threads(get_num_threads())
        for (size_t i = 1; i < config->count_slice_quantiles.size(); ++i) {
            // extract sequences for k-mer counts bin |i|
            assert(config->count_slice_quantiles[i - 1] < config->count_slice_quantiles[i]);

            auto filebase = utils::remove_suffix(config->outfbase, ".gz", ".fasta")
                    + fmt::format(".{}.{}", config->count_slice_quantiles[i - 1],
                                            config->count_slice_quantiles[i]);

            if (!count_hist_v.size()) {
                dump_contigs_to_fasta(filebase, [](auto, auto) {});
                continue;
            }

            uint64_t min_count = config->count_slice_quantiles[i - 1] > 0
                ? utils::get_quantile(count_hist_v, config->count_slice_quantiles[i - 1])
                : 1;
            uint64_t max_count = config->count_slice_quantiles[i] < 1
                ? utils::get_quantile(count_hist_v, config->count_slice_quantiles[i])
                : std::numeric_limits<uint64_t>::max();

            // essentials::logger->info("k-mer count thresholds:\n"
            //              "min (including): {}\n"
            //              "max (excluding): {}", min_count, max_count);

            assert(node_weights->is_compatible(*graph));

            mtg::graph::MaskedDeBruijnGraph graph_slice(graph,
                [&](auto i) { return weights[i] >= min_count && weights[i] < max_count; },
                true,
                graph->get_mode()
            );

            // the outer for loop is parallelized, so don't start another thread
            // pool here
            dump_contigs_to_fasta(filebase, [&](auto dump_sequence, auto /* num_threads */) {
                graph_slice.call_sequences(dump_sequence, 1,
                                           graph_slice.get_mode() == mtg::graph::DeBruijnGraph::CANONICAL);
            });
        }
    }

   // logger->trace("Graph cleaning finished in {} sec", timer.elapsed());

    return 1;
}



    private:
        int m_number_of_genomes{0};
        int m_loops{0};
};




#endif // METAGRAPH_PANGENOMESTRUCTURECLASSIFIER_H
