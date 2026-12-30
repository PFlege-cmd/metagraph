//
// Created by Patrick Flege on 26/11/2025.
//

#ifndef DEBRUIJNGRAPHWRAPPER_H
#define DEBRUIJNGRAPHWRAPPER_H
#include "GraphWrapper.hpp"


class DeBruijnGraphWrapper : public GraphWrapper {
    public:
    typedef std::string Label;
    typedef uint64_t node_index;
    typedef std::vector<SmallVector<uint64_t>> genomeCoordinateVector;
    typedef std::tuple<Label, size_t, genomeCoordinateVector> genomeCoordinateTriple;
    explicit DeBruijnGraphWrapper(mtg::graph::AnnotatedDBG &graph);
    explicit DeBruijnGraphWrapper(mtg::graph::AnnotatedDBG &graph, std::shared_ptr<mtg::graph::DeBruijnGraph> graph_instance);
    ~DeBruijnGraphWrapper();
    // long retrieveAnchorCoordinates(std::string anchor_sequence,
    //                                long anchor_position,
    //                                std::string genome_name) override;
    // uint64_t retrieveAnchorId(std::string anchor_sequence) override;
    // std::string get_sequence_for_coords(std::string genome,
    //                                     unsigned long long start,
    //                                     unsigned long long end,
    //                                     node_index start_index) override;
    // uint64_t get_first_node_of_coord_range(uint64_t anchor_index, long long start_anchor, std::string genome_name, long long start_sequence) override;

    unsigned long long get_number_nodes() override;

    //kmer_frequencies get_kmer_frequencies(std::vector<node_index> nodes) override;
    std::vector<std::tuple<mtg::graph::AnnotatedSequenceGraph::Label, size_t, std::vector<size_t>>>
    get_kmer_frequencies(std::string_view kmers) override;
    std::shared_ptr<mtg::graph::DeBruijnGraph>  get_graph_ptr(){return graph_ptr;}
    int get_num_genomes() const override;
    std::vector<GraphWrapper::genomeCoordinateTriple> get_kmer_coordinates(std::string_view& kmer) override;
    [[nodiscard]] size_t get_K() const override;
    const std::vector<std::string>& get_genome_labels() const override;
    std::string get_node_sequence(node_index kmer_index) const override;
    private:
        std::shared_ptr<mtg::graph::DeBruijnGraph> graph_ptr{nullptr};
};



#endif //DEBRUIJNGRAPHWRAPPER_H
