//
// Created by Patrick Flege on 16/09/2026.
//

#ifndef PANGENOMESTRUCTUREADAPTER_H
#define PANGENOMESTRUCTUREADAPTER_H
#include "essentials.hpp"
#include "native_structs.h"
#include "cli/DeBruijnGraphWrapper.h"
#include "cli/config/config.hpp"
#include "cli/load/load_graph.hpp"
#include "common/algorithms.hpp"
#include "graph/graph_cleaning.hpp"
#include "graph/graph_extensions/node_weights.hpp"
#include "graph/representation/masked_graph.hpp"
#include "graph/representation/base/sequence_graph.hpp"
#include "graph/representation/succinct/dbg_succinct.hpp"
#include "ips4o/ips4o.hpp"
#include "seq_io/sequence_io.hpp"

#include <vector>
#include <boost/dynamic_bitset/dynamic_bitset.hpp>
#include <boost/iostreams/filter/zstd.hpp>

/**
 * @brief Adaptor for connecting to C++-code from PanTools for 'pangenome-structure' command
 *
 * Carries the different list-loop constructs which will be evaluated in PanTools' Java-codebase, as well as frequencies.
 */
class PangenomeStructureAdapter {
public:
    struct PangenomeStructureCollector {
        std::vector < std::vector<int> > core_loops{std::vector<std::vector<int>>(100)};
        std::vector < std::vector<int> > accessory_loops{std::vector<std::vector<int>>(100)};
        std::vector < std::vector<int> > unique_loops{std::vector<std::vector<int>>(100)};
        boost::dynamic_bitset<> freqs
                = boost::dynamic_bitset<>(boost::dynamic_bitset<>(100));
        size_t number_nodes{1};
        std::vector<int> unitig_lengths{};
    };

    /**
     *
     * @param collector Collector for core-, accessory-, and unique entries of kmer-classifi cation combinations.
     * @return Pangenomestructure-matrix with dynamic arrays instead of vectors for export via C-class
     */
    static NativeStructures::PangenomeStructureKmerMatrix*
    export_matrix(const PangenomeStructureCollector& collector) {
        //int genomes{ static_cast<int>(collector.core_loops[0].size()) };
        int combinations{static_cast<int>(collector.core_loops[0].size())};
        int loops{ static_cast<int>(collector.core_loops.size()) };

        long * core_entries = new (std::nothrow) long[combinations*loops]();
        long * accessory_entries = new (std::nothrow) long[combinations*loops]();
        long * unique_entries = new (std::nothrow) long[combinations*loops]();
        for (int loop = 0; loop < loops; loop++) {
            for (int cmb_idx = 0; cmb_idx < combinations; cmb_idx++) {
                core_entries[loop*combinations + cmb_idx] = collector.core_loops[loop][cmb_idx];
                accessory_entries[loop*combinations + cmb_idx] = collector.accessory_loops[loop][cmb_idx];
                unique_entries[loop*combinations + cmb_idx] = collector.unique_loops[loop][cmb_idx];
            }
        }
        return new NativeStructures::PangenomeStructureKmerMatrix{core_entries, accessory_entries, unique_entries};
    }





};



#endif //PANGENOMESTRUCTUREADAPTER_H
