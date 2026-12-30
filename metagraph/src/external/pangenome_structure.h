//
// Created by Patrick Flege on 30/12/2026.
//

#ifndef METAGRAPH_PANGENOME_STRUCTURE_H
#define METAGRAPH_PANGENOME_STRUCTURE_H
#include "KmerClassifier.hpp"
#include "KmerType.h"
#include "cli/GraphWrapper.hpp"

#include <boost/dynamic_bitset/dynamic_bitset.hpp>
namespace pangenome_structure {
using kmer_frequencies = GraphWrapper::kmer_frequencies;

inline KmerType presence_absence_classification_single_kmer(
    const kmer_frequencies& frequencies,
    size_t kmer_idx,
    boost::dynamic_bitset<>& bs,
    int bit_offset,
    std::map<std::string, int> gen_to_idx_map, const KmerClassifier& classifier) {
        //auto frequencies = this->get_kmer_frequencies(nodes);

        int number_of_occuring_genomes{0};
        for (size_t i = 0; i < frequencies.size(); i++) {
            assert(i >= 0);
            //std::cout << "Acquiting genome name!" << std::endl;
            auto& genome_name = std::get<0>(frequencies[i]);
            //std::cout << "Acquiting genome Number!" << std::endl;

            auto genome_no{gen_to_idx_map[genome_name]};
            //std::cout << "Acquired! Genome Number!" << std::endl;

            // auto substrings = split(genome_name, '/');
            // size_t ss_size = substrings.size();
            // auto genome_no  = std::stoi({split(substrings[ss_size-1], '_')[0]});


            if (genome_no == -1 && genome_name.data())
                throw std::invalid_argument("Invalid genome number");
            auto genome_count = std::get<2>(frequencies[i])[kmer_idx];
            //auto genome_count = 1;
            if (genome_count > 0) {
                bs.flip(bit_offset*classifier.get_num_genomes() + genome_no);
                number_of_occuring_genomes++;
                // } else {
                //     std::cout << genome_no << " NOT FOUND!" << std::endl;
                //     std::cout << "COUNT IS ZERO BASTARD!" << std::endl;
                // }
            }
        }
        KmerType type;
        if (number_of_occuring_genomes == classifier.get_unique_threshold()) {
            //std::cout << "Working" << std::endl;
            type = KmerType::UNIQUE;
        }
        else if (number_of_occuring_genomes == classifier.get_core_threshold()) {
            //std::cout << "Not unique" << std::endl;
            type = KmerType::CORE;
        }
        else  if (number_of_occuring_genomes > 0) {
            type = KmerType::ACCESSORY;
        } else {
            type = KmerType::NOT_PRESENT;
        }

        //return std::make_tuple<boost::dynamic_bitset<unsigned int>, KmerType>(std::move(bitvector), std::move(type));
        return type;
    };
}
#endif // METAGRAPH_PANGENOME_STRUCTURE_H
