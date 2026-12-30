//
// Created by Patrick Flege on 23/07/2025.
//

#ifndef GRAPH_GLUE_H
#define GRAPH_GLUE_H
#include "DeBruijnGraphWrapper.h"
#include "cli_caller.hpp"
#include "graph/representation/succinct/dbg_succinct.hpp"
#include "graph/annotated_dbg.hpp"
#include "cli/config/config.hpp"

using namespace mtg::graph;
using namespace mtg::cli;
struct HitsPerSequence;
class graph_glue {
    public:
    graph_glue(int argc, char** argv);
    ~graph_glue();
    //struct HitsPerSequence;
    shared_ptr<AnnotatedDBG> load_dbg();
    DeBruijnGraphWrapper load_dbg_count_wrapper(std::string database_path);
    static string extract_child_from_build_dir(const std::string& endpoint);
    static string extract_child_from_current_dir(const std::string& endpoint,
                                                 const std::string& database_path);
    char** assemble_configuration_args(int argc,
                                       char* arg_app,
                                       char* arg_graph,
                                       char* arg_annotation);


    shared_ptr<AnnotatedDBG> load_dbg(std::string database_path);
    std::shared_ptr<AnnotatedDBG> load_coord_dbg(std::string database_path);

    void do_pantools_work(char* genome_name,
                          int* sequence_lengths,
                          int no_of_sequences,
                          HitsPerSequence*& results,
                          const char* read,
                          const std::shared_ptr<AnnotatedDBG>& graph);
    unsigned long calculate_maximum_kmer_frequency(char* database_path);
    unsigned long calculate_maximum_kmer_frequency_parallel(char* database_path);
    char** get_cmd_arguments();
    int get_cmd_arg_count();
    unique_ptr<Config> create_config();
    void call_cmdline_flow(const std::unique_ptr<mtg::cli::Config>& config);
    void set_cmd_arguments(char* arguments[]);
    void set_cli_caller(AbstractCommandLineInterface& cli);

    private:
        char** cmd_arguments;
        int argc;
        AbstractCommandLineInterface* cli_caller;
};

struct HitsPerSequence;
//struct HitsPerSequence;
//shared_ptr<mtg::graph::AnnotatedDBG> load_dbg();
//void do_pantools_work(char* genome_name,
//             int* sequence_lengths,
//             int no_of_sequences,
//             HitsPerSequence*& results,  char * read, std::shared_ptr<mtg::graph::AnnotatedDBG> graph
//);
#endif //GRAPH_GLUE_H
