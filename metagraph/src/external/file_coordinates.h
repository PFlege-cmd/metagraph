//
// Created by Patrick Flege on 09/12/2026.
//

#ifndef METAGRAPH_FILE_COORDINATES_H
#define METAGRAPH_FILE_COORDINATES_H
#include "asio/local/detail/endpoint.hpp"


#include <filesystem>
#include <string>
namespace file_coordinates {
inline std::string extract_child_from_build_dir(const std::string& database_path) {
    auto path_string
            = std::string(filesystem::current_path().append(database_path));
    return path_string;
}


}
#endif // METAGRAPH_FILE_COORDINATES_H
