// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

#pragma once

#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace raptor::test
{

/*!\brief Writes a partitioned layout to `filename`, with one partition per layout file in `partitions`.
 * \param[in] filename          The output file.
 * \param[in] partitions        The layout of each partition: A layout file of a single HIBF with a chopper
 *                              configuration of version 2, e.g., `test.layout`.
 * \param[in] missing_partition The user bins `.../bin1.fa` of this partition are replaced by a file that does not
 *                              exist.
 * \details
 * The chopper configuration of each partition is upgraded to version 4, which added the partitioned HIBF, and states
 * the number of partitions.
 */
inline void write_partitioned_layout(std::filesystem::path const & filename,
                                     std::vector<std::filesystem::path> const & partitions,
                                     size_t const missing_partition = std::numeric_limits<size_t>::max())
{
    auto replace = [](std::string & str, std::string_view const from, std::string_view const to)
    {
        for (size_t pos = str.find(from); pos != std::string::npos; pos = str.find(from, pos + to.size()))
            str.replace(pos, from.size(), to);
    };

    std::ofstream out{filename};

    for (size_t i = 0; i < partitions.size(); ++i)
    {
        std::string partition{};
        {
            std::ifstream file{partitions[i]};
            partition.assign(std::istreambuf_iterator<char>{file}, std::istreambuf_iterator<char>{});
        }

        replace(partition, "\"version\": 2,", "\"version\": 4,");
        replace(partition,
                "\"force_all_binnings\": false\n",
                "\"force_all_binnings\": false,\n@        \"fast_layout\": false,\n@        \"number_of_partitions\": "
                    + std::to_string(partitions.size()) + ",\n@        \"partitioning_approach\": 0\n");

        if (i == missing_partition)
            replace(partition, "/bin1.fa\n", "/missing.fa\n");

        out << partition;
    }
}

} // namespace raptor::test
