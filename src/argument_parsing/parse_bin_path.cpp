// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Implements raptor::parse_bin_path.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#include <algorithm>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include <chopper/layout/input.hpp>
#include <chopper/prefixes.hpp>

#include <raptor/argument_parsing/parse_bin_path.hpp>
#include <raptor/argument_parsing/validators.hpp>

namespace raptor
{

namespace detail
{

void parse_bin_path(std::filesystem::path const & bin_file,
                    std::vector<std::vector<std::string>> & bin_path,
                    bool const is_hibf)
{
    std::ifstream istrm{bin_file};

    if (is_hibf)
    {
        bin_path = chopper::layout::read_filenames_from(istrm);

        // A partitioned layout lists the user bins of each partition; `bin_path` holds those of the first one.
        // Validate the user bins of all partitions, such that an invalid one is reported before any partition is built.
        std::vector<std::vector<std::string>> all_bin_paths{bin_path};
        std::string line{};
        for (std::streampos line_start = istrm.tellg(); std::getline(istrm, line); line_start = istrm.tellg())
        {
            if (line != chopper::prefix::meta_chopper_user_bins_start)
                continue;

            istrm.seekg(line_start); // read_filenames_from expects to read the start line itself.
            std::ranges::move(chopper::layout::read_filenames_from(istrm), std::back_inserter(all_bin_paths));
        }

        bin_validator{}(all_bin_paths);
    }
    else
    {
        std::string line{};
        std::string file_name{};
        std::vector<std::string> tmp{};

        while (std::getline(istrm, line))
        {
            if (!line.empty())
            {
                tmp.clear();
                std::stringstream sstream{line};

                while (std::getline(sstream, file_name, ' '))
                    if (!file_name.empty())
                        tmp.emplace_back(std::move(file_name));

                bin_path.emplace_back(std::move(tmp));
            }
        }

        bin_validator{}(bin_path);
    }
}

} // namespace detail

void parse_bin_path(build_arguments & arguments)
{
    raptor::detail::parse_bin_path(arguments.bin_file, arguments.bin_path, arguments.is_hibf);
    arguments.bins = arguments.bin_path.size();
    std::filesystem::path first_bin_path = arguments.bin_path[0][0];
    arguments.input_is_minimiser = first_bin_path.extension() == ".minimiser";
}

void parse_bin_path(prepare_arguments & arguments)
{
    raptor::detail::parse_bin_path(arguments.bin_file, arguments.bin_path, false);
}

} // namespace raptor
