// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Implements raptor.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#include <iostream>
#include <string>
#include <string_view>
#include <vector>

#include <raptor/argument_parsing/build_parsing.hpp>
#include <raptor/argument_parsing/inspect_parsing.hpp>
#include <raptor/argument_parsing/migrate_parsing.hpp>
#include <raptor/argument_parsing/prepare_parsing.hpp>
#include <raptor/argument_parsing/search_parsing.hpp>
#include <raptor/argument_parsing/update_parsing.hpp>
#include <raptor/layout/raptor_layout.hpp>
#include <raptor/raptor.hpp>

inline void set_metadata(sharg::parser_meta_data & info)
{
    info.version = RAPTOR_VERSION;
    info.short_description =
        "A fast and space-efficient pre-filter for querying very large collections of nucleotide sequences";
    info.author = "Enrico Seiler";
    info.email = "enrico.seiler@fu-berlin.de";
    info.date = RAPTOR_DATE;
    info.url = "https://github.com/seqan/raptor";
    info.short_copyright = "BSD 3-Clause License";
    info.long_copyright = R"(BSD 3-Clause License

Copyright (c) 2006-2026, Knut Reinert & Freie Universität Berlin
Copyright (c) 2016-2026, Knut Reinert & MPI für molekulare Genetik
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS \"AS IS\"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.)";
    info.citation = {"Raptor: A fast and space-efficient pre-filter for querying very large collections of "
                     "nucleotide sequences; Enrico Seiler, Svenja Mehringer, Mitra Darvish, Etienne Turc, "
                     "and Knut Reinert; iScience 2021 24 (7): 102782. doi: "
                     "https://doi.org/10.1016/j.isci.2021.102782",
                     "Hierarchical Interleaved Bloom Filter: "
                     "enabling ultrafast, approximate sequence queries; Svenja Mehringer, Enrico Seiler, Felix "
                     "Droop, Mitra Darvish, René Rahn, Martin Vingron, and Knut Reinert; Genome Biol 24, 131 "
                     "(2023). doi: https://doi.org/10.1186/s13059-023-02971-4"};
    info.description.emplace_back("Raptor is a system for approximately searching many queries such as "
                                  "next-generation sequencing reads or transcripts in large collections of "
                                  "nucleotide sequences. Raptor uses winnowing minimizers to define a set of "
                                  "representative k-mers, an extension of the interleaved Bloom filters (IBFs) "
                                  "as a set membership data structure and probabilistic thresholding for "
                                  "minimizers. Our approach allows compression and partitioning of the IBF to "
                                  "enable the effective use of secondary memory.");
}

/*!\brief Replaces the subcommand `upgrade` by `migrate`.
 * \param[in] argc The number of command line arguments.
 * \param[in] argv The command line arguments.
 * \returns The command line arguments, with the subcommand `upgrade` replaced by `migrate`.
 * \details
 * `raptor upgrade` has been renamed to `raptor migrate`. The old name is not registered with sharg, hence
 * `raptor --help` does not list it. Calls using the old name still work, but print a warning.
 *
 * Only the subcommand is replaced. Like sharg::parser, this takes the first argument that is neither an option nor the
 * value of an option as the subcommand. The top-level parser only has the options sharg adds, of which
 * `--version-check` and `--export-help` take the next argument as their value.
 * For example, `upgrade` is replaced in `raptor --version-check 0 upgrade --input raptor.index`, but not in
 * `raptor migrate --input upgrade`.
 */
inline std::vector<std::string> replace_renamed_subcommand(int const argc, char const * const * const argv)
{
    std::vector<std::string> arguments{argv, argv + argc};

    for (size_t i = 1u; i < arguments.size(); ++i)
    {
        std::string & argument = arguments[i];

        if (argument == "--version-check" || argument == "--export-help")
        {
            ++i; // Skip the value.
            continue;
        }

        if (argument.starts_with('-'))
            continue;

        // The first argument that is not an option is the subcommand.
        if (argument == "upgrade")
        {
            argument = "migrate";
            std::cerr << "[Warning] raptor upgrade has been renamed to raptor migrate. The old name will be removed "
                         "in a future version of Raptor.\n";
        }
        break;
    }

    return arguments;
}

int main(int argc, char ** argv)
{
    try
    {
        sharg::parser top_level_parser{"Raptor",
                                       replace_renamed_subcommand(argc, argv),
                                       sharg::update_notifications::on,
                                       {"build", "inspect", "layout", "migrate", "prepare", "search", "update"}};
        set_metadata(top_level_parser.info);

        top_level_parser.parse();

        sharg::parser & sub_parser = top_level_parser.get_sub_parser();
        if (sub_parser.info.app_name == std::string_view{"Raptor-build"})
            raptor::build_parsing(sub_parser);
        if (sub_parser.info.app_name == std::string_view{"Raptor-inspect"})
            raptor::inspect_parsing(sub_parser);
        if (sub_parser.info.app_name == std::string_view{"Raptor-layout"})
            raptor::chopper_layout(sub_parser);
        if (sub_parser.info.app_name == std::string_view{"Raptor-migrate"})
            raptor::migrate_parsing(sub_parser);
        if (sub_parser.info.app_name == std::string_view{"Raptor-prepare"})
            raptor::prepare_parsing(sub_parser);
        if (sub_parser.info.app_name == std::string_view{"Raptor-search"})
            raptor::search_parsing(sub_parser);
        if (sub_parser.info.app_name == std::string_view{"Raptor-update"})
            raptor::update_parsing(sub_parser);
    }
    catch (std::exception const & ext)
    {
        std::cerr << "[Error] " << ext.what() << '\n';
        std::exit(-1);
    }

    return 0;
}
