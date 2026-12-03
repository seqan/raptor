// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Implements raptor::migrate_parsing.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#include <filesystem>

#include <sharg/exceptions.hpp>
#include <sharg/validators.hpp>

#include <raptor/argument_parsing/migrate_arguments.hpp>
#include <raptor/argument_parsing/migrate_parsing.hpp>
#include <raptor/argument_parsing/validators.hpp>
#include <raptor/migrate/migrate.hpp>

namespace raptor
{

void init_migrate_parser(sharg::parser & parser, migrate_arguments & arguments)
{
    parser.info.short_description = "Migrates an index created with Raptor 3.0 to the current format";
    parser.info.description.emplace_back(
        "Converts an index created with Raptor 3.0 into the format of this version of Raptor. Every index type "
        "of Raptor 3.0 can be migrated: IBF, partitioned IBF, and HIBF, each also compressed. This version of Raptor "
        "does not support compressed indices, hence they are decompressed. The migrated index contains the same "
        "Bloom filters as the original one. The files used to build the index are not needed.");
    parser.info.description.emplace_back(
        "Raptor 3.0 did not store the layout parameters of an HIBF. The migrated index stores tmax, which is "
        "determined by the index, and a relaxed false positive rate equal to the false positive rate, because "
        "Raptor 3.0 did not relax the false positive rate of merged bins. The other layout parameters are set to "
        "their defaults, which are the defaults of Raptor 3.0. They are only reported by raptor inspect.");
    parser.info.description.emplace_back(
        "A migrated HIBF cannot be updated with raptor update, because Raptor 3.0 did not reserve empty technical "
        "bins. Build a new index to update it.");
    parser.info.examples.emplace_back("raptor migrate --input raptor.index --output migrated.index");
    parser.info.synopsis.emplace_back("raptor migrate --input <file> --output <file>");

    parser.add_subsection("General options");
    parser.add_option(arguments.index_file,
                      sharg::config{.short_id = '\0',
                                    .long_id = "input",
                                    .description = "The index to migrate. Parts: Without suffix _0",
                                    .required = true});
    parser.add_option(arguments.output_file,
                      sharg::config{.short_id = '\0',
                                    .long_id = "output",
                                    .description = "The migrated index. It must not exist yet. The parts of a "
                                                   "partitioned index are written to <output>_0, <output>_1, ...",
                                    .required = true,
                                    .validator = output_file_validator{sharg::output_file_open_options::create_new}});
}

void migrate_parsing(sharg::parser & parser)
{
    migrate_arguments arguments{};
    init_migrate_parser(parser, arguments);
    parser.parse();

    std::filesystem::path const partitioned_index_file = arguments.index_file.string() + "_0";
    bool const index_is_monolithic = std::filesystem::exists(arguments.index_file);
    arguments.is_partitioned = std::filesystem::exists(partitioned_index_file);

    if (index_is_monolithic && arguments.is_partitioned)
    {
        throw sharg::validation_error{sharg::detail::to_string("Ambiguous index. Both monolithic (",
                                                               arguments.index_file.c_str(),
                                                               ") and partitioned index (",
                                                               partitioned_index_file.c_str(),
                                                               ") exist. Please rename the monolithic index.")};
    }

    // The remaining parts are checked once the number of parts has been read from the index.
    sharg::input_file_validator{}(arguments.is_partitioned ? partitioned_index_file : arguments.index_file);

    raptor_migrate(arguments);
}

} // namespace raptor
