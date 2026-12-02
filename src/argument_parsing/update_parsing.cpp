// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Implements raptor::update_parsing.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#include <filesystem>

#include <sharg/exceptions.hpp>
#include <sharg/validators.hpp>

#include <raptor/argument_parsing/parse_bin_path.hpp>
#include <raptor/argument_parsing/update_parsing.hpp>
#include <raptor/argument_parsing/validators.hpp>
#include <raptor/index.hpp>
#include <raptor/update/update.hpp>

namespace raptor
{

/*!\brief Validates the path given to `--index`.
 * \details
 * A partitioned index consists of the files `<index>_0`, `<index>_1`, ..., and cannot be updated yet.
 * Without this check, the validator would report that `<index>` does not exist.
 */
class update_index_validator : public sharg::input_file_validator
{
public:
    using sharg::input_file_validator::operator();

    update_index_validator() = default;
    update_index_validator(update_index_validator const &) = default;
    update_index_validator & operator=(update_index_validator const &) = default;
    update_index_validator(update_index_validator &&) = default;
    update_index_validator & operator=(update_index_validator &&) = default;
    ~update_index_validator() override = default;

    void operator()(std::filesystem::path const & file) const override
    {
        if (!std::filesystem::exists(file) && std::filesystem::exists(file.string() + "_0"))
            throw sharg::validation_error{"Updating a partitioned index is not supported yet."};

        sharg::input_file_validator::operator()(file);
    }
};

void init_update_parser(sharg::parser & parser, update_arguments & arguments)
{
    parser.info.description.emplace_back("Updates a Raptor index.");

    parser.add_subsection("General options");
    parser.add_option(arguments.index_file,
                      sharg::config{.short_id = '\0',
                                    .long_id = "index",
                                    .description = "Path to an index",
                                    .required = true,
                                    .validator = update_index_validator{}});
    parser.add_option(arguments.out_path,
                      sharg::config{.short_id = '\0',
                                    .long_id = "output",
                                    .description = "Path to the output index file",
                                    .required = true,
                                    .validator = output_file_validator{sharg::output_file_open_options::create_new}});
    parser.add_option(arguments.threads,
                      sharg::config{.short_id = '\0',
                                    .long_id = "threads",
                                    .description = "The number of threads to use.",
                                    .validator = positive_integer_validator{}});
}

void init_delete_parser(sharg::parser & parser, update_arguments & arguments)
{
    init_update_parser(parser, arguments);
    parser.add_subsection("Deletion options");
    parser.add_option(arguments.user_bins_to_delete,
                      sharg::config{
                          .short_id = '\0',
                          .long_id = "delete",
                          .description = "UB to delete",
                          .required = true,
                      });
}

void init_insert_parser(sharg::parser & parser, update_arguments & arguments)
{
    init_update_parser(parser, arguments);
    parser.add_subsection("Insertion options");
    parser.add_option(arguments.bin_file,
                      sharg::config{.short_id = '\0',
                                    .long_id = "insert",
                                    .description = "A single sequence file, or a file containing file names: "
                                                 + bin_validator{}.get_help_page_message(),
                                    .required = true,
                                    .validator = sharg::input_file_validator{}});
    parser.add_flag(arguments.disable_partial_rebuild,
                    sharg::config{.short_id = '\0',
                                  .long_id = "no-partial-rebuild",
                                  .description = "Do not perform partial rebuilds, only full rebuilds."});
    parser.add_flag(arguments.stats,
                    sharg::config{.short_id = '\0',
                                  .long_id = "stats",
                                  .description = "Print the number of inserted user bins and of rebuilds to stderr."});
}

bool is_sequence_file(std::filesystem::path const & file_path)
{
    try
    {
        bin_validator{}.sequence_file_validator(file_path);
        return true;
    }
    catch (...)
    {
        return false;
    }
}

void update_parsing(sharg::parser & parser)
{
    parser.info.short_description = "Updates a Raptor index";
    parser.info.description.emplace_back("Updates a Raptor index.");
    parser.add_subcommands({"delete", "insert"});
    parser.parse();

    sharg::parser & sub_parser = parser.get_sub_parser();
    update_arguments arguments{};

    if (sub_parser.info.app_name == std::string_view{"Raptor-update-delete"})
        init_delete_parser(sub_parser, arguments);
    if (sub_parser.info.app_name == std::string_view{"Raptor-update-insert"})
        init_insert_parser(sub_parser, arguments);

    sub_parser.parse();

    if (sub_parser.info.app_name == std::string_view{"Raptor-update-insert"})
    {
        if (std::filesystem::is_empty(arguments.bin_file))
            throw sharg::parser_error{"The input file is empty."};

        if (is_sequence_file(arguments.bin_file))
        {
            arguments.user_bins_to_insert.emplace_back(std::vector<std::string>{arguments.bin_file});
        }
        else
        {
            detail::parse_bin_path(arguments.bin_file, arguments.user_bins_to_insert, false);
        }
    }

    // ==========================================
    // Read window and kmer size, and the bin paths.
    // ==========================================
    {
        std::ifstream is{arguments.index_file, std::ios::binary};
        cereal::BinaryInputArchive iarchive{is};
        raptor_index<index_structure::hibf> tmp{};
        tmp.load_parameters(iarchive);
        arguments.shape = tmp.shape();
        arguments.shape_size = arguments.shape.size();
        arguments.shape_weight = arguments.shape.count();
        arguments.window_size = tmp.window_size();
        arguments.parts = tmp.parts();
        // arguments.bin_path = tmp.bin_path();
        arguments.fpr = tmp.fpr();
        arguments.is_hibf = tmp.is_hibf();

        if (!arguments.is_hibf)
            throw sharg::parser_error{"Only an HIBF can be updated."};

        // E.g., `--index raptor.index_0`: A single partition of a partitioned index.
        if (arguments.parts != 1u)
            throw sharg::parser_error{"Updating a partitioned index is not supported yet."};

        // Insertion and deletion locate free technical bins via the occupancy. seqan::hibf only maintains the
        // occupancy if the layout reserved empty bins, i.e. if the empty bin fraction is greater than 0.
        if (!tmp.config().track_occupancy)
            throw sharg::parser_error{"The index does not track the occupancy of its technical bins and hence "
                                      "cannot be updated. Recompute the layout using 'raptor layout' with "
                                      "--empty-bin-fraction greater than 0, and rebuild the index."};
    }

    raptor_update(arguments);

    if (arguments.stats)
        arguments.print_stats();
}

} // namespace raptor
