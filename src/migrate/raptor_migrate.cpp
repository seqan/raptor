// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Implements raptor::raptor_migrate.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#include <algorithm>
#include <filesystem>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <cereal/details/helpers.hpp>

#include <sharg/exceptions.hpp>
#include <sharg/validators.hpp>

#include <hibf/config.hpp>
#include <hibf/misc/next_multiple_of_64.hpp>

#include <raptor/build/store_index.hpp>
#include <raptor/index.hpp>
#include <raptor/migrate/migrate.hpp>
#include <raptor/strong_types.hpp>

#include "raptor_3_0_index.hpp"

namespace raptor
{

namespace
{

std::string quoted(std::filesystem::path const & path)
{
    return '"' + path.string() + '"';
}

//!\brief The file of part `part`: `path` for a monolithic index, `path_<part>` for a partitioned one.
std::filesystem::path part_path(std::filesystem::path const & path, size_t const part, bool const is_partitioned)
{
    return is_partitioned ? std::filesystem::path{path.string() + '_' + std::to_string(part)} : path;
}

//!\brief Throws if `version` is not the index version of Raptor 3.0.
void check_version(uint32_t const version)
{
    if (version == raptor_3_0::index_version)
        return;

    if (version == raptor_index<>::version)
        throw sharg::validation_error{"The index already has the current format."};

    if (version == 1u)
        throw sharg::validation_error{"The index was created with Raptor 2.0. Upgrade it with raptor upgrade of "
                                      "Raptor 3.0.1 first."};

    throw sharg::validation_error{"The index was not created with Raptor 3.0. Its index version is "
                                  + std::to_string(version) + ", but Raptor 3.0 writes version "
                                  + std::to_string(raptor_3_0::index_version) + "."};
}

/*!\brief Splits the user bins of a Raptor 3.0 HIBF into their files.
 * \details
 * Raptor 3.0 stores the files of an HIBF user bin as a single string, separated by `;`, as in its layout files.
 * For example, `{{"a.fa;b.fa"}, {"c.fa"}}` becomes `{{"a.fa", "b.fa"}, {"c.fa"}}`.
 */
std::vector<std::vector<std::string>> split_user_bins(std::vector<std::vector<std::string>> const & bin_path)
{
    std::vector<std::vector<std::string>> result{};
    result.reserve(bin_path.size());

    for (std::vector<std::string> const & user_bin : bin_path)
    {
        std::vector<std::string> & files = result.emplace_back();
        for (std::string const & joined_files : user_bin)
            for (auto && file : std::views::split(joined_files, ';'))
                files.emplace_back(std::ranges::begin(file), std::ranges::end(file));
    }

    return result;
}

/*!\brief The configuration stored with a migrated HIBF.
 * \details
 * A Raptor 3.0 index does not contain the layout parameters. They are reconstructed where the index determines them:
 * * `tmax`: The layout of Raptor 3.0 gives the top-level IBF exactly `tmax` technical bins, and no IBF has more.
 * * `relaxed_fpr`: Raptor 3.0 sized merged bins for the maximum false positive rate, too.
 *
 * The other layout parameters (`sketch_bits`, `alpha`, `max_rearrangement_ratio`, `disable_estimate_union`,
 * `disable_rearrangement`) only describe how the layout was computed. They keep their defaults, which are the defaults
 * of Raptor 3.0. The empty bin fraction is 0: Raptor 3.0 did not reserve empty bins, so the index cannot be updated.
 */
seqan::hibf::config make_config(raptor_3_0::index_parameters const & parameters,
                                seqan::hibf::hierarchical_interleaved_bloom_filter const & hibf)
{
    size_t max_bin_count{};
    for (seqan::hibf::interleaved_bloom_filter const & ibf : hibf.ibf_vector)
        max_bin_count = std::max(max_bin_count, ibf.bin_count());

    seqan::hibf::config config{.input_fn = [](size_t const, seqan::hibf::insert_iterator) {}, // Required to validate.
                               .number_of_user_bins = hibf.number_of_user_bins,
                               .number_of_hash_functions = hibf.ibf_vector[0].hash_function_count(),
                               .maximum_fpr = parameters.fpr,
                               .relaxed_fpr = parameters.fpr,
                               .tmax = seqan::hibf::next_multiple_of_64(max_bin_count)};
    config.validate_and_set_defaults();

    return config;
}

/*!\brief Migrates one file of a Raptor 3.0 index.
 * \param[in] input The file to read.
 * \param[in] output The file to write.
 * \param[in] parts The number of parts of the index, as stored in its first part.
 */
void migrate_file(std::filesystem::path const & input, std::filesystem::path const & output, uint8_t const parts)
{
    raptor_3_0::index_reader reader{input};
    check_version(reader.read_version());
    raptor_3_0::index_parameters const parameters = reader.read_parameters();

    if (parameters.parts != parts)
        throw raptor_3_0::malformed_index{"the parts of the index disagree on the number of parts"};
    if (parameters.window_size > std::numeric_limits<uint32_t>::max())
        throw raptor_3_0::malformed_index{"invalid window size"};

    window const window_size{static_cast<uint32_t>(parameters.window_size)};

    if (parameters.is_hibf)
    {
        // Raptor 3.0 cannot partition an HIBF.
        if (parts != 1u)
            throw raptor_3_0::malformed_index{"partitioned HIBF"};

        seqan::hibf::hierarchical_interleaved_bloom_filter hibf = reader.read_hibf(parameters.compressed);
        reader.expect_end();

        std::vector<std::vector<std::string>> const bin_path = split_user_bins(parameters.bin_path);
        if (bin_path.size() != hibf.number_of_user_bins)
            throw raptor_3_0::malformed_index{"the number of user bins does not match the HIBF"};

        seqan::hibf::config const config = make_config(parameters, hibf);
        store_index(output,
                    raptor_index<index_structure::hibf>{window_size,
                                                        parameters.shape,
                                                        parameters.parts,
                                                        bin_path,
                                                        config,
                                                        std::move(hibf)});
    }
    else
    {
        seqan::hibf::interleaved_bloom_filter ibf = reader.read_ibf(parameters.compressed);
        reader.expect_end();

        if (parameters.bin_path.size() != ibf.bin_count())
            throw raptor_3_0::malformed_index{"the number of user bins does not match the IBF"};

        store_index(output,
                    raptor_index<index_structure::ibf>{window_size,
                                                       parameters.shape,
                                                       parameters.parts,
                                                       parameters.bin_path,
                                                       parameters.fpr,
                                                       std::move(ibf)});
    }
}

//!\brief Adds the file name to the message of any exception thrown by `fn`.
template <typename fn_t>
void with_context(std::filesystem::path const & input, fn_t && fn)
{
    try
    {
        fn();
    }
    catch (cereal::Exception const & e) // E.g., the file is truncated.
    {
        throw std::runtime_error{"Cannot migrate " + quoted(input) + ": "
                                 + raptor_3_0::malformed_index{e.what()}.what()};
    }
    catch (std::exception const & e)
    {
        throw std::runtime_error{"Cannot migrate " + quoted(input) + ": " + e.what()};
    }
}

} // namespace

void raptor_migrate(migrate_arguments const & arguments)
{
    // The first part determines the number of parts.
    std::filesystem::path const first_input = part_path(arguments.index_file, 0u, arguments.is_partitioned);
    uint8_t parts{};
    with_context(first_input,
                 [&]()
                 {
                     raptor_3_0::index_reader reader{first_input};
                     check_version(reader.read_version());
                     parts = reader.read_parameters().parts;
                 });

    if (parts == 0u)
        throw std::runtime_error{"Cannot migrate " + quoted(first_input) + ": "
                                 + raptor_3_0::malformed_index{"the index has no parts"}.what()};
    if (!arguments.is_partitioned && parts > 1u)
        throw sharg::validation_error{quoted(arguments.index_file)
                                      + " is one part of a partitioned index. Pass the path of the index without the "
                                        "suffix _<number>."};
    if (arguments.is_partitioned && parts == 1u)
        throw sharg::validation_error{quoted(first_input) + " is not part of a partitioned index. Rename it to "
                                      + quoted(arguments.index_file) + "."};

    // Check all files before writing any of them.
    for (size_t part = 0; part < parts; ++part)
    {
        sharg::input_file_validator{}(part_path(arguments.index_file, part, arguments.is_partitioned));
        std::filesystem::path const output = part_path(arguments.output_file, part, arguments.is_partitioned);
        if (std::filesystem::exists(output))
            throw sharg::validation_error{"The output file " + quoted(output) + " already exists."};
    }

    // Remove the output of an unsuccessful migration. The output files did not exist before.
    std::vector<std::filesystem::path> outputs{};
    try
    {
        for (size_t part = 0; part < parts; ++part)
        {
            std::filesystem::path const input = part_path(arguments.index_file, part, arguments.is_partitioned);
            std::filesystem::path const output = part_path(arguments.output_file, part, arguments.is_partitioned);
            outputs.push_back(output);
            with_context(input,
                         [&]()
                         {
                             migrate_file(input, output, parts);
                         });
        }
    }
    catch (...)
    {
        std::error_code ignored{};
        for (std::filesystem::path const & output : outputs)
            std::filesystem::remove(output, ignored);
        throw;
    }
}

} // namespace raptor
