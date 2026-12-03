// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

#include <raptor/test/cli_test.hpp>

/* The fixtures `test/data/upgrade/3.0.1.*` were written by Raptor 3.0.1. Do not regenerate them: they test the
 * format of Raptor 3.0, which no longer changes. All were built with `--kmer 19 --window 23 --threads 1`:
 * * `3.0.1.index`, `3.0.1.compressed.index` (`--compressed`), and `3.0.1.partitioned.index_{0,1,2,3}`
 *   (`--parts 4`), from a file listing bin1.fa, bin2.fa, bin3.fa, and bin4.fa.
 * * `3.0.1.hibf` and `3.0.1.compressed.hibf` (`--compressed`), with `--hash 2 --fpr 0.05`, from this layout:
 *   ```
 *   #HIGH_LEVEL_IBF max_bin_id:3
 *   #MERGED_BIN_3 max_bin_id:0
 *   #FILES	BIN_INDICES	NUMBER_OF_BINS
 *   bin1.fa	0	2
 *   bin2.fa;bin3.fa	2	1
 *   bin3.fa	3;0	1;1
 *   bin4.fa	3;1	1;1
 *   ```
 *   The top-level IBF has a user bin split into two technical bins, a user bin of two files, and a merged bin.
 *   Raptor 3.0 numbers the user bins in the order it builds them: bin3.fa, bin4.fa, bin1.fa, bin2.fa;bin3.fa.
 *
 * The fixtures `3.0.index` (64 user bins, window 19), `3.0.hibf` (64 user bins, window 19), and
 * `3.0.partitioned.index_{0,1,2,3}` (128 user bins, window 19) are from January 2023, i.e. from a development version
 * of Raptor 3.0.0. They have the same format.
 */

struct upgrade : public raptor_base
{
    template <typename data_t>
    static raptor::raptor_index<data_t> load(std::filesystem::path const & path)
    {
        raptor::raptor_index<data_t> index{};
        std::ifstream is{path, std::ios::binary};
        cereal::BinaryInputArchive iarchive{is};
        iarchive(index);
        return index;
    }

    void run_upgrade(std::filesystem::path const & input, std::string_view const output)
    {
        cli_test_result const result = execute_app("raptor", "upgrade", "--input", input, "--output", output);
        EXPECT_EQ(result.out, std::string{});
        EXPECT_EQ(result.err, std::string{});
        RAPTOR_ASSERT_ZERO_EXIT(result);
    }

    void expect_error(std::filesystem::path const & input, std::string const & expected_error)
    {
        cli_test_result const result = execute_app("raptor", "upgrade", "--input", input, "--output raptor.index");
        EXPECT_EQ(result.out, std::string{});
        EXPECT_EQ(result.err, expected_error);
        RAPTOR_ASSERT_FAIL_EXIT(result);
        EXPECT_FALSE(std::filesystem::exists("raptor.index"));
        EXPECT_FALSE(std::filesystem::exists("raptor.index_0"));
    }

    // With two errors, query.fq is found in every user bin; without errors in every user bin except bin4.fa.
    void check_search(std::string_view const index, size_t const number_of_repeated_bins)
    {
        for (size_t const errors : {0u, 2u})
        {
            cli_test_result const result = execute_app("raptor",
                                                       "search",
                                                       "--index",
                                                       index,
                                                       "--query",
                                                       data("query.fq"),
                                                       "--error",
                                                       errors,
                                                       "--output search.out",
                                                       "--quiet");
            EXPECT_EQ(result.out, std::string{});
            EXPECT_EQ(result.err, std::string{});
            RAPTOR_ASSERT_ZERO_EXIT(result);
            ASSERT_NO_FATAL_FAILURE(compare_search(number_of_repeated_bins, errors, "search.out"));
        }
    }

    static std::vector<std::vector<std::string>> filenames(std::vector<std::vector<std::string>> const & bin_path)
    {
        std::vector<std::vector<std::string>> result{};
        for (std::vector<std::string> const & user_bin : bin_path)
        {
            std::vector<std::string> & files = result.emplace_back();
            for (std::string const & file : user_bin)
                files.push_back(std::filesystem::path{file}.filename().string());
        }
        return result;
    }
};

TEST_F(upgrade, ibf)
{
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.index"), "raptor.index"));

    auto const index = load<raptor::index_structure::ibf>("raptor.index");
    EXPECT_FALSE(index.is_hibf());
    EXPECT_EQ(index.window_size(), 23u);
    EXPECT_EQ(index.shape(), seqan3::shape{seqan3::ungapped{19u}});
    EXPECT_EQ(index.parts(), 1u);
    EXPECT_EQ(index.fpr(), 0.05);
    EXPECT_EQ(index.ibf().bin_count(), 4u);
    EXPECT_EQ(index.ibf().hash_function_count(), 2u);
    EXPECT_EQ(filenames(index.bin_path()),
              (std::vector<std::vector<std::string>>{{"bin1.fa"}, {"bin2.fa"}, {"bin3.fa"}, {"bin4.fa"}}));

    ASSERT_NO_FATAL_FAILURE(check_search("raptor.index", 1u));
}

// A compressed index is decompressed. The result is the same as for the uncompressed index.
TEST_F(upgrade, ibf_compressed)
{
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.index"), "uncompressed.index"));
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.compressed.index"), "compressed.index"));

    EXPECT_EQ(string_from_file("compressed.index", std::ios::binary),
              string_from_file("uncompressed.index", std::ios::binary));
}

TEST_F(upgrade, ibf_partitioned)
{
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.partitioned.index"), "raptor.index"));

    EXPECT_FALSE(std::filesystem::exists("raptor.index"));
    for (size_t part = 0; part < 4u; ++part)
    {
        std::string const path = "raptor.index_" + std::to_string(part);
        ASSERT_TRUE(std::filesystem::exists(path));
        EXPECT_EQ(load<raptor::index_structure::ibf>(path).parts(), 4u);
    }
    EXPECT_FALSE(std::filesystem::exists("raptor.index_4"));

    ASSERT_NO_FATAL_FAILURE(check_search("raptor.index", 1u));
}

TEST_F(upgrade, hibf)
{
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.hibf"), "raptor.index"));

    auto const index = load<raptor::index_structure::hibf>("raptor.index");
    EXPECT_TRUE(index.is_hibf());
    EXPECT_EQ(index.window_size(), 23u);
    EXPECT_EQ(index.shape(), seqan3::shape{seqan3::ungapped{19u}});
    EXPECT_EQ(index.parts(), 1u);
    EXPECT_EQ(index.fpr(), 0.05);
    EXPECT_EQ(index.original_number_of_ibfs(), 2u);
    EXPECT_EQ(index.number_of_ibfs(), 2u);
    EXPECT_EQ(index.number_of_resized_ibfs(), 0u);

    // The user bins keep the IDs of Raptor 3.0. The files of a user bin are no longer joined by ';'.
    EXPECT_EQ(filenames(index.bin_path()),
              (std::vector<std::vector<std::string>>{{"bin3.fa"}, {"bin4.fa"}, {"bin1.fa"}, {"bin2.fa", "bin3.fa"}}));

    auto const & config = index.config();
    EXPECT_EQ(config.number_of_user_bins, 4u);
    EXPECT_EQ(config.number_of_hash_functions, 2u);
    EXPECT_EQ(config.maximum_fpr, 0.05);
    EXPECT_EQ(config.relaxed_fpr, 0.05);
    EXPECT_EQ(config.tmax, 64u);
    EXPECT_EQ(config.empty_bin_fraction, 0.0);
    EXPECT_FALSE(config.track_occupancy);

    auto const & hibf = index.ibf();
    using seqan::hibf::bin_kind::merged;
    EXPECT_EQ(hibf.number_of_user_bins, 4u);
    ASSERT_EQ(hibf.ibf_vector.size(), 2u);
    EXPECT_EQ(hibf.ibf_vector[0].bin_count(), 4u);
    EXPECT_EQ(hibf.ibf_vector[1].bin_count(), 2u);
    EXPECT_EQ(hibf.ibf_bin_to_user_bin_id, (std::vector<std::vector<uint64_t>>{{2u, 2u, 3u, merged}, {0u, 1u}}));
    EXPECT_EQ(hibf.next_ibf_id, (std::vector<std::vector<uint64_t>>{{0u, 0u, 0u, 1u}, {1u, 1u}}));
    ASSERT_EQ(hibf.prev_ibf_id.size(), 2u);
    EXPECT_EQ(hibf.prev_ibf_id[0].ibf_idx, 0u);
    EXPECT_EQ(hibf.prev_ibf_id[0].bin_idx, 0u);
    EXPECT_EQ(hibf.prev_ibf_id[1].ibf_idx, 0u);
    EXPECT_EQ(hibf.prev_ibf_id[1].bin_idx, 3u);

    ASSERT_NO_FATAL_FAILURE(check_search("raptor.index", 1u));
}

TEST_F(upgrade, hibf_compressed)
{
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.hibf"), "uncompressed.index"));
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.compressed.hibf"), "compressed.index"));

    EXPECT_EQ(string_from_file("compressed.index", std::ios::binary),
              string_from_file("uncompressed.index", std::ios::binary));
}

TEST_F(upgrade, raptor_3_0_0)
{
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.index"), "ibf.index"));
    ASSERT_NO_FATAL_FAILURE(check_search("ibf.index", 16u));

    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.hibf"), "hibf.index"));
    ASSERT_NO_FATAL_FAILURE(check_search("hibf.index", 16u));

    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.partitioned.index"), "partitioned.index"));
    ASSERT_NO_FATAL_FAILURE(check_search("partitioned.index", 32u));
}

// Raptor 3.0 did not reserve empty technical bins, hence there is no occupancy to update.
TEST_F(upgrade, hibf_cannot_be_updated)
{
    ASSERT_NO_FATAL_FAILURE(run_upgrade(data("3.0.1.hibf"), "raptor.index"));

    cli_test_result const result = execute_app("raptor",
                                               "update",
                                               "insert",
                                               "--index raptor.index",
                                               "--output updated.index",
                                               "--insert",
                                               data("bin1.fa"));
    EXPECT_EQ(result.out, std::string{});
    EXPECT_TRUE(result.err.starts_with("[Error] The index does not track the occupancy")) << result.err;
    RAPTOR_ASSERT_FAIL_EXIT(result);
}

TEST_F(upgrade, current_index)
{
    std::filesystem::path const input = ibf_path(16u, 19u);
    expect_error(input,
                 "[Error] Cannot upgrade \"" + input.string() + "\": The index already has the current format.\n");
}

TEST_F(upgrade, raptor_2_index)
{
    {
        std::ofstream file{"raptor_2.index", std::ios::binary};
        uint32_t const version{1u};
        file.write(reinterpret_cast<char const *>(&version), sizeof(version));
    }

    expect_error("raptor_2.index",
                 "[Error] Cannot upgrade \"raptor_2.index\": The index was created with Raptor 2.0. Upgrade it with "
                 "raptor upgrade of Raptor 3.0.1 first.\n");
}

TEST_F(upgrade, truncated)
{
    std::string const content = string_from_file(data("3.0.1.hibf"), std::ios::binary);
    {
        std::ofstream file{"truncated.index", std::ios::binary};
        file << content.substr(0u, content.size() / 2u);
    }

    expect_error("truncated.index",
                 "[Error] Cannot upgrade \"truncated.index\": Not a valid Raptor 3.0 index (the file is truncated).\n");
}

TEST_F(upgrade, trailing_data)
{
    {
        std::ofstream file{"trailing.index", std::ios::binary};
        file << string_from_file(data("3.0.1.index"), std::ios::binary) << '\0';
    }

    expect_error("trailing.index",
                 "[Error] Cannot upgrade \"trailing.index\": Not a valid Raptor 3.0 index (unexpected data after the "
                 "end of the index).\n");
}

// A part that fails to upgrade removes the parts written so far.
TEST_F(upgrade, partitioned_truncated_part)
{
    for (size_t part = 0; part < 3u; ++part)
    {
        std::string const suffix = "_" + std::to_string(part);
        std::filesystem::copy_file(data("3.0.1.partitioned.index" + suffix), "input.index" + suffix);
    }
    {
        std::string const content = string_from_file(data("3.0.1.partitioned.index_3"), std::ios::binary);
        std::ofstream file{"input.index_3", std::ios::binary};
        file << content.substr(0u, content.size() - 8u);
    }

    expect_error("input.index",
                 "[Error] Cannot upgrade \"input.index_3\": Not a valid Raptor 3.0 index (the file is truncated).\n");
}

TEST_F(upgrade, partitioned_missing_part)
{
    for (size_t part = 0; part < 3u; ++part)
    {
        std::string const suffix = "_" + std::to_string(part);
        std::filesystem::copy_file(data("3.0.1.partitioned.index" + suffix), "input.index" + suffix);
    }

    expect_error("input.index", "[Error] The file \"input.index_3\" does not exist!\n");
}

TEST_F(upgrade, partitioned_part_as_input)
{
    std::filesystem::path const input = data("3.0.1.partitioned.index_0");
    expect_error(input,
                 "[Error] \"" + input.string()
                     + "\" is one part of a partitioned index. Pass the path of the index without the suffix "
                       "_<number>.\n");
}

TEST_F(upgrade, output_exists)
{
    {
        std::ofstream file{"raptor.index"};
    }

    cli_test_result const result =
        execute_app("raptor", "upgrade", "--input", data("3.0.1.index"), "--output raptor.index");
    EXPECT_EQ(result.out, std::string{});
    std::string const expected{"[Error] Validation failed for option --output: The file \"raptor.index\" already "
                               "exists!\n"};
    EXPECT_EQ(result.err, expected);
    RAPTOR_ASSERT_FAIL_EXIT(result);
}

TEST_F(upgrade, partitioned_output_exists)
{
    {
        std::ofstream file{"raptor.index_2"};
    }

    cli_test_result const result =
        execute_app("raptor", "upgrade", "--input", data("3.0.1.partitioned.index"), "--output raptor.index");
    EXPECT_EQ(result.out, std::string{});
    EXPECT_EQ(result.err, std::string{"[Error] The output file \"raptor.index_2\" already exists.\n"});
    RAPTOR_ASSERT_FAIL_EXIT(result);
    EXPECT_FALSE(std::filesystem::exists("raptor.index_0"));
}
