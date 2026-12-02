// SPDX-FileCopyrightText: 2006-2024 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2024 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#include <raptor/test/cli_test.hpp>
#include <raptor/test/partitioned_layout.hpp>

struct build_hibf : public raptor_base, public testing::WithParamInterface<std::tuple<size_t, size_t, bool>>
{};

TEST_P(build_hibf, with_file)
{
    auto const [number_of_repeated_bins, window_size, run_parallel_tmp] = GetParam();
    bool const run_parallel = run_parallel_tmp && number_of_repeated_bins >= 32;

    cli_test_result const result = execute_app("raptor",
                                               "build",
                                               "--kmer 19",
                                               "--window",
                                               std::to_string(window_size),
                                               "--threads",
                                               run_parallel ? "2" : "1",
                                               "--output raptor.index",
                                               "--quiet",
                                               "--input",
                                               layout_path(number_of_repeated_bins));
    EXPECT_EQ(result.out, std::string{});
    EXPECT_EQ(result.err, std::string{});
    RAPTOR_ASSERT_ZERO_EXIT(result);

    compare_index<raptor::index_structure::hibf>(ibf_path(number_of_repeated_bins, window_size, is_hibf::yes),
                                                 "raptor.index");
}

TEST_P(build_hibf, with_shape)
{
    auto const [number_of_repeated_bins, window_size, run_parallel_tmp] = GetParam();
    bool const run_parallel = run_parallel_tmp && number_of_repeated_bins >= 32;

    cli_test_result const result = execute_app("raptor",
                                               "build",
                                               "--shape 1111111111111111111",
                                               "--window",
                                               std::to_string(window_size),
                                               "--threads",
                                               run_parallel ? "2" : "1",
                                               "--output raptor.index",
                                               "--quiet",
                                               "--input",
                                               layout_path(number_of_repeated_bins));
    EXPECT_EQ(result.out, std::string{});
    EXPECT_EQ(result.err, std::string{});
    RAPTOR_ASSERT_ZERO_EXIT(result);

    compare_index<raptor::index_structure::hibf>(ibf_path(number_of_repeated_bins, window_size, is_hibf::yes),
                                                 "raptor.index");
}

INSTANTIATE_TEST_SUITE_P(build_hibf_suite,
                         build_hibf,
                         testing::Combine(testing::Values(0, 16, 32),
                                          testing::Values(19, 23),
                                          testing::Values(true, false)),
                         [](testing::TestParamInfo<build_hibf::ParamType> const & info)
                         {
                             std::string name = std::to_string(std::max<int>(1, std::get<0>(info.param) * 4)) + "_bins_"
                                              + std::to_string(std::get<1>(info.param)) + "_window_"
                                              + (std::get<2>(info.param) ? "parallel" : "serial");
                             return name;
                         });

TEST_F(build_hibf, three_levels)
{
    cli_test_result const result = execute_app("raptor",
                                               "build",
                                               "--kmer 19",
                                               "--window 19",
                                               "--threads 1",
                                               "--output raptor.index",
                                               "--quiet",
                                               "--input",
                                               data("three_levels.layout"));
    EXPECT_EQ(result.out, std::string{});
    for (auto && subrange : std::views::split(result.err, '\n'))
    {
        std::string_view line{subrange.begin(), subrange.end()};
        if (line.empty())
            continue;
        EXPECT_TRUE(line.starts_with("[HIBF LAYOUT WARNING]") && line.ends_with("empty_bin_fraction is 0.")) << line;
    }
    RAPTOR_ASSERT_ZERO_EXIT(result);

    compare_index<raptor::index_structure::hibf>(data("three_levels.hibf"), "raptor.index");
}

TEST_F(build_hibf, verbose)
{
    cli_test_result const result = execute_app("raptor",
                                               "build",
                                               "--kmer 19",
                                               "--window 19",
                                               "--threads 1",
                                               "--output raptor.index",
                                               "--timing-output raptor.time",
                                               "--input",
                                               layout_path(32));
    EXPECT_EQ(result.out, std::string{});
    EXPECT_TRUE(result.err.starts_with("============= Timings ============="));
    EXPECT_TRUE(std::filesystem::exists("raptor.time"));
    RAPTOR_ASSERT_ZERO_EXIT(result);

    compare_index<raptor::index_structure::hibf>(ibf_path(32, 19, is_hibf::yes), "raptor.index");
}

// The first partition has merged user bins, the second has none. The timers combine all partitions: Without that,
// only the timers of the last partition were reported, and the merge timer had no time interval to average.
TEST_F(build_hibf, partitioned_timings)
{
    raptor::test::write_partitioned_layout("partitioned.layout", {data("128bins.layout"), data("test.layout")});

    cli_test_result const result = execute_app("raptor",
                                               "build",
                                               "--threads 1",
                                               "--output raptor.index",
                                               "--timing-output raptor.time",
                                               "--input partitioned.layout");
    EXPECT_EQ(result.out, std::string{});
    EXPECT_TRUE(result.err.starts_with("============= Timings =============")) << result.err;
    EXPECT_EQ(result.err.find("nan"), std::string::npos) << result.err;
    RAPTOR_ASSERT_ZERO_EXIT(result);

    EXPECT_TRUE(std::filesystem::exists("raptor.index_0"));
    EXPECT_TRUE(std::filesystem::exists("raptor.index_1"));

    std::ifstream timing_file{"raptor.time"};
    std::string const timings{std::istreambuf_iterator<char>{timing_file}, std::istreambuf_iterator<char>{}};
    EXPECT_TRUE(timings.starts_with("peak_memory_usage_in_kibibytes\t")) << timings;
    EXPECT_EQ(timings.find("nan"), std::string::npos) << timings;
}
