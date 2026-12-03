// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Provides raptor::raptor_3_0::index_reader, which reads an index created with Raptor 3.0.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#pragma once

#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <cereal/archives/binary.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include <seqan3/contrib/sdsl-lite.hpp>
#include <seqan3/search/kmer_index/shape.hpp>

#include <hibf/hierarchical_interleaved_bloom_filter.hpp>
#include <hibf/interleaved_bloom_filter.hpp>
#include <hibf/misc/divide_and_ceil.hpp>

#include "ibf_access.hpp"

/*!\brief The index format of Raptor 3.0.0 and 3.0.1.
 * \details
 * The format is frozen: it is mirrored here rather than read with the types that wrote it.
 * ```
 * uint32_t                               version (2)
 * uint64_t                               window size
 * seqan3::shape                          shape
 * uint8_t                                parts
 * bool                                   compressed
 * vector<vector<string>>                 bin path
 * double                                 false positive rate
 * bool                                   is HIBF
 * IBF  | HIBF                            data
 * ```
 * An IBF is a `seqan3::interleaved_bloom_filter`: six `size_t` (bins, technical bins, bin size, hash shift, bin words,
 * hash functions), followed by a `sdsl::bit_vector` or, if compressed, a `sdsl::sd_vector<>`. A `sdsl::bit_vector`
 * is a `uint8_t` width (1), a `float` growth factor, a `uint64_t` number of bits, and the bits as 64-bit words.
 * An HIBF is a `raptor::hierarchical_interleaved_bloom_filter` of Raptor 3.0: `vector<IBF>`,
 * `vector<vector<int64_t>>` next IBF IDs, `vector<string>` user bin file names (several files are joined by `;`),
 * and `vector<vector<int64_t>>` user bin IDs, where `-1` marks a merged bin.
 *
 * Unreleased development versions of Raptor after 3.0.1 also wrote index version 2, with the same IBF format but a
 * different HIBF format. The reader checks the structure closely, so that a file in another format is rejected
 * instead of being misread.
 */
namespace raptor::raptor_3_0
{

//!\brief The index version written by Raptor 3.0.0 and 3.0.1.
inline constexpr uint32_t index_version{2u};

//!\brief Thrown if a file is not a well-formed Raptor 3.0 index.
class malformed_index : public std::runtime_error
{
public:
    explicit malformed_index(std::string const & detail) :
        std::runtime_error{"Not a valid Raptor 3.0 index (" + detail + ")."}
    {}
};

//!\brief The parameters that precede the data of a Raptor 3.0 index.
struct index_parameters
{
    uint64_t window_size{};
    seqan3::shape shape{};
    uint8_t parts{};
    bool compressed{};
    //!\brief For an HIBF, each user bin is a single string, in which several files are separated by `;`.
    std::vector<std::vector<std::string>> bin_path{};
    double fpr{};
    bool is_hibf{};
};

/*!\brief Reads one file of an index created with Raptor 3.0.
 * \details
 * Call the member functions in the order of the format: read_version, read_parameters, then either read_ibf or
 * read_hibf, and finally expect_end.
 *
 * The IBFs are read directly into seqan::hibf::interleaved_bloom_filter. For an uncompressed IBF, the bits are read
 * into the memory of the new IBF without an intermediate copy. A compressed IBF is decompressed.
 */
class index_reader
{
public:
    index_reader() = delete;
    index_reader(index_reader const &) = delete;
    index_reader & operator=(index_reader const &) = delete;
    index_reader(index_reader &&) = delete;             // `archive` refers to `stream`.
    index_reader & operator=(index_reader &&) = delete; // `archive` refers to `stream`.
    ~index_reader() = default;

    explicit index_reader(std::filesystem::path const & path) :
        stream{path, std::ios::binary},
        file_size{std::filesystem::file_size(path)}
    {
        if (!stream.is_open())
            throw std::runtime_error{"Failed to open the index."};
    }

    //!\brief Reads the index version.
    uint32_t read_version()
    {
        uint32_t version{};
        archive(version);
        return version;
    }

    //!\brief Reads the parameters. Requires read_version to have returned raptor::raptor_3_0::index_version.
    index_parameters read_parameters()
    {
        index_parameters parameters{};
        archive(parameters.window_size,
                parameters.shape,
                parameters.parts,
                parameters.compressed,
                parameters.bin_path,
                parameters.fpr,
                parameters.is_hibf);
        return parameters;
    }

    //!\brief Reads a `seqan3::interleaved_bloom_filter`.
    seqan::hibf::interleaved_bloom_filter read_ibf(bool const compressed)
    {
        ibf_header const header = read_ibf_header();
        return compressed ? read_compressed_ibf(header) : read_uncompressed_ibf(header);
    }

    /*!\brief Reads a `raptor::hierarchical_interleaved_bloom_filter` of Raptor 3.0.
     * \details
     * Converts the bookkeeping of Raptor 3.0 into that of seqan::hibf::hierarchical_interleaved_bloom_filter.
     * The user bin IDs are kept, so they still refer to the bin path stored in the index.
     */
    seqan::hibf::hierarchical_interleaved_bloom_filter read_hibf(bool const compressed)
    {
        seqan::hibf::hierarchical_interleaved_bloom_filter hibf{};

        // std::vector of a non-arithmetic type: the size, then each element. See cereal/types/vector.hpp.
        cereal::size_type number_of_ibfs{};
        archive(cereal::make_size_tag(number_of_ibfs));
        if (number_of_ibfs == 0u)
            throw malformed_index{"the HIBF has no IBF"};
        for (size_t i = 0; i < number_of_ibfs; ++i)
            hibf.ibf_vector.push_back(read_ibf(compressed));

        std::vector<std::vector<int64_t>> next_ibf_id{};
        std::vector<std::string> user_bin_filenames{};
        std::vector<std::vector<int64_t>> ibf_bin_to_filename_position{};
        archive(next_ibf_id, user_bin_filenames, ibf_bin_to_filename_position);

        convert_bookkeeping(hibf, next_ibf_id, user_bin_filenames.size(), ibf_bin_to_filename_position);
        return hibf;
    }

    //!\brief Throws if the file contains more data.
    void expect_end()
    {
        if (stream.peek() != std::ifstream::traits_type::eof())
            throw malformed_index{"unexpected data after the end of the index"};
    }

private:
    //!\brief The file.
    std::ifstream stream{};
    //!\brief The size of the file in bytes.
    size_t file_size{};
    //!\brief Reads from `stream`.
    cereal::BinaryInputArchive archive{stream};

    //!\brief The members of a `seqan3::interleaved_bloom_filter` that precede its bits.
    struct ibf_header
    {
        size_t bins{};
        size_t technical_bins{};
        size_t bin_size{};
        size_t hash_shift{};
        size_t bin_words{};
        size_t hash_funs{};

        //!\brief The number of bits, i.e. `technical_bins * bin_size`.
        size_t bit_size{};
    };

    //!\brief The number of bytes that have not been read yet.
    size_t remaining_bytes()
    {
        auto const position = stream.tellg();
        if (position < 0)
            throw std::runtime_error{"Failed to determine the position in the index."}; // GCOVR_EXCL_LINE
        size_t const read_bytes = static_cast<size_t>(position);
        return read_bytes < file_size ? file_size - read_bytes : 0u;
    }

    //!\brief Reads and checks the members of a `seqan3::interleaved_bloom_filter` that precede its bits.
    ibf_header read_ibf_header()
    {
        ibf_header header{};
        archive(header.bins, header.technical_bins, header.bin_size, header.hash_shift, header.bin_words);
        archive(header.hash_funs);

        // Checked before constructing a seqan::hibf::interleaved_bloom_filter, whose constructor allocates the bits.
        if (header.bins == 0u || header.bin_size == 0u || header.hash_funs == 0u || header.hash_funs > 5u)
            throw malformed_index{"invalid IBF parameters"};
        if (header.technical_bins > std::numeric_limits<size_t>::max() / header.bin_size)
            throw malformed_index{"invalid IBF size"};

        header.bit_size = header.technical_bins * header.bin_size;
        return header;
    }

    /*!\brief Constructs an empty IBF matching `header`.
     * \details
     * seqan::hibf::interleaved_bloom_filter derives the technical bins, the bin words and the hash shift exactly like
     * `seqan3::interleaved_bloom_filter` did. Different values mean that `header` was not read from a Raptor 3.0 index.
     */
    static seqan::hibf::interleaved_bloom_filter make_ibf(ibf_header const & header)
    {
        seqan::hibf::interleaved_bloom_filter ibf{seqan::hibf::bin_count{header.bins},
                                                  seqan::hibf::bin_size{header.bin_size},
                                                  seqan::hibf::hash_function_count{header.hash_funs}};

        using inspector = seqan::hibf::inspector;
        if (inspector::technical_bins(ibf) != header.technical_bins || inspector::bin_words(ibf) != header.bin_words
            || inspector::hash_shift(ibf) != header.hash_shift || ibf.bit_size() != header.bit_size)
        {
            throw malformed_index{"inconsistent IBF parameters"};
        }

        return ibf;
    }

    //!\brief Reads an `sdsl::bit_vector` into a new IBF. See `sdsl::int_vector::CEREAL_LOAD_FUNCTION_NAME`.
    seqan::hibf::interleaved_bloom_filter read_uncompressed_ibf(ibf_header const & header)
    {
        uint8_t width{};
        float growth_factor{}; // Not needed.
        uint64_t size{};
        archive(width, growth_factor, size);

        if (width != 1u)
            throw malformed_index{"the bits of an IBF are not stored in a bit vector"};
        if (size != header.bit_size)
            throw malformed_index{"the size of a bit vector does not match its IBF"};

        size_t const bytes = seqan::hibf::divide_and_ceil(size, 64u) * sizeof(uint64_t);
        if (bytes > remaining_bytes())
            throw malformed_index{"the file is truncated"};

        seqan::hibf::interleaved_bloom_filter ibf = make_ibf(header);
        std::span<uint64_t> const words = seqan::hibf::inspector::words(ibf);
        // Holds because `technical_bins` is a multiple of 64.
        assert(words.size_bytes() == bytes);
        archive(cereal::binary_data(words.data(), bytes));

        return ibf;
    }

    /*!\brief Reads an `sdsl::sd_vector<>` and decompresses it into a new IBF.
     * \details
     * An `sd_vector` stores the position of the `i`-th set bit in two parts: the lower `wl` bits are `low[i]`, the
     * upper bits are the number of zeros that precede the `i`-th set bit in `high`. This mirrors
     * `sdsl::select_support_sd_trait::select`.
     */
    seqan::hibf::interleaved_bloom_filter read_compressed_ibf(ibf_header const & header)
    {
        seqan3::contrib::sdsl::sd_vector<> compressed{};
        archive(compressed);

        if (compressed.size() != header.bit_size)
            throw malformed_index{"the size of a compressed bit vector does not match its IBF"};
        if (compressed.wl >= 64u)
            throw malformed_index{"inconsistent compressed bit vector"};

        seqan::hibf::interleaved_bloom_filter ibf = make_ibf(header);
        std::span<uint64_t> const words = seqan::hibf::inspector::words(ibf);

        auto const & high = compressed.high;
        auto const & low = compressed.low;
        uint8_t const wl = compressed.wl;
        size_t const number_of_ones = low.size();
        size_t const high_size = high.size();
        uint64_t const * const high_words = high.data();

        size_t one{}; // The number of set bits decoded so far.
        for (size_t word_idx = 0; word_idx * 64u < high_size; ++word_idx)
        {
            uint64_t word = high_words[word_idx];
            if (size_t const bits_in_word = high_size - word_idx * 64u; bits_in_word < 64u)
                word &= (uint64_t{1} << bits_in_word) - 1u;

            for (; word != 0u; word &= word - 1u, ++one)
            {
                if (one == number_of_ones)
                    throw malformed_index{"inconsistent compressed bit vector"};

                size_t const high_position = word_idx * 64u + std::countr_zero(word);
                uint64_t const position = low[one] + (static_cast<uint64_t>(high_position - one) << wl);
                if (position >= header.bit_size)
                    throw malformed_index{"inconsistent compressed bit vector"};

                words[position / 64u] |= uint64_t{1} << (position % 64u);
            }
        }

        if (one != number_of_ones)
            throw malformed_index{"inconsistent compressed bit vector"};

        return ibf;
    }

    /*!\brief Sets the bookkeeping of `hibf` from that of a Raptor 3.0 HIBF.
     * \details
     * Raptor 3.0 marks a merged bin with the user bin ID `-1` and the ID of its child IBF in `next_ibf_id`. For all
     * other bins, `next_ibf_id` is the ID of the IBF itself. A parent IBF always has a lower ID than its children,
     * and the root is IBF 0. Checking this ensures that the IBFs form a tree with root 0.
     */
    static void convert_bookkeeping(seqan::hibf::hierarchical_interleaved_bloom_filter & hibf,
                                    std::vector<std::vector<int64_t>> const & next_ibf_id,
                                    size_t const number_of_user_bins,
                                    std::vector<std::vector<int64_t>> const & ibf_bin_to_user_bin_id)
    {
        size_t const number_of_ibfs = hibf.ibf_vector.size();

        if (next_ibf_id.size() != number_of_ibfs || ibf_bin_to_user_bin_id.size() != number_of_ibfs)
            throw malformed_index{"inconsistent number of IBFs"};
        if (number_of_user_bins == 0u)
            throw malformed_index{"the HIBF has no user bin"};

        hibf.number_of_user_bins = number_of_user_bins;
        hibf.next_ibf_id.resize(number_of_ibfs);
        hibf.ibf_bin_to_user_bin_id.resize(number_of_ibfs);
        hibf.prev_ibf_id.resize(number_of_ibfs); // The root keeps `{.ibf_idx = 0, .bin_idx = 0}`.
        std::vector<bool> has_parent(number_of_ibfs, false);

        for (size_t ibf_idx = 0; ibf_idx < number_of_ibfs; ++ibf_idx)
        {
            size_t const number_of_bins = hibf.ibf_vector[ibf_idx].bin_count();
            std::vector<int64_t> const & old_next = next_ibf_id[ibf_idx];
            std::vector<int64_t> const & old_user_bins = ibf_bin_to_user_bin_id[ibf_idx];

            if (old_next.size() != number_of_bins || old_user_bins.size() != number_of_bins)
                throw malformed_index{"inconsistent number of bins"};

            std::vector<uint64_t> & new_next = hibf.next_ibf_id[ibf_idx];
            std::vector<uint64_t> & new_user_bins = hibf.ibf_bin_to_user_bin_id[ibf_idx];
            new_next.resize(number_of_bins);
            new_user_bins.resize(number_of_bins);

            for (size_t bin_idx = 0; bin_idx < number_of_bins; ++bin_idx)
            {
                int64_t const user_bin = old_user_bins[bin_idx];
                int64_t const next = old_next[bin_idx];

                if (user_bin == -1) // Merged bin.
                {
                    // `next <= ibf_idx` also excludes the root and the IBF itself.
                    if (next <= static_cast<int64_t>(ibf_idx) || static_cast<uint64_t>(next) >= number_of_ibfs)
                        throw malformed_index{"invalid child IBF"};

                    size_t const child = static_cast<size_t>(next);
                    if (has_parent[child])
                        throw malformed_index{"invalid child IBF"};

                    has_parent[child] = true;
                    hibf.prev_ibf_id[child] = {.ibf_idx = ibf_idx, .bin_idx = bin_idx};
                    new_next[bin_idx] = child;
                    new_user_bins[bin_idx] = seqan::hibf::bin_kind::merged;
                }
                else
                {
                    if (user_bin < 0 || static_cast<uint64_t>(user_bin) >= number_of_user_bins
                        || next != static_cast<int64_t>(ibf_idx))
                    {
                        throw malformed_index{"invalid user bin"};
                    }

                    new_next[bin_idx] = ibf_idx;
                    new_user_bins[bin_idx] = static_cast<uint64_t>(user_bin);
                }
            }
        }

        for (size_t ibf_idx = 1; ibf_idx < number_of_ibfs; ++ibf_idx)
            if (!has_parent[ibf_idx])
                throw malformed_index{"an IBF is not part of the hierarchy"};
    }
};

} // namespace raptor::raptor_3_0
