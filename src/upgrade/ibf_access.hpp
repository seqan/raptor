// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Provides seqan::hibf::inspector, which gives `raptor upgrade` access to the bits of an IBF.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#pragma once

#include <cstddef>
#include <cstdint>
#include <span>

#include <hibf/interleaved_bloom_filter.hpp>
#include <hibf/misc/bit_vector.hpp>
#include <hibf/misc/divide_and_ceil.hpp>

namespace seqan::hibf
{

/*!\brief Access to the private members of seqan::hibf::interleaved_bloom_filter.
 * \details
 * seqan::hibf::interleaved_bloom_filter declares `seqan::hibf::inspector` a friend, but leaves its definition to the
 * tool that needs it (hibf's own `util/inspect` defines another one). `raptor upgrade` needs to fill an IBF with the
 * bits of an IBF from an older index format, for which hibf has no public interface.
 *
 * There must be only one definition of this struct in Raptor; include this header only in `src/upgrade`.
 */
struct inspector
{
    //!\brief The 64-bit words holding the bits of `ibf`. Bit `i` is bit `i % 64` (LSB first) of word `i / 64`.
    static std::span<uint64_t> words(interleaved_bloom_filter & ibf) noexcept
    {
        bit_vector & bits = ibf; // A private base, accessible to a friend.
        return {bits.data(), divide_and_ceil(bits.size(), 64u)};
    }

    //!\brief The number of bins stored in the IBF, i.e. `bin_count()` rounded up to a multiple of 64.
    static size_t technical_bins(interleaved_bloom_filter const & ibf) noexcept
    {
        return ibf.technical_bins;
    }

    //!\brief The number of 64-bit words needed to store one bit for each bin.
    static size_t bin_words(interleaved_bloom_filter const & ibf) noexcept
    {
        return ibf.bin_words;
    }

    //!\brief The shift applied to a hash value before multiplicative hashing.
    static size_t hash_shift(interleaved_bloom_filter const & ibf) noexcept
    {
        return ibf.hash_shift;
    }
};

} // namespace seqan::hibf
