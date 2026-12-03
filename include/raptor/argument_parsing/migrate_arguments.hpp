// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Provides raptor::migrate_arguments.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#pragma once

#include <filesystem>

namespace raptor
{

struct migrate_arguments
{
    //!\brief The index to migrate. For a partitioned index, the path without the `_<part>` suffix.
    std::filesystem::path index_file{};
    //!\brief The migrated index. For a partitioned index, the parts are written to `<output_file>_<part>`.
    std::filesystem::path output_file{};

    // Determined by the parser, not set on the command line.
    //!\brief Whether `index_file` names a partitioned index, i.e. `<index_file>_0` exists.
    bool is_partitioned{false};
};

} // namespace raptor
