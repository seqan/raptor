// SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
// SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
// SPDX-License-Identifier: BSD-3-Clause

/*!\file
 * \brief Provides raptor::raptor_migrate.
 * \author Enrico Seiler <enrico.seiler AT fu-berlin.de>
 */

#pragma once

#include <raptor/argument_parsing/migrate_arguments.hpp>

namespace raptor
{

/*!\brief Converts an index created with Raptor 3.0 into the current index format.
 * \details
 * Reads `arguments.index_file` (all parts of a partitioned index) and writes the migrated index to
 * `arguments.output_file`. Throws if the index is not a Raptor 3.0 index or if an output file already exists.
 */
void raptor_migrate(migrate_arguments const & arguments);

} // namespace raptor
