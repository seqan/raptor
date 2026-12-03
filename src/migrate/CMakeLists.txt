# SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
# SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
# SPDX-License-Identifier: BSD-3-Clause

cmake_minimum_required (VERSION 3.25...3.30)

if (TARGET raptor::migrate)
    return ()
endif ()

add_library ("raptor_migrate" STATIC raptor_migrate.cpp)
target_link_libraries ("raptor_migrate" PUBLIC "raptor::interface")
add_library (raptor::migrate ALIAS raptor_migrate)
