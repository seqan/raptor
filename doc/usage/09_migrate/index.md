# raptor migrate {#usage_migrate}

<!--
SPDX-FileCopyrightText: 2006-2026 Knut Reinert & Freie Universität Berlin
SPDX-FileCopyrightText: 2016-2026 Knut Reinert & MPI für molekulare Genetik
SPDX-License-Identifier: CC-BY-4.0
-->

[TOC]

`raptor migrate` converts an index created with Raptor 3.0 into the index format of this version of Raptor.

```bash
raptor migrate --input raptor.index --output migrated.index
```

Every index type of Raptor 3.0 can be migrated: IBF, partitioned IBF, and HIBF, each also if built with `--compressed`.
The migrated index contains the same Bloom filters as the original one. The files the index was built from are not
needed.

An index created with Raptor 2.0 must first be upgraded with `raptor upgrade` of Raptor 3.0.1, which needs the false
positive rate of the index. Migrating the result with this version of Raptor then completes the conversion.

\note
Raptor 3.0 and earlier called this subcommand `raptor upgrade`. `raptor upgrade` still works as an alias of
`raptor migrate`, but prints a warning. The alias will be removed in a future version of Raptor.

# Main parameters

## -​-input

The index to migrate. For partitioned indices, the suffix `_x`, where `x` is a number, must be omitted.

## -​-output

The migrated index. The file must not exist. The parts of a partitioned index are written to `<output>_0`,
`<output>_1`, and so on.

If the migration fails, for example because one of the parts is damaged, the files written so far are removed.

# Differences to the original index

## Compressed indices

This version of Raptor does not support compressed indices. A compressed index is decompressed, hence the migrated index
is as large as the migrated uncompressed index would be.

## Search results

`raptor search` checks the same Bloom filters as Raptor 3.0 did. However, the computation of thresholds has been
corrected since Raptor 3.0. For the same query and `--error`, the threshold can differ, and hence the reported user bins
can differ, too.

A new index built from the same files is not identical to the migrated one: this version of Raptor determines the size
of the Bloom filters differently.

## HIBF

### User bins

The user bins keep their IDs, which are the IDs `raptor search` reports. Raptor 3.0 numbered the user bins of an HIBF in
the order it built them, which may differ from the order in the layout.

In Raptor 3.0, the files of a user bin consisting of several files were stored as a single file name, joined by `;`.
They are now stored as separate files.

### Layout parameters

Raptor 3.0 did not store the parameters of the layout an HIBF was built from. The migrated index stores:

| Parameter                     | Value                                                                                  |
|-------------------------------|----------------------------------------------------------------------------------------|
| Number of user bins in layout | The number of user bins of the index.                                                  |
| tmax                          | The number of technical bins of the largest IBF, rounded up to a multiple of 64. The layout of Raptor 3.0 gives the top-level IBF exactly `tmax` technical bins. |
| Relaxed false positive rate   | The false positive rate. Raptor 3.0 did not relax the false positive rate of merged bins. |
| Empty bin fraction            | `0`. Raptor 3.0 did not reserve empty technical bins.                                  |
| Sketch bits, alpha, max rearrangement ratio, disable estimate union, disable rearrangement | The defaults, which are also the defaults of Raptor 3.0. If the layout was computed with other values, the index nevertheless reports the defaults. These parameters only describe how the layout was computed. |

For example, `raptor inspect --index migrated.index` reports for an HIBF with two IBFs, of which the top-level IBF
has four technical bins:

```
### Bloom filter parameters
## False positive rate = 0.05
## Relaxed false positive rate = 0.05
## Hash functions = 2
### Layout parameters
## Number of user bins in layout = 4
## tmax = 64
## Empty bin fraction = 0
## Sketch bits = 12
## alpha = 1.2
## Max rearrangement ratio = 0.5
## Disable estimate union = false
## Disable rearrangement = false
### Update state
## Track occupancy = false
## Number of IBFs = 2
## Original number of IBFs = 2
## Resized IBFs = 0
```

See \ref usage_inspect for the meaning of each value.

### Updating

A migrated HIBF cannot be updated with `raptor update`, because Raptor 3.0 did not reserve empty technical bins and
the index hence does not track the occupancy of its technical bins. To update the index, compute a new layout with
`raptor layout --empty-bin-fraction` and build a new index, see \ref usage_update_requirements.
