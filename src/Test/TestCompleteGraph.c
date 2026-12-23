/*
 * This file is part of the RingDecomposerLib, licensed
 * under BSD New license (see LICENSE in the root directory).
 * Copyright (c) 2016
 * University of Hamburg, ZBH - Center for Bioinformatics
 * Niek Andresen, Florian Flachsenberg, Matthias Rarey
 *
 * Please cite:
 *
 * Kolodzik, A.; Urbaczek, S.; Rarey, M.
 * Unique Ring Families: A Chemically Meaningful Description
 * of Molecular Ring Topologies.
 * J. Chem. Inf. Model., 2012, 52 (8), pp 2013-2021
 *
 * Flachsenberg, F.; Andresen, N.; Rarey, M.
 * RingDecomposerLib: An Open-Source Implementation of
 * Unique Ring Families and Other Cycle Bases.
 * J. Chem. Inf. Model., 2017, 57 (2), pp 122-126
 */

/**
 * @file
 *
 * @brief Stress test with the complete graph K_n
 *
 * Usage:
 *
 *     TestCompleteGraph <n>
 *
 * K_n has C(n, 3) triangles, all of them cycle prototypes of weight 3,
 * and each one forms its own URF. For n >= 75 the number of prototypes
 * of one weight exceeds 2^16, which overflowed the size computation of
 * the URF relation matrix in 32 bit.
 *
 * Exit code 0 if the expected number of URFs is found, 1 otherwise.
 */

#include <stdio.h>
#include <stdlib.h>

#include "RingDecomposerLib.h"

int main(int argc, char **argv)
{
  RDL_graph *graph;
  RDL_data *data;
  unsigned n, i, j, nof_urf;
  unsigned long expected;

  if (argc != 2 || atoi(argv[1]) < 3) {
    fprintf(stderr, "usage: %s <n >= 3>\n", argv[0]);
    return 1;
  }
  n = (unsigned)atoi(argv[1]);
  expected = (unsigned long)n * (n - 1) * (n - 2) / 6;

  graph = RDL_initNewGraph(n);
  for (i = 0; i < n; ++i) {
    for (j = i + 1; j < n; ++j) {
      if (RDL_addUEdge(graph, i, j) == RDL_INVALID_RESULT) {
        fprintf(stderr, "could not add edge %u-%u\n", i, j);
        RDL_deleteGraph(graph);
        return 1;
      }
    }
  }

  data = RDL_calculate(graph);
  if (!data) {
    fprintf(stderr, "RDL_calculate failed\n");
    RDL_deleteGraph(graph);
    return 1;
  }

  nof_urf = RDL_getNofURF(data);
  printf("K_%u: %u URFs (expected %lu)\n", n, nof_urf, expected);

  /* RDL_deleteData also deletes the graph */
  RDL_deleteData(data);

  return nof_urf == expected ? 0 : 1;
}
