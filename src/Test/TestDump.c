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

#include <float.h>
#include <stdio.h>
#include <stdlib.h>

#include "RDLdataStruct.h"
#include "TestDump.h"

/*
 * TODO: use RDL_INVALID_RC_COUNT. With MSVC, constants of the DLL can't be
 * linked, because RDL_API is always dllexport and never dllimport.
 */
#define RDL_DUMP_INVALID_RC_COUNT DBL_MAX

/*
 * Nodes and edges are deliberately not sorted: any change of the results,
 * including the order and the direction of the edges, must be visible.
 */
static void RDL_dump_nodes(const RDL_node* nodes, unsigned nof_nodes)
{
  unsigned idx;

  printf("  nodes");
  for (idx = 0; idx < nof_nodes; ++idx) {
    printf(" %u", nodes[idx]);
  }
  printf("\n");
}

static void RDL_dump_edges(RDL_edge* edges, unsigned nof_edges)
{
  unsigned idx;

  printf("  edges");
  for (idx = 0; idx < nof_edges; ++idx) {
    printf(" %u-%u", edges[idx][0], edges[idx][1]);
  }
  printf("\n");
}

static void RDL_dump_cycle(const char* name, unsigned number, const RDL_cycle* cycle)
{
  printf("%s %u urf %u rcf %u weight %u\n", name, number, cycle->urf,
      cycle->rcf, cycle->weight);
  RDL_dump_edges(cycle->edges, cycle->weight);
}

/* the number of relevant cycles can be too large for a double */
static void RDL_dump_nof_rc(double nof_rc)
{
  if (nof_rc == RDL_DUMP_INVALID_RC_COUNT) {
    printf(" cycles overflow\n");
  }
  else {
    printf(" cycles %.0f\n", nof_rc);
  }
}

static void RDL_dump_urfs(const RDL_data* data)
{
  unsigned idx, nof_urf, nof_nodes, nof_edges;
  RDL_node *nodes;
  RDL_edge *edges;

  nof_urf = RDL_getNofURF(data);
  printf("URFs %u\n", nof_urf);
  for (idx = 0; idx < nof_urf; ++idx) {
    printf("URF %u weight %u", idx, RDL_getWeightForURF(data, idx));
    RDL_dump_nof_rc(RDL_getNofRCForURF(data, idx));

    nof_nodes = RDL_getNodesForURF(data, idx, &nodes);
    RDL_dump_nodes(nodes, nof_nodes);
    free(nodes);

    nof_edges = RDL_getEdgesForURF(data, idx, &edges);
    RDL_dump_edges(edges, nof_edges);
    free(edges);
  }
}

static void RDL_dump_rcfs(const RDL_data* data)
{
  unsigned idx, nof_rcf, nof_nodes, nof_edges;
  RDL_node *nodes;
  RDL_edge *edges;

  nof_rcf = RDL_getNofRCF(data);
  printf("RCFs %u\n", nof_rcf);
  for (idx = 0; idx < nof_rcf; ++idx) {
    printf("RCF %u urf %u weight %u", idx, data->rcf_to_urf[idx][0],
        RDL_getWeightForRCF(data, idx));
    RDL_dump_nof_rc(RDL_getNofRCForRCF(data, idx));

    nof_nodes = RDL_getNodesForRCF(data, idx, &nodes);
    RDL_dump_nodes(nodes, nof_nodes);
    free(nodes);

    nof_edges = RDL_getEdgesForRCF(data, idx, &edges);
    RDL_dump_edges(edges, nof_edges);
    free(edges);
  }
}

static void RDL_dump_cycles(const char* title, const char* name,
    const RDL_data* data,
    unsigned (*getCycles)(const RDL_data*, RDL_cycle***))
{
  unsigned idx, nof_cycles;
  RDL_cycle **cycles;

  nof_cycles = getCycles(data, &cycles);
  printf("%s %u\n", title, nof_cycles);
  for (idx = 0; idx < nof_cycles; ++idx) {
    RDL_dump_cycle(name, idx, cycles[idx]);
  }
  RDL_deleteCycles(cycles, nof_cycles);
}

void RDL_dump_output(const RDL_data* data)
{
  RDL_dump_urfs(data);
  RDL_dump_rcfs(data);
  RDL_dump_cycles("prototypes", "prototype", data, RDL_getRCPrototypes);
  RDL_dump_cycles("SSSR", "cycle", data, RDL_getSSSR);
}
