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

#ifndef RDL_INFO_H
#define RDL_INFO_H

#include <stddef.h>

#include "RDLforward.h"
#include "RingDecomposerLib.h"

struct RDL_URFinfo {
  unsigned nofWeights; /*number of different weights of cycle families occuring*/
  unsigned *nofProtos; /*array storing the number of prototypes for each weight*/
  unsigned char ***URFrel; /*array of 2D bit matrices. For each weight that a CF
                  can have there is a matrix that stores 1 at position [i,j] if
                  RCFs i and j (of this particular weight) are URF-related and 0
                  otherwise. Each row is a bitset, use the RDL_URFREL_* macros.*/
  unsigned nofURFs; /*number of URFs*/
  RDL_cfam ***URFs; /*array of tuples of RCFs that belong to the same URF*/
  unsigned *nofCFsPerURF; /*array that stores the number of RCFs that belong to each
                     URF*/
};

/** number of bytes of a row of the URF relation bit matrix */
#define RDL_URFREL_ROW_SIZE(nofProtos) (((size_t)(nofProtos) + 7) / 8)

/** tests if prototypes i and j of weight index w are URF-related (0 or 1) */
#define RDL_URFREL_GET(uInfo, w, i, j) \
  (((uInfo)->URFrel[w][i][(j) / 8] >> ((j) % 8)) & 1)

/** marks prototypes i and j of weight index w as URF-related (only [i,j]) */
#define RDL_URFREL_SET(uInfo, w, i, j) \
  ((uInfo)->URFrel[w][i][(j) / 8] |= (unsigned char)(1u << ((j) % 8)))

/** marks prototypes i and j of weight index w as not URF-related (only [i,j]) */
#define RDL_URFREL_CLEAR(uInfo, w, i, j) \
  ((uInfo)->URFrel[w][i][(j) / 8] &= (unsigned char)~(1u << ((j) % 8)))

/** returns the smallest index >= start of a prototype that is URF-related to
the one with the given row of the bit matrix, or nofProtos if there is none.
Skips empty bytes: the rows of large matrices are almost empty. */
unsigned RDL_nextURFrelated(const unsigned char *row, unsigned start, unsigned nofProtos);

/** deletes the URFinfo */
void RDL_deleteURFInfo(RDL_URFinfo *);

/** Uses Gaussian elimination to mark potentially URF-related CFs and checks
the previously marked CFs for URF-relation. Fills the URFinfo. */
RDL_URFinfo *RDL_checkURFRelation(RDL_cfURF *, RDL_graph *, RDL_sPathInfo*);

#endif
