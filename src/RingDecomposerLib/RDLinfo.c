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

#include "RDLinfo.h"

#include <stdio.h>
#include <stdlib.h>
#include "RDLcycleFams.h"
#include "RDLrelation.h"

/** allocates the matrices in urfInfo */
RDL_URFinfo *RDL_initUrfInfo(RDL_cfURF *RCFs, RDL_graph *graph)
{
  RDL_URFinfo *urfInfo;
  unsigned char ***URFrel;
  unsigned numOfWeights = 1;
  unsigned *numOfProtos;
  unsigned i, j, currWeight, currIdx;
  size_t rowSize;
  urfInfo = malloc(sizeof(*urfInfo));

  /* count number of different weights occuring*/
  currWeight = RCFs->fams[0]->weight;
  for(i=0; i<RCFs->nofFams; ++i)
  {
    if(RCFs->fams[i]->weight != currWeight)
    {
      ++numOfWeights;
      currWeight = RCFs->fams[i]->weight;
    }
  }

  /* for each weight count number of different prototypes */
  numOfProtos = malloc(numOfWeights * sizeof(*numOfProtos));
  for(i=0; i<numOfWeights; ++i)
  {
    numOfProtos[i] = 0;
  }
  currWeight = RCFs->fams[0]->weight;
  currIdx = 0;
  for(i=0; i<RCFs->nofFams; ++i)
  {
    if(RCFs->fams[i]->weight != currWeight)
    {
      ++currIdx;
      currWeight = RCFs->fams[i]->weight;
    }
    ++numOfProtos[currIdx];
  }

  /*allocate everything, one zero initialized bit matrix per weight*/
  URFrel = malloc(numOfWeights * sizeof(*URFrel));
  for(i=0; i<numOfWeights; ++i)
  {
    rowSize = RDL_URFREL_ROW_SIZE(numOfProtos[i]);
    URFrel[i] = malloc(numOfProtos[i] * sizeof(*URFrel[i]));
    /* calloc multiplies in size_t, the size can exceed the range of unsigned */
    *URFrel[i] = calloc(numOfProtos[i], rowSize * sizeof(**URFrel[i]));
    for(j=1; j<numOfProtos[i]; ++j)
    {
      URFrel[i][j] = URFrel[i][j-1] + rowSize;
    }
  }

  urfInfo->nofWeights = numOfWeights;
  urfInfo->nofProtos = numOfProtos;
  urfInfo->URFrel = URFrel;

  return urfInfo;
}

void RDL_deleteURFInfo(RDL_URFinfo *uInfo)
{
  unsigned i;
  for(i=0; i<uInfo->nofWeights; ++i)
  {
    free(uInfo->URFrel[i][0]);
    free(uInfo->URFrel[i]);
  }
  free(uInfo->URFrel);
  free(uInfo->nofProtos);
  for(i=0; i<uInfo->nofURFs; ++i)
  {
    free(uInfo->URFs[i]);
  }
  free(uInfo->URFs);
  free(uInfo->nofCFsPerURF);
  free(uInfo);
}

unsigned RDL_nextURFrelated(const unsigned char *row, unsigned start, unsigned nofProtos)
{
  unsigned idx = start;

  while (idx < nofProtos) {
    if (!(row[idx / 8] >> (idx % 8))) {
      /* no more bits in this byte, continue with the next one that isn't empty */
      idx = (idx / 8 + 1) * 8;
      while (idx < nofProtos && !row[idx / 8]) {
        idx += 8;
      }
    }
    else if ((row[idx / 8] >> (idx % 8)) & 1) {
      return idx;
    }
    else {
      ++idx;
    }
  }

  return nofProtos;
}

/** returns the number of URFs. */
unsigned RDL_countURFs(RDL_URFinfo *uInfo)
{
  unsigned URFRelCount=0, weightIdx, i, j;
  char **alreadyInURF; /*for each weight: an array storing if a RCF is already
                        part of a URF*/

  alreadyInURF = malloc(uInfo->nofWeights * sizeof(*alreadyInURF));
  for(i=0; i<uInfo->nofWeights; ++i)
  {
    alreadyInURF[i] = malloc(uInfo->nofProtos[i] * sizeof(*alreadyInURF[i]));
  }
  for(i=0; i<uInfo->nofWeights; ++i)
  {
    for(j=0; j<uInfo->nofProtos[i]; ++j)
    {
      alreadyInURF[i][j] = 0;
    }
  }

  /*count number of 1s indicating URF-relation*/
  for(weightIdx=0; weightIdx<uInfo->nofWeights; ++weightIdx)
  {
    for(i=0; i<uInfo->nofProtos[weightIdx]; ++i)
    {
      if(alreadyInURF[weightIdx][i] == 1 || !RDL_URFREL_GET(uInfo, weightIdx, i, i))
      {
        continue;
      }
      /* i is related to itself (checked above), so this is a new URF */
      for(j=i; j<uInfo->nofProtos[weightIdx];
          j=RDL_nextURFrelated(uInfo->URFrel[weightIdx][i], j+1, uInfo->nofProtos[weightIdx]))
      {
        alreadyInURF[weightIdx][j] = 1;
      }
      ++URFRelCount;
    }
  }

  for(i=0; i<uInfo->nofWeights; ++i)
  {
    free(alreadyInURF[i]);
  }
  free(alreadyInURF);
  return URFRelCount;
}

/** returns the index in the array of RCFs (fams) that the RCF with the weight
at the index "weight" and position j has */
unsigned RDL_idxWeight(RDL_URFinfo *uInfo, unsigned weight, unsigned j)
{
  unsigned i, sum = 0;
  for(i=0; i<weight; ++i)
  {
    sum += uInfo->nofProtos[i];
  }
  return sum + j;
}

/** adds the CF with the index 'RCFIdx' to the URF with the index 'URFIdx'.
sNeeds the number of RCFs already in the URF as third parameter
'previouslyAlloced' */
void RDL_addRCFtoURF(unsigned RCFIdx, unsigned URFIdx, unsigned previouslyAlloced,
                     RDL_cfam ***URFs, RDL_cfURF *CFs)
{
  if(previouslyAlloced == 0)
  {
    URFs[URFIdx] = malloc((previouslyAlloced+1) * sizeof(*URFs[URFIdx]));
  }
  else
  {
    URFs[URFIdx] = realloc(URFs[URFIdx], (previouslyAlloced+1) *
                           sizeof(*URFs[URFIdx]));
  }
  URFs[URFIdx][previouslyAlloced] =  CFs->fams[RCFIdx];
}

void RDL_fillURFs(RDL_URFinfo *uInfo, RDL_cfURF *CFs)
{
  RDL_cfam ***URFs;
  unsigned *nofRCFs;
  unsigned currURFIdx=0;
  unsigned i,j,k;
  char **alreadyInURF; /*for each weight: an array storing if a RCF is already
                        part of a URF*/

  alreadyInURF = malloc(uInfo->nofWeights * sizeof(*alreadyInURF));
  for(i=0; i<uInfo->nofWeights; ++i)
  {
    alreadyInURF[i] = malloc(uInfo->nofProtos[i] * sizeof(*alreadyInURF[i]));
  }
  for(i=0; i<uInfo->nofWeights; ++i)
  {
    for(j=0; j<uInfo->nofProtos[i]; ++j)
    {
      alreadyInURF[i][j] = 0;
    }
  }

  URFs = malloc(uInfo->nofURFs * sizeof(*URFs));
  nofRCFs = malloc(uInfo->nofURFs * sizeof(*nofRCFs));
  for(i=0; i<uInfo->nofURFs; ++i)
  {
    nofRCFs[i] = 0;
  }

  for(i=0; i<uInfo->nofWeights; ++i)
  {
    for(j=0; j<uInfo->nofProtos[i]; ++j)
    {
      /*if this family is not already part of a URF*/
      if(RDL_URFREL_GET(uInfo, i, j, j) && (alreadyInURF[i][j] == 0))
      {
        for(k=j; k<uInfo->nofProtos[i];
            k=RDL_nextURFrelated(uInfo->URFrel[i][j], k+1, uInfo->nofProtos[i]))
        {
          /*add to current URF the CFs with the given Idx*/
          RDL_addRCFtoURF(RDL_idxWeight(uInfo,i,k),currURFIdx,
                          nofRCFs[currURFIdx],URFs,CFs);
          ++nofRCFs[currURFIdx];
          alreadyInURF[i][k] = 1;
        }
        ++currURFIdx;
      }
    }
  }

  for(i=0; i<uInfo->nofWeights; ++i)
  {
    free(alreadyInURF[i]);
  }
  free(alreadyInURF);
  uInfo->URFs=URFs;
  uInfo->nofCFsPerURF = nofRCFs;
}

RDL_URFinfo *RDL_checkURFRelation(RDL_cfURF *RCFs, RDL_graph *graph, RDL_sPathInfo* spi)
{
  RDL_URFinfo *uInfo = RDL_initUrfInfo(RCFs, graph);
  RDL_findRelations(RCFs, graph, uInfo, spi);

  uInfo->nofURFs = RDL_countURFs(uInfo);
  RDL_fillURFs(uInfo, RCFs);
  return uInfo;
}

