#ifndef _NAIVEDG_METIS_EXTENDED_H_
#define _NAIVEDG_METIS_EXTENDED_H_


//
// Defines a namespace to contain the METIS mesh partitioning library
// routines in a clean way.
//


#define _MY_METIS_EXTENSIONS_


namespace METIS
{

#ifdef _MSC_VER
    // disable some Visual Studio warnings that don't depend on me...
#pragma warning(push)
#pragma warning(disable : 4005)
#endif


#include "metis.h"


#ifdef _MY_METIS_EXTENSIONS_
    // I also have written some extra functions that extend the default METIS API
    extern "C"
    {
        // this one has been added to libmetis/meshpart.c, it is just a copy of METIS_PartMeshDual
        // that also returns the dual graph adjacency information, to avoid calling METIS_MeshToDual
        // twice
        int METIS_PartMeshDual_extended(idx_t *ne, idx_t *nn, idx_t *eptr, idx_t *eind,
            idx_t *vwgt, idx_t *vsize, idx_t *ncommon, idx_t *nparts,
            real_t *tpwgts, idx_t *options, idx_t *objval, idx_t *epart,
            idx_t *npart, idx_t **xadj, idx_t **adjncy);

    }
#endif


#ifdef _MSC_VER
#pragma warning(pop)
#endif


}


#endif