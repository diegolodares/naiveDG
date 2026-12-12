#ifdef _MSC_VER


#include "immersed_boundaries/ib_external.h"


//
// Visual Studio 2015 does not allow static inline members, we'll define them here
//


namespace naiveDG
{
    const scalar Wall_model<IB_wall_model_formula::logarithmic>::_yplus_intersect{ Wall_model<IB_wall_model_formula::logarithmic>::calculate_yplus_intersect() };
}


#endif
