#ifndef _TR7_SIMENGINE_SOLVEROPTS_H_
#define _TR7_SIMENGINE_SOLVEROPTS_H_
#pragma once


// 
// Enumeration of all the solvers available to 
// integrate a Block/Flock's continuous states.
//


namespace tr7
{

    enum class solveropts
    {
        Euler,

        Heun,
        BogSha,
        RK4,
        Tsit4,
        DOPRI4,
        Tsit5,
        DOPRI5,
        DOPRI7,
        DOPRI8,

        AB2,
        AB3,
        AB4,
        AB5, 

        LSERK3, 
        LSERK4
        
    };


}


#endif

