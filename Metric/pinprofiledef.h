#ifndef PROFILEDEF_H
#define PROFILEDEF_H

// #define Pol   TE     // light polarization
// #define Wgpns 1.45   // substrate refractive index
// #define Wgpnf 3.45   // guiding film, refractive index
// #define Wgpna 3.44   // active region, refractive index
// #define Wgpnab 3.44   // active region, refractive index
// #define Wgpnc 1.0    // cover: air

// #define Wgpw  0.4    // rib width
// #define Wgph  0.35    // film height
// #define Wgpd  0.250  // etching depth
// # define Wgpl  1.550  // vacuum wavelength
//
// nc   w____       hc
// _____| na|_____  d   h
// |nf___________|      h
// |ns           |

#define Pol   TE     // light polarization
struct phaseshifter{
    double ns;   // substrate refractive index
    double nf;   // guiding film, refractive index
    double nc;   // cover: air

    double w;    // rib width
    double h;    // film height
    double d;    // etching depth
    double hc;   // cladding height

    double lambda_min;
    double lambda_max;
    int lam_sweepnum;

    double na_min;   // active region, min
    double na_max;   // active region, max
    int na_sweepnum;    // number
};

phaseshifter psstruct;

#endif
