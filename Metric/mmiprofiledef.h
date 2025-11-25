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

#define Pol   TE     // light polarization
struct waveguide {
    double ns;    // substrate refractive index
    double nf;    // guiding film, refractive index
    double na;   // active region, refractive index
    double nab;   // active region, refractive index
    double nc;    // cladding
    double nair;    // air

    double w;    // rib width
    double h;    // film height
    double d;  // etching depth
    double hc;  // cladding
    // double l;  // vacuum wavelength

    double lambda_min;
    double lambda_max;
    int lambda_sweepnum;
} ;

waveguide wgstruct;

#endif

