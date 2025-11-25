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
struct phaseshifter{
    double ns;   // substrate refractive index
    double nf;   // guiding film, refractive index
    double na;   // active region, refractive index
    double nab;  // active region, refractive index
    double nc;   // cover: air

    double w;    // rib width
    double h;    // film height
    double d;    // etching depth
    double hc;   // cladding height

    double lambda_min;
    double lambda_max;
    int lam_sweepnum;

    bool ishoriz;
    bool iswrapped;
    bool isupp;
    double hori_offset;          // x or y offset to center, PN interface
    double vert_offset;          // x or y offset to center, PN interface
    double npratio;          // np ratio
    double pdwidth_min;      // min wavelength
    double pdwidth_max;      // max wavelength
    int pdwidth_sweepnum;    // number
};

phaseshifter psstruct;

#endif
