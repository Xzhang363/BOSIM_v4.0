/*
 * METRIC-Application:
 * rib waveguide, VEIMS mode analysis
 */

// #include<stdio.h>
// #include<stdlib.h>
//
#include <vector>
#include <math.h>
#include"metric.h"

#include <sstream>
#include <iostream>
#include <fstream>
#include <climits>

#include <getopt.h>
#include "wpnprofiledef.h"

#include <string.h>
#include <cassert>

// #include <omp.h>
#include <pthread.h>

#include <sys/time.h>
#include <time.h>

// Waveguide_S psstruct;

using std::string;
using std::cout;
using std::endl;
// using std::ofstream;
using namespace std;

// global variable for parallel
double lamstep=1000;
double pdwidthstep=1000;
double* neff;
double* w_eff;
WgCrs (*funwgdef) (double, double, double*);

pthread_mutex_t mutex;

namespace utils {
    string filename; // input file name
    string outputfile; //output file name, default: 'output.txt'
    double wavelength;

    void print_usage() {
        cout << "Usage:\n" << "\trib-s -w wavelength | -i <input file>" << endl;
        exit(0);
    }

    int parse_args(int argc, char **argv) {
        filename = "";
        outputfile = "output.txt";
        int opt;

        /* if (argc < 1) { */
            // print_usage();
        /* } */

        while ((opt = getopt(argc, argv, "w:i:o:h")) != EOF) {
            cout << opt <<endl;
            switch (opt) {
                case 'w':
                    cout << "here"<<endl;
                    wavelength=::atof(optarg);
                    cout << wavelength<<endl;
                    break;
                case 'i':
                    filename = optarg;
                    break;
                case 'o':
                    outputfile = optarg;
                    break;
                case 'h':
                case '?':
                default:
                    cout << "here"<<endl;
                    print_usage();
            }
        }
        // if (filename.length() == 0 )
            // p rint_usage();
        return 0;
    }

    int read_file(string filename) {
        string line;
        string word1;
        string word2;
        std::ifstream inputf(filename.c_str(), std::ifstream::in);

        while(getline(inputf,line))
        {
            if(line=="")
                continue;
            stringstream ss(line);
            cout<<line<<endl;
            ss >> word1;
            ss >> word2;
            if(word1=="ns") {
                psstruct.ns=::atof(word2.c_str());
            } else if(word1=="nf") {
                psstruct.nf=::atof(word2.c_str());
            } else if(word1=="na") {
                psstruct.na=::atof(word2.c_str());
            } else if(word1=="nab") {
                psstruct.nab=::atof(word2.c_str());
            } else if(word1=="nc") {
                psstruct.nc=::atof(word2.c_str());
            } else if(word1=="w") {
                psstruct.w=::atof(word2.c_str());
            } else if(word1=="h") {
                psstruct.h=::atof(word2.c_str());
            } else if(word1=="hc") {
                psstruct.hc=::atof(word2.c_str());
            } else if(word1=="d") {
                psstruct.d=::atof(word2.c_str());
            } else if(word1=="lambda_min") {
                psstruct.lambda_min=::atof(word2.c_str());
            } else if(word1=="lambda_max") {
                psstruct.lambda_max=::atof(word2.c_str());
            } else if(word1=="lambda_SweepNum") {
                psstruct.lam_sweepnum=::atof(word2.c_str());
            } else if(word1=="devtype") {
                if (strncmp(word2.c_str(),"horizontal",10)==0)
                    psstruct.ishoriz=true;
                else if (strncmp(word2.c_str(),"vertical-p",10)==0){
                    psstruct.ishoriz=false;
                    psstruct.isupp=true;           // up layer p area
                } else if (strncmp(word2.c_str(),"vertical-n",10)==0){
                    psstruct.ishoriz=false;
                    psstruct.isupp=false;           // up layer p area
                } else if (strncmp(word2.c_str(),"wrapped-n",10)==0){
                    psstruct.iswrapped=true;
                    psstruct.isupp=false;           // up layer p area
                } else if (strncmp(word2.c_str(),"wrapped-p",10)==0){
                    psstruct.iswrapped=true;
                    psstruct.isupp=true;           // up layer p area
                } else{
                    cout << "Error Type: horizontal/vertical" << endl;
                    exit(-1);
                }
            } else if(word1=="hori_offset") {
                psstruct.hori_offset=::atof(word2.c_str());
            } else if(word1=="vert_offset") {
                psstruct.vert_offset=::atof(word2.c_str());
            } else if(word1=="npratio") {
                psstruct.npratio=::atof(word2.c_str());
            } else if(word1=="pdwidth_min") {
                psstruct.pdwidth_min=::atof(word2.c_str());
            } else if(word1=="pdwidth_max") {
                psstruct.pdwidth_max=::atof(word2.c_str());
            } else if(word1=="pdwidth_SweepNum") {
                psstruct.pdwidth_sweepnum=::atof(word2.c_str());
            }
        }

        inputf.close();
        return 0;
    }

    int write_file(double* neff, double* w_eff) {
        std::ofstream outputf;
        outputf.open("output.txt");

        outputf.precision(15);

        outputf << psstruct.pdwidth_min<< " " << psstruct.pdwidth_max << " " << psstruct.pdwidth_sweepnum << endl;
        outputf << psstruct.lambda_min << " " << psstruct.lambda_max << " " << psstruct.lam_sweepnum << endl;

        for(int ii=0; ii<psstruct.pdwidth_sweepnum; ii=ii+1){
            outputf << w_eff[ii] << " ";
        }
        outputf << endl;

        for(int ii=0; ii<psstruct.pdwidth_sweepnum; ii=ii+1){
            for(int jj=0; jj<psstruct.lam_sweepnum; jj=jj+1){
                outputf << neff[ii*psstruct.lam_sweepnum+jj] << " ";
            }
            outputf << endl;
        }
        outputf.close();
        return 0;
    }
}//namespace utils

/* plots: display window */
/* waveguide definition */
WgCrs horzwgdef(double wavelength, double pdwidth, double* w_eff)
{
    if (pdwidth<1.0E-8){
        *w_eff = 0;
        WgCrs g(3, 1);
	    g.lambda = wavelength;

        g.hx(0) = 0.0;
	    g.hx(1) = psstruct.h-psstruct.d;
	    g.hx(2) = psstruct.h;
	    g.hx(3) = psstruct.h+psstruct.hc;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nf;
        g.n(1,2) = psstruct.nf;

	    g.n(2,0) = psstruct.nc;
	    g.n(2,1) = psstruct.nf;
        g.n(2,2) = psstruct.nc;

	    g.n(3,0) = psstruct.nc;
	    g.n(3,1) = psstruct.nc;
	    g.n(3,2) = psstruct.nc;

	    g.n(4,0) = 1.0;
	    g.n(4,1) = 1.0;
	    g.n(4,2) = 1.0;
        return g;     //return g and effective depletion width
    }

    assert(pdwidth>0);

    assert(psstruct.hori_offset<=psstruct.w/2.0);
    assert(psstruct.hori_offset>=-psstruct.w/2.0);

    // if ((psstruct.hori_offset<= -psstruct.w/2.0)
    if ((psstruct.hori_offset-pdwidth <= -psstruct.w/2.0)
        && (psstruct.hori_offset+ pdwidth*psstruct.npratio >= psstruct.w/2.0))
    {
        *w_eff = psstruct.w;
	    WgCrs g(3, 1);
	    g.lambda = wavelength;

        g.hx(0) = 0.0;
	    g.hx(1) = psstruct.h-psstruct.d;
	    g.hx(2) = psstruct.h;
	    g.hx(3) = psstruct.h+psstruct.hc;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nab;
        g.n(1,2) = psstruct.nf;

	    g.n(2,0) = psstruct.nc;
	    g.n(2,1) = psstruct.na;
        g.n(2,2) = psstruct.nc;

	    g.n(3,0) = psstruct.nc;
	    g.n(3,1) = psstruct.nc;
	    g.n(3,2) = psstruct.nc;

	    g.n(4,0) = 1.0;
	    g.n(4,1) = 1.0;
	    g.n(4,2) = 1.0;
        return g;
    } else if(psstruct.hori_offset-pdwidth <= -psstruct.w/2.0) {
        *w_eff = psstruct.w/2.+ psstruct.hori_offset+pdwidth*psstruct.npratio;

        WgCrs g(3, 2);
	    g.lambda = wavelength;

        g.hx(0) = 0.0;
	    g.hx(1) = psstruct.h-psstruct.d;
	    g.hx(2) = psstruct.h;
	    g.hx(3) = psstruct.h+psstruct.hc;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.hori_offset+pdwidth*psstruct.npratio;
        g.hy(2) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;
	    g.n(0,3) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nab;
        g.n(1,2) = psstruct.nf;
        g.n(1,3) = psstruct.nf;

	    g.n(2,0) = psstruct.nc;
	    g.n(2,1) = psstruct.na;
        g.n(2,2) = psstruct.nf;
        g.n(2,3) = psstruct.nc;

	    g.n(3,0) = psstruct.nc;
	    g.n(3,1) = psstruct.nc;
	    g.n(3,2) = psstruct.nc;
	    g.n(3,3) = psstruct.nc;

	    g.n(4,0) = 1.0;
	    g.n(4,1) = 1.0;
	    g.n(4,2) = 1.0;
	    g.n(4,3) = 1.0;
        return g;
    } else if(psstruct.hori_offset+pdwidth*psstruct.npratio >= psstruct.w/2.0) {

        *w_eff = psstruct.w/2 - psstruct.hori_offset + pdwidth;

        WgCrs g(3, 2);
	    g.lambda = wavelength;

        g.hx(0) = 0.0;
	    g.hx(1) = psstruct.h-psstruct.d;
	    g.hx(2) = psstruct.h;
	    g.hx(3) = psstruct.h+psstruct.hc;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.hori_offset-pdwidth;
        g.hy(2) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;
	    g.n(0,3) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nf;
        g.n(1,2) = psstruct.nab;
        g.n(1,3) = psstruct.nf;

	    g.n(2,0) = psstruct.nc;
	    g.n(2,1) = psstruct.nf;
        g.n(2,2) = psstruct.na;
        g.n(2,3) = psstruct.nc;

	    g.n(3,0) = psstruct.nc;
	    g.n(3,1) = psstruct.nc;
	    g.n(3,2) = psstruct.nc;
	    g.n(3,3) = psstruct.nc;

	    g.n(4,0) = 1.0;
	    g.n(4,1) = 1.0;
	    g.n(4,2) = 1.0;
	    g.n(4,3) = 1.0;
        return g;

    } else {
        assert(psstruct.hori_offset-pdwidth<=psstruct.w/2.0+0.00001);
        assert(psstruct.hori_offset-pdwidth>=-psstruct.w/2.0-0.000001);

        *w_eff = pdwidth*(1+psstruct.npratio);

        WgCrs g(3, 3);
	    g.lambda = wavelength;

	    g.hx(0) = 0.0;
	    g.hx(1) = psstruct.h-psstruct.d;
	    g.hx(2) = psstruct.h;
	    g.hx(3) = psstruct.h+psstruct.hc;

	    // g.hy(0) = -psstruct.w/2.0;
	    g.hy(0) = -psstruct.w/2.0;
        // g.hy(1) =  psstruct.offset+pwidth;
        g.hy(1) =  psstruct.hori_offset-pdwidth;
        g.hy(2) =  psstruct.hori_offset+pdwidth*psstruct.npratio;
        g.hy(3) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;
        g.n(0,3) = psstruct.ns;
        g.n(0,4) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nf;
	    g.n(1,2) = psstruct.nab;
        g.n(1,3) = psstruct.nf;
        g.n(1,4) = psstruct.nf;

	    g.n(2,0) = psstruct.ns;
	    g.n(2,1) = psstruct.nf;
	    g.n(2,2) = psstruct.na;
        g.n(2,3) = psstruct.nf;
        g.n(2,4) = psstruct.ns;

	    g.n(3,0) = psstruct.nc;
	    g.n(3,1) = psstruct.nc;
	    g.n(3,2) = psstruct.nc;
        g.n(3,3) = psstruct.nc;
        g.n(3,4) = psstruct.nc;

	    g.n(4,0) = 1.0;
	    g.n(4,1) = 1.0;
	    g.n(4,2) = 1.0;
        g.n(4,3) = 1.0;
        g.n(4,4) = 1.0;
	    // g.lambda = psstruct.l;
	    return g;
    }
}

WgCrs vertwgdef_2(double wavelength, double pdwidth, double* w_eff)
{
    double ghx1,ghx2;
    // double wrappedpn_hx[6],wrappedpn_hy[6];
    // double wrappedpn_nref[6][6];

    char hori_layers;
    char vert_layers;

    std::vector<double> wrappedpn_hx, wrappedpn_hy,wrappedpn_nref;

    if (pdwidth < 1E-6){
        *w_eff = 0;
        hori_layers=3;
        vert_layers=1;
        wrappedpn_hx = {0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc};
        wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
        wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf, psstruct.nf, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0, 1.0, 1.0 \
        };
    } else{

    if (psstruct.isupp){
        ghx1 = psstruct.h-psstruct.d/2.+psstruct.vert_offset-pdwidth*psstruct.npratio;
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset+pdwidth;
    } else {
        ghx1 = psstruct.h-psstruct.d/2.+psstruct.vert_offset-pdwidth;
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset+pdwidth*psstruct.npratio;
    }

    if ((ghx1 <= 0) && (ghx2 >= psstruct.h)){
        *w_eff = psstruct.h;
        hori_layers=3;
        vert_layers=1;
        wrappedpn_hx = {0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc};
        wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
        wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0, 1.0, 1.0 \
        };
    } else if (ghx2 >= psstruct.h) {
        *w_eff = psstruct.h-ghx1;

        hori_layers=4;
        vert_layers=1;
        wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
        if (ghx2 > psstruct.h-psstruct.d){
            wrappedpn_hx = {0, psstruct.h-psstruct.d, ghx1, psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf, psstruct.nf, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0 \
            };
        } else {
            wrappedpn_hx = {0, ghx1, psstruct.h-psstruct.d, psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf, psstruct.nf, \
                psstruct.nf, psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0 \
            };
        }
    } else if (ghx1 <= 0) {
        *w_eff = ghx2;
        hori_layers=4;
        vert_layers=1;
        wrappedpn_hx = {0, psstruct.h-psstruct.d, ghx2, psstruct.h,psstruct.h+psstruct.hc};
        wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
        wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0 \
        };
    } else if ((ghx2 < psstruct.h) && (ghx1 > 0)) {
        *w_eff = ghx2-ghx1;
        hori_layers=5;
        vert_layers=1;
        wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
        if (ghx2 > psstruct.h-psstruct.d){
            wrappedpn_hx = {0, psstruct.h-psstruct.d, ghx1, ghx2, psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf, psstruct.nf, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0 \
            };
        } else{
            wrappedpn_hx = {0, ghx1, psstruct.h-psstruct.d,  ghx2, psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf, psstruct.nf, \
                psstruct.nf, psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0 \
            };
        }
    }
    }

    //load the parameters
    WgCrs g(hori_layers, vert_layers);
    g.lambda = wavelength;
    for (char ii=0; ii<=hori_layers;ii=ii+1){
        g.hx(ii)=wrappedpn_hx[ii];
        // printf("%d: %f \n", ii, wrappedpn_hx[ii]);
    }
    for (char ii=0; ii<=vert_layers;ii=ii+1){
        g.hy(ii)=wrappedpn_hy[ii];
    }

    for (char ii=0; ii<hori_layers+2;ii=ii+1){
        for (char jj=0; jj<vert_layers+2;jj=jj+1){
            // cout << ii << "," << jj << ":" << wrappedpn_nref[ii*(vert_layers+2)+jj] << endl;
            g.n(ii,jj)=wrappedpn_nref[ii*(vert_layers+2)+jj];

            // printf("%d, %d: %f \n", ii, jj, wrappedpn_nref[ii*(vert_layers+2)+jj]);
        }
    }
    return g;
}

WgCrs wrappedwgdef(double wavelength, double pdwidth, double* w_eff)
{
    double ghx1,ghx2;
    double ghy1,ghy2;

    char hori_layers;
    char vert_layers;

    std::vector<double> wrappedpn_hx, wrappedpn_hy,wrappedpn_nref;

    if (pdwidth < 1E-6){
        *w_eff = 0;
        hori_layers=3;
        vert_layers=2;
        wrappedpn_hx = {0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc};
        wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
        wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf, psstruct.nf, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0, 1.0, 1.0 \
        };
    } else{

    if (psstruct.isupp){
        ghx1 = psstruct.h-psstruct.d/2.+psstruct.vert_offset-pdwidth*psstruct.npratio;
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset+pdwidth;
        ghy1=psstruct.hori_offset-pdwidth;
        ghy2=psstruct.hori_offset+ pdwidth*psstruct.npratio;
    } else {
        ghx1 = psstruct.h-psstruct.d/2.+psstruct.vert_offset-pdwidth;
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset+pdwidth*psstruct.npratio;
        ghy1=psstruct.hori_offset-pdwidth*psstruct.npratio;
        ghy2=psstruct.hori_offset+ pdwidth;
    }

    // hx: 0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc; ghx1, ghx2
    // hy: -psstruct.w/2.0,  psstruct.w/2.0 ; ghy1, ghy2,

    if ((ghx1 <= 0) && (ghx2 >= psstruct.h)){
        *w_eff = psstruct.h;
        if ((ghy1 <= -psstruct.w/2.0) && (ghy2 >= psstruct.w/2.0)){
            hori_layers=3;
            vert_layers=1;
            wrappedpn_hx = {0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
            wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0, 1.0, 1.0 \
            };
        } else if ((ghy1 <= -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
            hori_layers=3;
            vert_layers=2;
            wrappedpn_hx = {0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_hy = {-psstruct.w/2.0,ghy2,psstruct.w/2.0};
            wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,        1.0 \
            };
        } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 >= psstruct.w/2.0)){
            hori_layers=3;
            vert_layers=2;
            wrappedpn_hx = {0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_hy = {-psstruct.w/2.0,ghy1,psstruct.w/2.0};
            wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,        1.0 \
            };
        } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
            hori_layers=3;
            vert_layers=3;
            wrappedpn_hx = {0, psstruct.h-psstruct.d,psstruct.h,psstruct.h+psstruct.hc};
            wrappedpn_hy = {-psstruct.w/2.0,ghy1, ghy2,psstruct.w/2.0};
            wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc,  psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0,         1.0 \
            };
        }

    } else if (ghx2 >= psstruct.h) {
        *w_eff = psstruct.h-ghx1;
        hori_layers=4;
        if (ghx1 > psstruct.h-psstruct.d){
            wrappedpn_hx = {0, psstruct.h-psstruct.d, ghx1, psstruct.h,psstruct.h+psstruct.hc};
            if ((ghy1 <= -psstruct.w/2.0) && (ghy2 >= psstruct.w/2.0)){
                vert_layers=1;
                wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 <= -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy2,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.na, psstruct.nf , psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.nf , psstruct.nc, \
                    psstruct.nc, psstruct.na, psstruct.na , psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc , psstruct.nc, \
                    1.0,         1.0,         1.0,        1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 >=psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na , psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na , psstruct.nc, \
                    psstruct.nc, psstruct.na, psstruct.na , psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc , psstruct.nc, \
                    1.0,         1.0,         1.0,        1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=3;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1,ghy2,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0,         1.0 \
                };
            }

        } else {
            wrappedpn_hx = {0, ghx1, psstruct.h-psstruct.d, psstruct.h,psstruct.h+psstruct.hc};
            if ((ghy1 <= -psstruct.w/2.0) && (ghy2 >= psstruct.w/2.0)){
                vert_layers=1;
                wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.nf, \
                    psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 <= -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy2,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nf, psstruct.na, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 >=psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nf, psstruct.na, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=3;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1, ghy2,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0,         1.0 \
                };

            }
        }
    } else if (ghx1 <= 0) {
        *w_eff = ghx2;
        hori_layers=4;
        wrappedpn_hx = {0, psstruct.h-psstruct.d, ghx2, psstruct.h,psstruct.h+psstruct.hc};

        if ((ghy1 <= -psstruct.w/2.0) && (ghy2 >= psstruct.w/2.0)){
            vert_layers=1;
            wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0 \
            };
        } else if ((ghy1 <= -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
            vert_layers=2;
            wrappedpn_hy = {-psstruct.w/2.0,ghy2, psstruct.w/2.0};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns , psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.na , psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.na , psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.na , psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc , psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0,         1.0 \
            };
        } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 >=psstruct.w/2.0)){
            vert_layers=2;
            wrappedpn_hy = {-psstruct.w/2.0,ghy2, psstruct.w/2.0};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns , psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf , psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.nf , psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nf , psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc , psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0,         1.0 \
            };
        } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
            vert_layers=3;      //seems to be reduced
            wrappedpn_hy = {-psstruct.w/2.0, ghy1, ghy2, psstruct.w/2.0};
            wrappedpn_nref = { \
                psstruct.ns, psstruct.ns , psstruct.ns, psstruct.ns, psstruct.ns, \
                psstruct.nf, psstruct.nf , psstruct.na, psstruct.na, psstruct.nf, \
                psstruct.nc, psstruct.nf , psstruct.na, psstruct.na, psstruct.nc, \
                psstruct.nc, psstruct.nf , psstruct.nf, psstruct.nf, psstruct.nc, \
                psstruct.nc, psstruct.nc , psstruct.nc, psstruct.nc, psstruct.nc, \
                1.0,         1.0,         1.0,          1.0,         1.0 \
            };
        }

    } else if ((ghx2 < psstruct.h) && (ghx1 > 0)) {
        *w_eff = ghx2-ghx1;
        hori_layers=5;
        if (ghx1 > psstruct.h-psstruct.d){
            wrappedpn_hx = {0, psstruct.h-psstruct.d, ghx1, ghx2, psstruct.h,psstruct.h+psstruct.hc};
            if ((ghy1 <= -psstruct.w/2.0) && (ghy2 >= psstruct.w/2.0)){
                vert_layers=1;
                wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 <= -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy2,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 >=psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=3;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1,ghy2,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nf, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0,         1.0 \
                };
            }
        } else{
            wrappedpn_hx = {0, ghx1, psstruct.h-psstruct.d,  ghx2, psstruct.h,psstruct.h+psstruct.hc};
            if ((ghy1 <= -psstruct.w/2.0) && (ghy2 >= psstruct.w/2.0)){
                vert_layers=1;
                wrappedpn_hy = {-psstruct.w/2.0,psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.nf, \
                    psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 <= -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy2, psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nf, psstruct.na, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 >=psstruct.w/2.0)){
                vert_layers=2;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1, psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0 \
                };
            } else if ((ghy1 > -psstruct.w/2.0) && (ghy2 < psstruct.w/2.0)){
                vert_layers=3;
                wrappedpn_hy = {-psstruct.w/2.0,ghy1, ghy2, psstruct.w/2.0};
                wrappedpn_nref = { \
                    psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, psstruct.ns, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.nf, psstruct.nf, \
                    psstruct.nf, psstruct.nf, psstruct.na, psstruct.na, psstruct.nf, \
                    psstruct.nc, psstruct.nf, psstruct.na, psstruct.na, psstruct.nc, \
                    psstruct.nc, psstruct.nf, psstruct.nf, psstruct.nf, psstruct.nc, \
                    psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, psstruct.nc, \
                    1.0,         1.0,         1.0,         1.0,         1.0 \
                };
            }
        }
    }
    }

    //load the parameters
    WgCrs g(hori_layers, vert_layers);
    g.lambda = wavelength;
    for (char ii=0; ii<=hori_layers;ii=ii+1){
        g.hx(ii)=wrappedpn_hx[ii];
        // printf("%d: %f \n", ii, wrappedpn_hx[ii]);
    }
    for (char ii=0; ii<=vert_layers;ii=ii+1){
        g.hy(ii)=wrappedpn_hy[ii];
    }

    for (char ii=0; ii<hori_layers+2;ii=ii+1){
        for (char jj=0; jj<vert_layers+2;jj=jj+1){
            // cout << ii << "," << jj << ":" << wrappedpn_nref[ii*(vert_layers+2)+jj] << endl;
            g.n(ii,jj)=wrappedpn_nref[ii*(vert_layers+2)+jj];

            // printf("%d, %d: %f \n", ii, jj, wrappedpn_nref[ii*(vert_layers+2)+jj]);
        }
    }
    return g;
}


WgCrs vertwgdef(double wavelength, double pdwidth, double* w_eff)
{
    double ghx2,ghx3;
    if (pdwidth < 1E-6){
        *w_eff = 0;

        WgCrs g(3, 1);
	    g.lambda = wavelength;

        g.hx(0) = 0.0;
	    g.hx(1) = psstruct.h-psstruct.d;
	    g.hx(2) = psstruct.h;
	    g.hx(3) = psstruct.h+psstruct.hc;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nf;
        g.n(1,2) = psstruct.nf;

	    g.n(2,0) = psstruct.nc;
	    g.n(2,1) = psstruct.nf;
        g.n(2,2) = psstruct.nc;

	    g.n(3,0) = psstruct.nc;
	    g.n(3,1) = psstruct.nc;
	    g.n(3,2) = psstruct.nc;

	    g.n(4,0) = 1.0;
	    g.n(4,1) = 1.0;
	    g.n(4,2) = 1.0;
        return g;


    }

    assert(pdwidth>0);
    assert(-psstruct.d/2. <= psstruct.vert_offset);
    assert(psstruct.d/2. >= psstruct.vert_offset);

    if (psstruct.isupp){
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset-pdwidth*psstruct.npratio;
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset+pdwidth;
    } else {
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset-pdwidth;
        ghx2 = psstruct.h-psstruct.d/2.+psstruct.vert_offset+pdwidth*psstruct.npratio;
    }

    if ((ghx2 <= 0) && (ghx2 >= psstruct.h)){
        *w_eff = psstruct.h;

        WgCrs g(3, 1);

        g.lambda = wavelength;

        g.hx(0) = 0.0;
        g.hx(1) = psstruct.h-psstruct.d;
        g.hx(2) = psstruct.h;
	    g.hx(3) = psstruct.h+psstruct.hc;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.na;
        g.n(1,2) = psstruct.nf;

	    g.n(2,0) = psstruct.nc;
        g.n(2,1) = psstruct.na;
        g.n(2,2) = psstruct.nc;

        g.n(3,0) = psstruct.nc;
	    g.n(3,1) = psstruct.nc;
	    g.n(3,2) = psstruct.nc;

	    g.n(4,0) = 1.0;
	    g.n(4,1) = 1.0;
	    g.n(4,2) = 1.0;
        return g;
    }
    else if (ghx2 >= psstruct.h)
    {
        *w_eff = psstruct.h-ghx2;

        WgCrs g(4, 1);
        if (ghx2 > psstruct.h-psstruct.d){
            g.hx(1) = psstruct.h-psstruct.d;
            g.hx(2) = ghx2;

            g.n(2,0) = psstruct.nc;
            g.n(2,1) = psstruct.nf;
            g.n(2,2) = psstruct.nc;
        } else {
            g.hx(1) = ghx2;
            g.hx(2) = psstruct.h-psstruct.d;

            g.n(2,0) = psstruct.nf;
            g.n(2,1) = psstruct.na;
            g.n(2,2) = psstruct.nf;
        }

        g.hx(3) = psstruct.h;
	    g.hx(4) = psstruct.h+psstruct.hc;

        //common part
        g.lambda = wavelength;

        g.hx(0) = 0.0;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nf;
        g.n(1,2) = psstruct.nf;

	    g.n(3,0) = psstruct.nc;
        g.n(3,1) = psstruct.na;
        g.n(3,2) = psstruct.nc;

        g.n(4,0) = psstruct.nc;
	    g.n(4,1) = psstruct.nc;
	    g.n(4,2) = psstruct.nc;

	    g.n(5,0) = 1.0;
	    g.n(5,1) = 1.0;
	    g.n(5,2) = 1.0;

        return g;
    }
    else if (ghx2 <= 0)
    {
        *w_eff = ghx2;
        WgCrs g(4, 1);

        g.n(2,0) = psstruct.nf;
        g.n(2,1) = psstruct.na;
        g.n(2,2) = psstruct.nf;

        //common part
        g.lambda = wavelength;

        g.hx(0) = 0.0;
        g.hx(1) = psstruct.h-psstruct.d;
        g.hx(2) = ghx2;
        g.hx(3) = psstruct.h;
	    g.hx(4) = psstruct.h+psstruct.hc;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.na;
        g.n(1,2) = psstruct.nf;

	    g.n(2,0) = psstruct.nc;
        g.n(2,1) = psstruct.na;
        g.n(2,2) = psstruct.nc;

        g.n(3,0) = psstruct.nc;
        g.n(3,1) = psstruct.nf;
        g.n(3,2) = psstruct.nc;

        g.n(4,0) = psstruct.nc;
	    g.n(4,1) = psstruct.nc;
	    g.n(4,2) = psstruct.nc;

	    g.n(5,0) = 1.0;
	    g.n(5,1) = 1.0;
	    g.n(5,2) = 1.0;

        return g;
    }
    else if ((ghx2 < psstruct.h) && (ghx2 > 0))
    {
        *w_eff = ghx2-ghx2;
        WgCrs g(5, 1);
        if (ghx2 > psstruct.h-psstruct.d){
	        g.hx(1) = psstruct.h-psstruct.d;
            g.hx(2) = ghx2;

            g.n(2,0) = psstruct.nc;
            g.n(2,1) = psstruct.nf;
            g.n(2,2) = psstruct.nc;
        } else{
            g.hx(1) = ghx2;
            g.hx(2) = psstruct.h-psstruct.d;

            g.n(2,0) = psstruct.nf;
            g.n(2,1) = psstruct.na;
            g.n(2,2) = psstruct.nf;
        }

        g.hx(3) = ghx2;
	    g.hx(4) = psstruct.h;
	    g.hx(5) = psstruct.h+psstruct.hc;

        g.n(4,0) = psstruct.nc;
	    g.n(4,1) = psstruct.nf;
	    g.n(4,2) = psstruct.nc;

        g.n(5,0) = psstruct.nc;
	    g.n(5,1) = psstruct.nc;
	    g.n(5,2) = psstruct.nc;

	    g.n(6,0) = 1.0;
	    g.n(6,1) = 1.0;
	    g.n(6,2) = 1.0;

        //common part
        g.lambda = wavelength;

        g.hx(0) = 0.0;

	    g.hy(0) = -psstruct.w/2.0;
        g.hy(1) =  psstruct.w/2.0;

	    g.n(0,0) = psstruct.ns;
	    g.n(0,1) = psstruct.ns;
	    g.n(0,2) = psstruct.ns;

	    g.n(1,0) = psstruct.nf;
	    g.n(1,1) = psstruct.nf;
        g.n(1,2) = psstruct.nf;

	    g.n(3,0) = psstruct.nc;
        g.n(3,1) = psstruct.na;
        g.n(3,2) = psstruct.nc;
        return g;
    }
}

struct PthData{
    double pdwidth_head;            // virtuex length
    int len;           // virtuex len
    int head;           // virtuex head position
};

PthData*  pthdata_p;

void *Thread_EIM(void* rank){
    long my_rank =  (long) rank;
    int ii,jj;
    EIMode m;
    EIModeArray ma;
    WgCrs wg;

    double lambda;
    double pdwidth;

    lambda=psstruct.lambda_min;
    pdwidth=pthdata_p[my_rank].pdwidth_head;

    for(ii=pthdata_p[my_rank].head; ii<pthdata_p[my_rank].head+pthdata_p[my_rank].len; ii=ii+1){
        for(jj=0; jj<psstruct.lam_sweepnum; jj=jj+1){
            wg = funwgdef(lambda,pdwidth,&(w_eff[ii]));
            // containers for modes and mode arrays
            // invoke the VEIMS mode solver, found modes -> ma
            veims(wg, Pol, ma);
            lambda=lambda+lamstep;
            neff[ii*psstruct.lam_sweepnum+jj]=ma(0).neff;
        }
        lambda=psstruct.lambda_min;
        pdwidth=pdwidth+pdwidthstep;
    }
}

/* VEIMS mode analysis, mode profile plots */
int main(int argc, char **argv)
{
    // int nthreads, tid;
    /* Fork a team of threads giving them their own copies of variables */
    long        thread;
    pthread_t*  thread_handles;
    int         p_deg=4;

    utils::parse_args(argc,argv);
    // cout<<utils::filename<<endl;
    cout<<utils::wavelength<<endl;
    utils::read_file(utils::filename);

    // ====== init ==========================================
	// waveguide definition, refractive index plot
    if (psstruct.lam_sweepnum==1)
        lamstep = 0;
    else
        lamstep = (psstruct.lambda_max - psstruct.lambda_min)/(psstruct.lam_sweepnum-1);

    if (psstruct.pdwidth_sweepnum==1)
        pdwidthstep = 0;
    else
        pdwidthstep = (psstruct.pdwidth_max - psstruct.pdwidth_min)/(psstruct.pdwidth_sweepnum-1);

    cout << lamstep <<endl;

    neff= (double *) malloc(sizeof(double) * psstruct.lam_sweepnum * psstruct.pdwidth_sweepnum);
    w_eff= (double *) malloc(sizeof(double) * psstruct.pdwidth_sweepnum);

    if (psstruct.iswrapped){
        funwgdef = &wrappedwgdef;
    }
    else {
        if (psstruct.ishoriz)
            funwgdef = &horzwgdef;
        else
            funwgdef = &vertwgdef;
    }


    thread_handles = (pthread_t*) malloc(p_deg*sizeof(pthread_t));
    pthdata_p = (PthData*) malloc (p_deg*sizeof(PthData));

    int loc_pdnum= psstruct.pdwidth_sweepnum / p_deg;
    int rem= psstruct.pdwidth_sweepnum- p_deg * loc_pdnum;
    for (int ii=0; ii<p_deg; ii++){
        if (ii<rem){
            pthdata_p[ii].len = loc_pdnum+1;
            pthdata_p[ii].head= ii*(loc_pdnum+1);
            pthdata_p[ii].pdwidth_head = ii*(loc_pdnum+1)*pdwidthstep+psstruct.pdwidth_min;
        } else {
            pthdata_p[ii].len = loc_pdnum;
            pthdata_p[ii].head= rem + ii*loc_pdnum;
            pthdata_p[ii].pdwidth_head = (rem + ii*loc_pdnum)*pdwidthstep+psstruct.pdwidth_min;
        }
    }
    pthread_mutex_init(&mutex,NULL);
    // ====== end of init ==========================================
    // int ii,jj;
    //time counter
    timeval start_wall_time_t, end_wall_time_t;
    float ms_wall;
    //start timer
    gettimeofday(&start_wall_time_t, NULL);

    // ====== main loop ==========================================
    /* pthread_mutex_init(&mutex,NULL); */
    // pthread_cond_init(&cond_var,NULL);
    // pthread_barrier_init(&barrier,NULL,p);

    //=== create thread ====
    for (thread = 0; thread < p_deg ; thread++)
        pthread_create(&thread_handles[thread], NULL,
            Thread_EIM, (void*)thread);

    //=== join thread ====
    for (thread = 0; thread < p_deg ; thread++)
        pthread_join(thread_handles[thread], NULL);

    //=== destroy ====
    /* pthread_cond_destroy(&cond_var); */
    // pthread_barrier_destroy(&barrier);
    /* pthread_mutex_destroy(&mutex); */

    //=== release memory ====
    // free(visit);
    // free(pthdata_p);
    // free(thread_handles);

    //=== serials====
    /* for(ii=0; ii<psstruct.pdwidth_sweepnum; ii=ii+1){ */
        // for(jj=0; jj<psstruct.lam_sweepnum; jj=jj+1){
            // // cout << lambda << "," << pdwidth << endl;
            // wg = funwgdef(lambda,pdwidth,&(w_eff[ii]));

            // // containers for modes and mode arrays
            // // invoke the VEIMS mode solver, found modes -> ma
            // veims(wg, Pol, ma);

            // neff[ii*psstruct.lam_sweepnum+jj]=ma(0).neff;
            // lambda=lambda+lamstep;
        // }
        // lambda=psstruct.lambda_min;
        // pdwidth=pdwidth+pdwidthstep;
    /* } */

    //end timer
    gettimeofday(&end_wall_time_t, NULL);
    ms_wall = ((end_wall_time_t.tv_sec - start_wall_time_t.tv_sec) * 1000 * 1000
            + end_wall_time_t.tv_usec - start_wall_time_t.tv_usec) / 1000.0;
    std::cerr << "Time(ms): " << ms_wall << endl;

    utils::write_file(neff,w_eff);

    free(neff);
    free(w_eff);
    free(thread_handles);
	return 0;
}

