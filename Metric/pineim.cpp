/*
 * METRIC-Application:
 * rib waveguide, VEIMS mode analysis
 */

// #include<stdio.h>
// #include<stdlib.h>
#include<math.h>
#include"metric.h"

#include <sstream>
#include <iostream>
#include <fstream>
#include <climits>

#include <getopt.h>
#include "pinprofiledef.h"

#include <string.h>
#include <cassert>
// Waveguide_S psstruct;

using std::string;
using std::cout;
using std::endl;
// using std::ofstream;
using namespace std;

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
            } else if(word1=="na_min") {
                psstruct.na_min=::atof(word2.c_str());
            } else if(word1=="na_max") {
                psstruct.na_max=::atof(word2.c_str());
            } else if(word1=="na_SweepNum") {
                psstruct.na_sweepnum=::atof(word2.c_str());
            }
        }
        inputf.close();
        return 0;
    }

    int write_file(double* neff) {
        std::ofstream outputf;
        outputf.open("output.txt");

        outputf.precision(15);

        outputf << psstruct.na_min << " " << psstruct.na_max << " " << psstruct.na_sweepnum << endl;
        outputf << psstruct.lambda_min << " " << psstruct.lambda_max << " " << psstruct.lam_sweepnum << endl;

        for(int ii=0; ii<psstruct.na_sweepnum; ii=ii+1){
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
WgCrs wgdef(double wavelength, double na)
{
    WgCrs g(3, 1);
	g.lambda = wavelength;

    g.hx(0) = 0.0;
	g.hx(1) = psstruct.h-psstruct.d;
	g.hx(2) = psstruct.h;
	g.hx(3) = psstruct.h+psstruct.hc;

	g.hy(0) = -psstruct.w/2.0;
	g.hy(1) = psstruct.w/2.0;

	g.n(0,0) = psstruct.ns;
	g.n(0,1) = psstruct.ns;
	g.n(0,2) = psstruct.ns;

	g.n(1,0) = psstruct.nf;
	g.n(1,1) = na;
    g.n(1,2) = psstruct.nf;

	g.n(2,0) = psstruct.ns;
	g.n(2,1) = na;
    g.n(2,2) = psstruct.ns;

	g.n(3,0) = psstruct.nc;
	g.n(3,1) = psstruct.nc;
	g.n(3,2) = psstruct.nc;

	g.n(4,0) = 1.0;
	g.n(4,1) = 1.0;
	g.n(4,2) = 1.0;
    return g;
}

/* VEIMS mode analysis, mode profile plots */
int main(int argc, char **argv)
{
    double lamstep=1000;
    double nastep=1000;
    double* neff;
    double lambda;
    double na;

    utils::parse_args(argc,argv);
    // cout<<utils::filename<<endl;
    cout<<utils::wavelength<<endl;
    utils::read_file(utils::filename);

	// waveguide definition, refractive index plot
    if (psstruct.lam_sweepnum==1)
        lamstep = 0;
    else
        lamstep = (psstruct.lambda_max - psstruct.lambda_min)/(psstruct.lam_sweepnum-1);

    if (psstruct.na_sweepnum==1)
        nastep = 0;
    else
        nastep = (psstruct.na_max - psstruct.na_min)/(psstruct.na_sweepnum-1);

    cout << lamstep <<endl;

    neff= (double *) malloc(sizeof(double) * psstruct.lam_sweepnum * psstruct.na_sweepnum);

    lambda=psstruct.lambda_min;
    na=psstruct.na_min;

    EIMode m;
    EIModeArray ma;

    WgCrs wg;

    for(int ii=0; ii<psstruct.na_sweepnum; ii=ii+1){
        for(int jj=0; jj<psstruct.lam_sweepnum; jj=jj+1){
            cout << lambda << "," << na << endl;
            wg = wgdef(lambda,na);
            // containers for modes and mode arrays
            // invoke the VEIMS mode solver, found modes -> ma
            veims(wg, Pol, ma);
            cout<<ma.num<<endl;
            if(ma.num>0)
                neff[ii*psstruct.lam_sweepnum+jj]=ma(0).neff;
            else
                neff[ii*psstruct.lam_sweepnum+jj]=0;
            fprintf(stderr, "Ok.\n");
            lambda=lambda+lamstep;
        }
        lambda=psstruct.lambda_min;
        na=na+nastep;
    }
    utils::write_file(neff);
    free(neff);
	return 0;
}
