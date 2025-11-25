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
#include "wgprofiledef.h"

// Waveguide_S wgstruct;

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
                wgstruct.ns=::atof(word2.c_str());
            } else if(word1=="nf") {
                wgstruct.nf=::atof(word2.c_str());
            } else if(word1=="na") {
                wgstruct.na=::atof(word2.c_str());
            } else if(word1=="nab") {
                wgstruct.nab=::atof(word2.c_str());
            } else if(word1=="nc") {
                wgstruct.nc=::atof(word2.c_str());
            } else if(word1=="nair") {
                wgstruct.nair=::atof(word2.c_str());
            } else if(word1=="w") {
                wgstruct.w=::atof(word2.c_str());

            } else if(word1=="h") {
                wgstruct.h=::atof(word2.c_str());

            } else if(word1=="d") {
                wgstruct.d=::atof(word2.c_str());
            } else if(word1=="hc") {
                wgstruct.hc=::atof(word2.c_str());
            } else if(word1=="lambda_min") {
                wgstruct.lambda_min=::atof(word2.c_str());

            } else if(word1=="lambda_max") {
                wgstruct.lambda_max=::atof(word2.c_str());
            } else if(word1=="lambda_SweepNum") {
                wgstruct.lambda_sweepnum=::atof(word2.c_str());
            }
        }

        inputf.close();

        return 0;
    }

    int write_file(double* neff, int len) {
        std::ofstream outputf;
        outputf.open("output.txt");

        outputf << wgstruct.lambda_min << " " << wgstruct.lambda_max << " " << wgstruct.lambda_sweepnum << endl;

        for (int jj=0; jj < len; jj++){
            outputf << neff[jj] << " ";
        }
        outputf.close();
        return 0;
    }
}//namespace utils

/* plots: display window */

/* waveguide definition */
WgCrs wgdef(double wavelength)
{
    if ( wgstruct.h==wgstruct.d ){
	    WgCrs g(2, 1);
        g.hx(0) = 0.0;
	    g.hx(1) = wgstruct.h;
	    g.hx(2) = wgstruct.h+wgstruct.hc;

	    g.hy(0) = -wgstruct.w/2.0;
	    g.hy(1) =  wgstruct.w/2.0;

	    g.n(0,0) = wgstruct.ns;
	    g.n(0,1) = wgstruct.ns;
	    g.n(0,2) = wgstruct.ns;

	    g.n(1,0) = wgstruct.nc;
	    g.n(1,1) = wgstruct.na;
	    g.n(1,2) = wgstruct.nc;

	    g.n(2,0) = wgstruct.nc;
	    g.n(2,1) = wgstruct.nc;
	    g.n(2,2) = wgstruct.nc;

        g.n(3,0) = wgstruct.nair;
	    g.n(3,1) = wgstruct.nair;
	    g.n(3,2) = wgstruct.nair;

	    g.lambda = wavelength;
        return g;
    }

	WgCrs g(3, 1);

	g.hx(0) = 0.0;
	g.hx(1) = wgstruct.h-wgstruct.d;
	g.hx(2) = wgstruct.h;
	g.hx(3) = wgstruct.h+wgstruct.hc;

	g.hy(0) = -wgstruct.w/2.0;
	g.hy(1) =  wgstruct.w/2.0;

	g.n(0,0) = wgstruct.ns;
	g.n(0,1) = wgstruct.ns;
	g.n(0,2) = wgstruct.ns;

	g.n(1,0) = wgstruct.nf;
	g.n(1,1) = wgstruct.nab;
	g.n(1,2) = wgstruct.nf;

	g.n(2,0) = wgstruct.nc;
	g.n(2,1) = wgstruct.na;
	g.n(2,2) = wgstruct.nc;

	g.n(3,0) = wgstruct.nc;
	g.n(3,1) = wgstruct.nc;
	g.n(3,2) = wgstruct.nc;

    g.n(4,0) = wgstruct.nair;
	g.n(4,1) = wgstruct.nair;
	g.n(4,2) = wgstruct.nair;

	// g.lambda = wgstruct.l;
	g.lambda = wavelength;

	return g;
}

/* VEIMS mode analysis, mode profile plots */
int main(int argc, char **argv)
{
    double step=1000;
    double lambda;

    utils::parse_args(argc,argv);
    // cout<<utils::filename<<endl;
    cout<<utils::wavelength<<endl;
    utils::read_file(utils::filename);

	// waveguide definition, refractive index plot
    step = (wgstruct.lambda_max - wgstruct.lambda_min)/(wgstruct.lambda_sweepnum-1);

    cout << step <<endl;

    // neff= (double *) malloc(sizeof(double) * wgstruct.lambda_sweepnum*16);

    lambda=wgstruct.lambda_min;

    std::ofstream outputf;
    outputf.open("output.txt");
    outputf.precision(15);
    outputf << wgstruct.lambda_min << " " << wgstruct.lambda_max << " " << wgstruct.lambda_sweepnum << endl;

    for(int jj=0; jj<wgstruct.lambda_sweepnum; jj=jj+1){
        cout << lambda <<endl;
        WgCrs wg = wgdef(lambda);
        // containers for modes and mode arrays
        EIMode m;
        EIModeArray ma;

        // invoke the VEIMS mode solver, found modes -> ma
        veims(wg, Pol, ma);

        for(int ii=0; ii < ma.num; ii++){
            if (ma(ii).leaky == 1)
                break;
            printf("%f ",ma(ii).neff);
            outputf << ma(ii).neff << " ";
        }
        outputf << endl;
        fprintf(stderr, "Ok.\n");

        lambda=lambda+step;
        printf("\n");
    }

    outputf.close();

    // utils::write_file(neff, wgstruct.lambda_sweepnum);
    // free(neff);
	return 0;
}

