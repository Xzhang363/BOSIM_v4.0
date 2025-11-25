#ifndef CMT_H
#define CMT_H

/*
 * METRIC --- Mode expansion modeling in integrated optics / photonics
 * http://metric.computational-photonics.eu/ 
 */

/*
 * cmt.h
 * Procedures related to the variants of coupled mode theory 
 */

/* ------------------------------------------------------------------------ */

/*
 * hybrid CMT:
 * analytical modal basis fields, 
 * combined with FEM-discretized amplitude functions
 */

/* types of CMT basis elements: guided mode, traveling horizontally or 
vertically, forward/backward or upward/downward, localized sources, 
Gaussian beams, and rectangular resonances */
enum HcmtBft {MHF, MHB, MVU, MVD, SRC, GBM, RES};
/* -> characters */
void hcmtbftchr(HcmtBft t, char& c0, char& c1, char &c2);

/* field component identifiers, for use by the HCMT solver */
enum FKcp {fcEy, fcHx, fcHz, dzEy, dxEy, dzHxmdxHz,
           fcHy, fcEx, fcEz, dzHy, dxHy, dzExmdxEz};
Fcomp fkcp2fcomp(FKcp  cp);
FKcp  fcomp2fkcp(Fcomp cp);

/* for evaluation of Hcmt integrals & mode overlaps:
   parts of guided mode profiles will be neglected where the field strength 
   is below MCROP times the mode field profile maximum */
extern double MCROP;

/* ------------------------------------------------------------------------ */ 

/* segments of the x-z-plane, for piecewise integration <-> FEM matrices */
#define MaxNumIsegs 100
enum IsegBt {CST, CRV, STL}; // different types of boundaries
class Isegment
{
public:
	// the integration interval along the z-axis
	double za; 
	double zb;
	// lower boundary: type & parametrization
	int lbt;
	double lbcx;
	double lbcz;
	double lbr;
	double lbsg;
	// uper boundary: type & parametrization
	int ubt;
	double ubcx;
	double ubcz;
	double ubr;
	double ubsg;
	// temporary data
	double sa, sb, x0, z0, alpha, cal, sal;
	double cwx0, cwx1, cwz0, cwz1;
	
	// part of the initialization
	void set_za_zb_al(Interval cwx, Interval cwz);

	// the lower and upper boundary
	double lbxpos(double z) const;
	double ubxpos(double z) const;
		
	// for purposes of inspection:
	// save segment information to a file
	void write(FILE *dat);
	// MATLAB plot commands for the segment outline 
	void plot(FILE *dat, char *s);
};

/* ------------------------------------------------------------------------ */ 

/* basis element for the hybrid CMT, one of the interacting fields */
class HcmtElement 
{
public:
	// initialization, generic
	HcmtElement();

	// initialization, guided modes
	// t: MHF or MHB for modes that travel forward / backward along z 
	//    MVU or MVD for modes that travel upward / downward along x 
	// m: the mode object
	// FEM discretization of the amplitude as a function of 
	// the x- or z-coordinate in [s_0, s_n], stepsize d_s, regular
	HcmtElement(HcmtBft t, Mode m, double s_0, double s_n, double d_s);

	// initialization, guided modes
	// t: MHF or MHB for modes that travel forward / backward along z 
	//    MVU or MVD for modes that travel upward / downward along x 
	// m: the mode object
	// FEM discretization of the amplitude as a function of 
	// the x- or z-coordinate in [s_0, s_n], irregular,
	// elements of maximum length d_s_disc symmetrically positioned at each 
	// respective interface in str, in-between a regular discretization
	// with maximum stepsize d_s_hom 
	HcmtElement(HcmtBft t, Mode m, Circuit str, 
	            double s_0, double s_n, double d_s_hom, double d_s_disc);
	HcmtElement(HcmtBft t, Mode m, SegWgStruct str, 
	            double s_0, double s_n, double d_s_hom, double d_s_disc);

	// initialization, localized source of polarization p, wavelength wl,  
	// outgoing Hankel functions H_2 of order o, localized at x_0, z_0,
	// embedded in a medium with refractive index n,
	// t: SRC,
	// FEM discretization of the amplitude as a function of 
	// the radial coordinate in [s_0, s_n], stepsize d_s, regular
	HcmtElement(HcmtBft t, Polarization p, double wl,
	            int o, double x_0, double z_0, double n,
	            double s_0, double s_n, double d_s);

	// initialization, Gaussian beam with polarization p, wavelength wl, 
	// width w at the waist, beam waist localized at x_0, z_0, a beam that 
	// propagates at an angle a with respect to the pos. z-axis in a 
	// medium with refractive index n,
	// t: GBM,
	// FEM discretization of the amplitude as a function of 
	// the coordinate along the beam axis in [s_0, s_n], stepsize d_s, reg.
	HcmtElement(HcmtBft t, Polarization p, double wl,
	            double w, double x_0, double z_0, double a, double n,
	            double s_0, double s_n, double d_s);

	// initialization, bimodal resonance of a dieletric square, 
	// established by the cores of modes m1, m2, 
	// center location at x_0, z_0, 
	// a single resonance amplitude is introduced
	HcmtElement(HcmtBft t, Mode m1, Mode m2, double x_0, double z_0);

	// Polarization
	Polarization pol;
	// vacuum wavenumber
	double k0;
	// 1/(omega*mu0)
	double invommu0;
	// 1/(omega*epsilon0)
	double invomep0;

	// type of the CMT basis element
	HcmtBft type;

	// the amplitude function:
	Complex amp(double s) const;
	// begin- and end-levels
	Complex ain;
	Complex aout;

	// amplitude function -> .xyf data file 
   	//    foa: MOD, SQR, REP, IMP
   	//    disp: output window on the element coordinate axis
   	//    np: number of output points
   	//    ext0, ext1: filename id characters 
	void amp2file(Afo foa, Interval disp, int np, 
	              char ext0, char ext1) const;
	// as before, with default parameters, absolute value only 
	void amp2file(char ext0, char ext1) const;
	// as before, with default parameters, REP, IMP, MOD
	void amp2files(char ext0, char ext1) const;

	// FEM discretization parameters
	double s0;
	double sN;
	double ds_hom;
	double ds_disc;

	// field values
	Complex field(Fcomp cp, double x, double z) const;

	// .. for use in the HCMT solver
	Complex el_field(FKcp cp, int k, double x, double z) const;
	Cvector el_field(int k, double x, double z) const;

	// the coefficients of the FEM expansion, set by the HCMT solver
	Cvector u;

	// FEM representation of the amplitude function
	Dvector sbeg;	
	Dvector scen;	
	Dvector send;	
	Dvector sdsL;	
	Dvector sdsR;	
	Ivector given;
	int Ns;
	void initFEMreg();
	void initFEMstr(Dvector p);
	double elf(int k, double s) const;	
	double d_elf(int k, double s) const;	
	Isegment **seg;
	Ivector nseg;
	int fillintsegs(int k, Isegment *lseg, Interval cwx, Interval cwz);

	// prepare for the HCMT solver
	void prepare(Interval cwx, Interval cwz);
	// polish, upon completed solver procedure
	void polish();

	// element information -> stderr
	void info() const;

	// index of the reciprocal element, 
	// waves traveling along the same channel in the reverse direction
	int recEli;
	
	/* ---------------------------------------------------------- */

	// element specifications, only partially relevant for specific types
	Mode  mode;
	Mode rmode;
private:
	Interval mext;
	Propdir dir;
	double d_beta;
	int ord;
	double ordd;
	int orda;
	double x0;
	double z0;
	double baB;
	double width;
	double alpha, sal, cal;
	double nb;
	double kn;
	double kqnq;
};

/* ------------------------------------------------------------------------ */ 

/* container for the full hybrid CMT model, including the solver procedure */

class HcmtField
{
public:
	// the structure in question
	SegWgStruct str;

	// polarization: TE, TM
	Polarization pol;

	// vacuum wavelength and derived quantities
	double lambda;
	double k0;
	double invommu0;
	double invomep0;

	// the computational window, 
	Interval cwx;
	Interval cwz;
	// for the evaluation of the FEM integrals: 
        // number of integr. steps per wavelength (10pt Gaussian quadrature)
	int nispwl;
	
	// number of interacting fields
	int nel;

	// initialize; 
	HcmtField(SegWgStruct s, Polarization p, double wl, 
	          Interval Cwx, Interval Cwz, int Nispwl);
	// destroy
	~HcmtField();
	// copy constructor
	HcmtField(const HcmtField& hc);
	// assignment
	HcmtField& operator=(const HcmtField& hc);

	// free allocated memory
	void clear();

	// subscripting
	inline HcmtElement& operator() (int k) { return evec[k]; }
	inline HcmtElement operator() (int k) const { return evec[k]; }

	// add a constituting field; 
	// return value: the access index of fe in (*this)
	int addcf(HcmtElement fe);

	// add two reciprocal constituting fields, guided modes
	// t: MHF or MHB for modes that travel forward / backward along z 
	//    MVU or MVD for modes that travel upward / downward along x 
	// m: the mode object
	// FEM discretization of the amplitude as a function of 
	// the x- or z-coordinate in [s_0, s_n], stepsize d_s, regular
	// mif, mib (output): element indices of the of the forward/upwards 
	//                    and backward/downwards traveling waves
	void addchannel(HcmtBft t, Mode m, double s_0, double s_n, double d_s,
	                int& mif, int& mib);

	// HCMT FEM approach: integration over products of elements 
	// integral kernel 
	Cvector fkernel(int l, int m, double x, double z) const;
	// integrate over x, one continuous piece 
	Cvector fpintegx(int l, int m, double xa, double xb, double z) const;
	// integrate over x, piecewise over parts of the structure 
	Cvector fintegx(int l, int m, double xa, double xb, double z) const;
	// integrate over z, one continuous piece 
	Cvector fpinteg(int l, int m, 
	                const Isegment& lseg, const Isegment& mseg, 
	                double za, double zb) const;
	// integrate over z, piecewise over parts of the structure 
	Cvector finteg(int l, int m, 
	               const Isegment& lseg, const Isegment& mseg) const;

	// HCMT system, quadratic boundary terms 
	Cvector btbeval(int l, int m) const;
	// HCMT system, linear boundary terms, inhomogeneities 
	Complex btreval(int l) const;

	// the HCMT solver, complex conjugated fields, Galerkin procedure
	void solve();

	// the HCMT solver, non complex conjugated fields, 
	//                  variational scheme incl. boundary terms;
	//              !!! bidirectional versions of all fields required, 
	//              <-> addchannel, field references  
	void varsolve();

	// the resulting field 
	Complex field(Fcomp cp, double x, double z) const;
	// values on a rectangular mesh
	Cmatrix field(Fcomp cp, Interval wx, int npx, 
	                        Interval wz, int npz) const;

	// overlaps between the HCMT field and ...
	// ... mode m, traveling in direction d along the z-axis, at position z
	Complex overlap_x(const Mode& m, Propdir d, double z) const;
	// ... mode m, traveling in direction d along the x-axis, at position x
	Complex overlap_z(const Mode& m, Propdir d, double x) const;
	// coarse approximation for fields with pronounced discontinuities;
	// the routines assume continuous fields with continuous derivatives

	// ----------------------------------------------------------- 
	// preparation of physical field plots:
        // selection of the global phase / snapshot time 0 within one period

        // multiply the entire field by a phase factor exp(i phi),
        // the internal representation is modified accordingly
        void adjustphase(double phi);

        // adjust the global phase, such that a plot(cp, ORG) of the physical
        // basic field component (cp = EY for TE, cp = HY for TM) exhibits the
        // maximum field at position (x, z)
        void adjustphase(double x, double z);

	// adjust the global phase, such that a plot(cp, ORG) of the physical
	// basic field component (cp = EY for TE, cp = HY for TM) exhibits an
	// overall field maximum (-> time snapshot of an extremal state
	// in case of a configuration with partially standing waves)
	// ... determine the maximum on a regular mesh of numx * mumz points
	//     on the window given by xbeg, xend, zbeg, zend 
	void adjustphase(double xbeg, double xend, double zbeg, double zend,
	                 int numx, int numz);

	// ----------------------------------------------------------- 
	// visualization: output to MATLAB .m files  
	// evaluation of the mode interference pattern in the display window 
	// xbeg <= x <= xend, zbeg <= z <=zend 
	// npx, npz: number of points in output mesh
	// ext0, ext1: filename id characters for the .m file

	// image plot corresponding to field component cp
	// cp: EX, EY, EZ, HX, HY, HZ, SX, SY, SZ 
	// foa: MOD, SQR, REP, IMP
	void plot(Fcomp cp, Afo foa,
                  double xbeg, double xend, double zbeg, double zend, 
	          int npx, int npz, char ext0, char ext1) const;

	// export full field data ("everything") into a viewer MATLAB file
        void viewer(double xbeg, double xend, double zbeg, double zend,
                    int npx, int npz, char ext0, char ext1) const;

private:
	// the constituting fields
	HcmtElement *evec;
	// helper functions for overlap evaluations
	Complex ovlkernel_x(const Mode& m, Propdir d, double x, double z) const;
	Complex ovlkernel_z(const Mode& m, Propdir d, double x, double z) const;
	// for use by the HCMT solver:
	int NumU;
	Ivector U_bfi;
	Ivector U_eli;
	Cvector U_val;
	Ivector U_giv;
	Ivector U_r;
	int cckernel;
};

/* ------------------------------------------------------------------------   
   -                                                                      -
   ------------------------------------------------------------------------ */

/* 
 * conventional coupled mode theory, 
 * codirectional guided wave propagation along parallel waveguide cores
 */

/* setup coupling matrices (called by CMTsetup) */
void CMTmats(ModeArray& umode,     // modes to be coupled
             Waveguide cpwg,       // the entire coupler structure
             Dmatrix& cmtS,        // output: power coupling matrix
             Dmatrix& cmtBK);      // output: coupling coefficients

/* setup coupling matrices, calculate supermode propagation constants
   and normalized amplitude vectors */
void CMTsetup(ModeArray& umode,     // modes to be coupled
	      Waveguide cpwg,       // the entire coupler structure
	      Dmatrix& sigma,       // output: power coupling matrix
	      Dvector& smpc,        // output: supermode propagation constants
	      Dmatrix& smav);       // output: supermode amplitude vectors 

/* coupled mode transfer matrix */
Cmatrix CMTtrafm(double len,     // length of the coupling segment
                                 // as output from CMTsetup:     
                 Dmatrix& sigma, // power coupling matrix
	         Dvector& smpc,  // supermode propagation constants
	         Dmatrix& smav); // supermode amplitude vectors 

#endif // CMT_H
