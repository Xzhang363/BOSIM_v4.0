/*
 * METRIC --- Mode expansion modeling in integrated optics / photonics
 * http://metric.computational-photonics.eu/ 
 */

/*
 * gengwed.cpp
 * Electrodynamic constants, basic relations, general definitions
 * concerning 2D optical wave propagation and eigenmode analysis
 */

#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#include"inout.h"
#include"complex.h"
#include"matrix.h"
#include"structure.h"
#include"gengwed.h"

/* ---------------------------------------------------------------------- */

/* passive cavities: translation between characterizing quantities */

/* Q factor, given the complex eigenfrequency */
double theQ(Complex omega) { return 0.5*omega.re/omega.im; };

/* cavity lifetime [fs], given the imag. part of the compl. freq. [rad/fs] */
double tauC(double alpha) { return 0.5/alpha; };

/* outgoing radiation, power vs. frequency, FWHM [rad/fs] */
double FWHM_omega(double alpha) { return 2.0*alpha; }

/* outgoing radiation, power vs. wavelength, FWHM [mum] */
double FWHM_lambda(Complex omega) { return val_lambda(omega.re)*2.0*omega.im/omega.re; }

/* ---------------------------------------------------------------------- */

/* Fcomp -> field character 'E', 'H', 'S' */
char fldchr(Fcomp cp)
{
	switch(cp)
	{
		case EX: case EY: case ER: case EZ: case EP: return 'E';
		case HX: case HY: case HR: case HZ: case HP: return 'H';
		case SX: case SY: case SR: case SZ: case SP: return 'S';
	}
	fprintf(stderr, "ERR: fldchr \n"); 
	return 'E';
}

/* Fcomp -> comp character 'x', 'y', 'z', 'r', 'p' */
char cpchr(Fcomp cp)
{
	switch(cp)
	{
		case EX: case HX: case SX: return 'x';
		case EY: case HY: case SY: return 'y';
		case ER: case HR: case SR: return 'r';
		case EZ: case HZ: case SZ: return 'z';
		case EP: case HP: case SP: return 'p';
	}
	fprintf(stderr, "ERR: cpchr \n"); 
	return 'y';
}

/* 'EHS''xyrzp' -> Fcomp */
Fcomp fcomp(char eh, char cp)
{
	switch(eh)
	{
		case 'E': 
			switch(cp)
			{
			case 'x': return EX;
			case 'y': return EY;
			case 'r': return ER;
			case 'z': return EZ;
			case 'p': return EP;
			}
		case 'H': 
			switch(cp)
			{
			case 'x': return HX;
			case 'y': return HY;
			case 'r': return HR;
			case 'z': return HZ;
			case 'p': return HP;
			}
		case 'S':
			switch(cp)
			{
			case 'x': return SX;
			case 'y': return SY;
			case 'r': return SR;
			case 'z': return SZ;
			case 'p': return SP;
			}
	}
	fprintf(stderr, "ERR: fcomp \n"); 
	return EY;
}

/* ---------------------------------------------------------------------- */

/* FSid ->  character 'E', 'H', 'W' */
char idchr(FSid id)
{
	switch(id)
	{
		case mE: case qE: return 'E';
		case mH: case qH: return 'H';
		case mW: return 'W';
	}
	fprintf(stderr, "ERR: idchr \n"); 
	return 'W';
}

/* FSid ->  character 'm', 'q' */
char mqchr(FSid id)
{
	switch(id)
	{
		case mE: case mH: case mW: return 'm';
		case qE: case qH:          return 'q';
	}
	fprintf(stderr, "ERR: idchr \n"); 
	return 'm';
}

/* ---------------------------------------------------------------------- */

/* Polarization -> 'e', 'm' */
char polchr(Polarization p)
{
	if(p == TM) return 'm';
	else return 'e';
}
/* Polarization -> 'E', 'M' */
char polCHR(Polarization p)
{
	if(p == TM) return 'M';
	else return 'E';
}

/* Polarization -> principal field component */
Fcomp principalcomp(Polarization p)
{
	if(p == TM) return HY;
	else return EY;
}

/* ---------------------------------------------------------------------- */

/* convert complex field values f to real numbers, 
   depending on the attribute foa */
double realize(Complex f, Afo foa)
{
 	switch(foa)
	{
	case MOD:
		return f.abs();
		break;
	case SQR:
		return f.sqabs();
		break;
	case REP: case ORG:
		return f.re;
		break;
	case IMP:
		return f.im;
		break;       
	}
	return 1.0;
}

Dvector realize(Cvector f, Afo foa)
{
 	switch(foa)
	{
	case MOD:
		return f.abs();
		break;
	case SQR:
		return f.sqabs();
		break;
	case REP: case ORG:
		return f.re();
		break;
	case IMP:
		return f.im();
		break;       
	}
	return f.abs();
}

Dmatrix realize(Cmatrix f, Afo foa)
{
 	switch(foa)
	{
	case MOD:
		return f.abs();
		break;
	case SQR:
		return f.sqabs();
		break;
	case REP: case ORG:
		return f.re();
		break;
	case IMP:
		return f.im();
		break;       
	}
	return f.abs();
}

/* Afo -> 'm', 'o', 's', 'r', 'i' */
char afochr(Afo foa)
{
	switch(foa)
        {
                case MOD: return 'm'; break;
                case ORG: return 'f'; break;
                case SQR: return 'q'; break;
                case REP: return 'r'; break;
                case IMP: return 'i'; break;
        }                          
	return '*';
}

/* Afo + Fcomp -> '|Hx|', 'Re Ey', 'Im Hz' */
int afocpdesc(Afo foa, Fcomp cp, char *desc)
{
	int i=0;
	switch(foa)
        {
                case MOD: case SQR: 
			desc[i++] = '|'; 
			break;
                case REP: 
			desc[i++] = 'R'; desc[i++] = 'e'; desc[i++] = ' '; 
			break;
                case IMP: 
			desc[i++] = 'I'; desc[i++] = 'm'; desc[i++] = ' '; 
			break;
                case ORG: 	
			break;
        }                          
	desc[i++] = fldchr(cp);
	desc[i++] = cpchr(cp);
	switch(foa)
        {
                case MOD: 
			desc[i++] = '|'; 
			break;
                case SQR: 
			desc[i++] = '|'; desc[i++] = '^'; desc[i++] = '2'; 
			break;
                case REP: case IMP: case ORG: 	
			break;
        }                          
	desc[i] = 0;
	return i;
}

/* FSid -> '|E|', '|E|^2', 'W', etc.; filled into desc */
int iddesc(FSid id, char *desc)
{
	int i=0;
	switch(id)
        {
                case mE: 
			desc[i++] = '|'; desc[i++] = 'E'; desc[i++] = '|'; 
			break;
                case mH: 
			desc[i++] = '|'; desc[i++] = 'H'; desc[i++] = '|'; 
			break;
                case qE: 
			desc[i++] = '|'; desc[i++] = 'E'; desc[i++] = '|'; 
			desc[i++] = '^'; desc[i++] = '2'; 
			break;
                case qH: 
			desc[i++] = '|'; desc[i++] = 'H'; desc[i++] = '|'; 
			desc[i++] = '^'; desc[i++] = '2'; 
			break;
                case mW: 
			desc[i++] = 'W';
			break;
        }                          
	desc[i] = 0;
	return i;
}

/* ---------------------------------------------------------------------- */

/* permittivity perturbations, planar waveguides, 1D cross sections */

/* initialize */
Perturbation::Perturbation()
{
	pr.x0 = pr.x1 = 0.0;
	e = Cmatrix(3, 3);
	e.init(CC0);
}

/* initialize */
Perturbation::Perturbation(Interval iv)
{
	pr = iv;
	e = Cmatrix(3, 3);
	e.init(CC0);
}

/* initialize */
Perturbation::Perturbation(Interval iv, double rxxv, double ryyv, double rzzv, 
			   double rxyv, double ixzv, double iyzv, double iabsv)
{
	pr = iv;
	e = Cmatrix(3, 3);
	e(0, 0) = Complex(rxxv, iabsv);
	e(0, 1) = Complex(rxyv, 0.0);
	e(0, 2) = Complex(0.0,  ixzv);
	e(1, 0) = Complex(rxyv, 0.0);
	e(1, 1) = Complex(ryyv, iabsv);
	e(1, 2) = Complex(0.0,  iyzv);
	e(2, 0) = Complex(0.0, -ixzv);
	e(2, 1) = Complex(0.0, -iyzv);
	e(2, 2) = Complex(rzzv, iabsv);
}

/* initialize */
Perturbation::Perturbation(Interval iv, 
	                   Complex p_xx, Complex p_xy, Complex p_xz,	
	                   Complex p_yx, Complex p_yy, Complex p_yz,	
	                   Complex p_zx, Complex p_zy, Complex p_zz)	
{
	pr = iv;
	e = Cmatrix(3, 3);
	e(0, 0) = p_xx;
	e(0, 1) = p_xy;
	e(0, 2) = p_xz;
	e(1, 0) = p_yx;
	e(1, 1) = p_yy;
	e(1, 2) = p_yz;
	e(2, 0) = p_zx;
	e(2, 1) = p_zy;
	e(2, 2) = p_zz;
}

/* output to file dat */
void Perturbation::write(FILE *dat)
{
	if(dat == stderr || dat == stdout)
	{
		fprintf(dat, " perturbed region: "); 
		pr.write(dat);
		fprintf(dat, " permittivity perturbation:\n"); 
		fprintf(dat, " %g+i%g   %g+i%g   %g+i%g\n",
		  e(0,0).re,e(0,0).im,e(0,1).re,e(0,1).im,e(0,2).re,e(0,2).im);
		fprintf(dat, " %g+i%g   %g+i%g   %g+i%g\n",
		  e(1,0).re,e(1,0).im,e(1,1).re,e(1,1).im,e(1,2).re,e(1,2).im);
		fprintf(dat, " %g+i%g   %g+i%g   %g+i%g\n",
		  e(2,0).re,e(2,0).im,e(2,1).re,e(2,1).im,e(2,2).re,e(2,2).im);
	}
	else
	{
		comment("perturbation:", dat);
		pr.write(dat);
		e.write(dat);
	}
	return;
}
		
/* input from file dat */
void Perturbation::read(FILE *dat)
{
	if(dat == stderr || dat == stdout) return;
	else
	{
		pr.read(dat);
		e.read(dat);
	}
	return;
}

/* ---------------------------------------------------------------------- */

/* special perturbations */

/* a change of the local refractive index:  
   r: the perturbed region on the waveguide cross section 
   n: uniform refractive index of the material in r
   deltan: the shift of the refractive index 
   The perturbation leads to an isotropic real first order permittivity shift 
   of 2*n*deltan */
Perturbation refindshift(double n, double deltan, Interval r)
{
	Perturbation p(r); 
	double deps;
	deps = 2.0*n*deltan;
	p.e.init(CC0);
	p.e(0, 0) = Complex(deps, 0.0);
	p.e(1, 1) = Complex(deps, 0.0);
	p.e(2, 2) = Complex(deps, 0.0);
	return p;
}

/* isotropic absorbtion: 
   r: the lossy region on the waveguide cross section 
   alpha: intensity attenuation [1/micrometer] of the material in r,
          the material damps the intensity of a plane wave according to
          exp(-alpha z), where z is the propagation distance
   n: refractive index of the material in r
   lambda: vacuum wavelength [micrometer]
   The attenuation leads to a complex refractive index n - i alpha lambda/4/pi,
   or a permittivity perturbation of - i n alpha lambda / (2 pi) */
Perturbation attenuation(double alpha, double n, double lambda, Interval r)
{
	Perturbation p(r); 
	double deps;
	deps = - n*alpha*lambda/2.0/PI;
	p.e.init(CC0);
	p.e(0, 0) = Complex(0.0, deps);
	p.e(1, 1) = Complex(0.0, deps);
	p.e(2, 2) = Complex(0.0, deps);
	return p;
}

/* magnetooptic permittivity contribution:
   r: the magnetooptic region on the waveguide cross section 
   sFrot: specific Faraday rotation of the material [degrees/cm] (!)
   theta, phi: orientation of the magnetization in spherical coordinates,
               vec(M) = M(sin(theta)cos(phi), sin(theta)sin(phi), cos(theta)) 
   n: refractive index of the material in r
   lambda: vacuum wavelength [micrometer] */
Perturbation magopt(double sFrot, double theta, double phi, 
                    double n, double lambda, Interval r)
{
	Perturbation p(r); 
	double xi, w;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	w = sin(theta)*cos(phi);
	p.e(1, 2) = Complex(0.0, w*xi);
	p.e(2, 1) = Complex(0.0,-w*xi);
	w = sin(theta)*sin(phi);
	p.e(0, 2) = Complex(0.0,-w*xi);
	p.e(2, 0) = Complex(0.0, w*xi);
	w = cos(theta);
	p.e(0, 1) = Complex(0.0, w*xi);
	p.e(1, 0) = Complex(0.0,-w*xi);
	return p;
} 
/* as above, for polar orientation of the magnetization, vec(M) || x-axis, */
Perturbation magopt_polar(double sFrot, double n, double lambda, Interval r)
{
	Perturbation p(r); 
	double xi;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	p.e(1, 2) = Complex(0.0, xi);
	p.e(2, 1) = Complex(0.0,-xi);
	return p;
}
/* for equatorial orientation of the magnetization, vec(M) || y-axis, */
Perturbation magopt_equat(double sFrot, double n, double lambda, Interval r)
{
	Perturbation p(r); 
	double xi;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	p.e(0, 2) = Complex(0.0,-xi);
	p.e(2, 0) = Complex(0.0, xi);
	return p;
}
/* and for longitudinal orientation of the magnetization, vec(M) || z-axis */
Perturbation magopt_long(double sFrot, double n, double lambda, Interval r)
{
	Perturbation p(r); 
	double xi;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	p.e(0, 1) = Complex(0.0, xi);
	p.e(1, 0) = Complex(0.0,-xi);
	return p;
}

/* ---------------------------------------------------------------------- */

/* permittivity perturbations, channel waveguides, 2D cross sections */

/* initialize */
ChWgPert::ChWgPert()
{
	r.x0 = r.y0 = r.x1 = r.y1 = 0.0;
	e = Cmatrix(3, 3);
	e.init(CC0);
}

/* initialize */
ChWgPert::ChWgPert(Rect rv)
{
	r = rv;
	e = Cmatrix(3, 3);
	e.init(CC0);
}

/* initialize */
ChWgPert::ChWgPert(Rect ri, double rxxv, double ryyv, double rzzv, 
	 		    double rxyv, double ixzv, double iyzv, double iabsv)
{
	r = ri;
	e = Cmatrix(3, 3);
	e(0, 0) = Complex(rxxv, iabsv);
	e(0, 1) = Complex(rxyv, 0.0);
	e(0, 2) = Complex(0.0,  ixzv);
	e(1, 0) = Complex(rxyv, 0.0);
	e(1, 1) = Complex(ryyv, iabsv);
	e(1, 2) = Complex(0.0,  iyzv);
	e(2, 0) = Complex(0.0, -ixzv);
	e(2, 1) = Complex(0.0, -iyzv);
	e(2, 2) = Complex(rzzv, iabsv);
}

/* initialize */
ChWgPert::ChWgPert(Rect ri, 
	           Complex p_xx, Complex p_xy, Complex p_xz,	
	           Complex p_yx, Complex p_yy, Complex p_yz,	
	           Complex p_zx, Complex p_zy, Complex p_zz)	
{
	r = ri;
	e = Cmatrix(3, 3);
	e(0, 0) = p_xx;
	e(0, 1) = p_xy;
	e(0, 2) = p_xz;
	e(1, 0) = p_yx;
	e(1, 1) = p_yy;
	e(1, 2) = p_yz;
	e(2, 0) = p_zx;
	e(2, 1) = p_zy;
	e(2, 2) = p_zz;
}


/* output to file dat */
void ChWgPert::write(FILE *dat)
{
	if(dat == stderr || dat == stdout)
	{
		fprintf(dat, "perturbed region: "); 
		r.write(dat);
		fprintf(dat, "\n"); 
		fprintf(dat, "permittivity perturbation:\n"); 
		fprintf(dat, " %g+i%g   %g+i%g   %g+i%g\n",
		  e(0,0).re,e(0,0).im,e(0,1).re,e(0,1).im,e(0,2).re,e(0,2).im);
		fprintf(dat, " %g+i%g   %g+i%g   %g+i%g\n",
		  e(1,0).re,e(1,0).im,e(1,1).re,e(1,1).im,e(1,2).re,e(1,2).im);
		fprintf(dat, " %g+i%g   %g+i%g   %g+i%g\n",
		  e(2,0).re,e(2,0).im,e(2,1).re,e(2,1).im,e(2,2).re,e(2,2).im);
	}
	else
	{
		comment("perturbation:", dat);
		r.write(dat);
		e.write(dat);
	}
	return;
}
		
/* input from file dat */
void ChWgPert::read(FILE *dat)
{
	if(dat == stderr || dat == stdout)
	{
		r.x0 = r.y0 = r.x1 = r.y1 = 0.0;
		e = Cmatrix(3, 3);
		e.init(CC0);
	}
	else
	{
		r.read(dat);
		e.read(dat);
	}
	return;
}

/* ---------------------------------------------------------------------- */

/* special perturbations */

/* isotropic absorbtion: 
   rl: the lossy area on the waveguide cross section 
   alpha: intensity attenuation of the material in rl, [1/micrometer]
          the material damps the intensity of a plane wave according to
          exp(-alpha z)
   n: refractive index of the material in rl
   lambda: vacuum wavelength [micrometer]
   The attenuation leads to a complex refractive index n - i alpha lambda/4/pi,
   or a permittivity perturbation of - i n alpha lambda / (2 pi) */
ChWgPert attenuation(double alpha, double n, double lambda, Rect rl)
{
	ChWgPert p(rl); 
	double deps;
	deps = - n*alpha*lambda/2.0/PI;
	p.e.init(CC0);
	p.e(0, 0) = Complex(0.0, deps);
	p.e(1, 1) = Complex(0.0, deps);
	p.e(2, 2) = Complex(0.0, deps);
	return p;
}

/* magnetooptic permittivity contribution:
   rl: the magnetooptic area on the waveguide cross section 
   sFrot: specific Faraday rotation of the material [degrees/cm] (!)
   theta, phi: orientation of the magnetization in spherical coordinates,
               vec(M) = M(sin(theta)cos(phi), sin(theta)sin(phi), cos(theta)) 
   n: refractive index of the material in rl
   lambda: vacuum wavelength [micrometer] */
ChWgPert magopt(double sFrot, double theta, double phi, 
                double n, double lambda, Rect rl)
{
	ChWgPert p(rl); 
	double xi, w;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	w = sin(theta)*cos(phi);
	p.e(1, 2) = Complex(0.0, w*xi);
	p.e(2, 1) = Complex(0.0,-w*xi);
	w = sin(theta)*sin(phi);
	p.e(0, 2) = Complex(0.0,-w*xi);
	p.e(2, 0) = Complex(0.0, w*xi);
	w = cos(theta);
	p.e(0, 1) = Complex(0.0, w*xi);
	p.e(1, 0) = Complex(0.0,-w*xi);
	return p;
} 
/* as above, for polar orientation of the magnetization, vec(M) || x-axis, */
ChWgPert magopt_polar(double sFrot, double n, double lambda, Rect rl)
{
	ChWgPert p(rl); 
	double xi;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	p.e(1, 2) = Complex(0.0, xi);
	p.e(2, 1) = Complex(0.0,-xi);
	return p;
}
/* for equatorial orientation of the magnetization, vec(M) || y-axis, */
ChWgPert magopt_equat(double sFrot, double n, double lambda, Rect rl)
{
	ChWgPert p(rl); 
	double xi;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	p.e(0, 2) = Complex(0.0,-xi);
	p.e(2, 0) = Complex(0.0, xi);
	return p;
}
/* and for longitudinal orientation of the magnetization, vec(M) || z-axis */
ChWgPert magopt_long(double sFrot, double n, double lambda, Rect rl)
{
	ChWgPert p(rl); 
	double xi;
	xi = n*lambda/PI*sFrot*PI/180.0/10000.0;
	p.e.init(CC0);
	p.e(0, 1) = Complex(0.0, xi);
	p.e(1, 0) = Complex(0.0,-xi);
	return p;
}

/* ---------------------------------------------------------------------- */

/* Gaussian beams, input specification for the Helmholtz solvers,
   paraxial representation of moderately tilted beams, Gaussian profile
   prescribed on the x-axis, propagation in the positive z-direction
   with specific wavelength in a homogeneous dielectric medium */

/* error message */
void gberror(const char *m)
{
        fprintf(stderr, "\ngengwed: Gaussianbeam: %s.\n", m);
        exit(1);
}

/* initialize */
Gaussianbeam::Gaussianbeam(Polarization tp, double tw, double tx0, 
                           double ttheta, double tlambda, double tng)
{
	pol = tp;
	w = tw;
	x0 = tx0;
	theta = ttheta;
	lambda = tlambda;
	ng = tng;
	
	double k0 = val_k0(lambda);
	double f = 1.0;
	if(pol == TE) f = val_invommu0(lambda);
	else          f = val_invomep0(lambda)/(ng*ng);
	tef = CCI*val_invommu0(lambda);
	tmf = CCI*val_invomep0(lambda)/(ng*ng);
	if(theta<=-180.0 || theta>=180.0) gberror("initialize: theta");
	kncth = k0*ng*cos(theta*PI/180.0);
	knsth = k0*ng*sin(theta*PI/180.0);
	amp = 1.0/sqrt(f*sqrt(2.0*PI)/4.0*w*kncth);
}

/* field profile at the initial z-position */
Complex Gaussianbeam::field(Fcomp cp, double x) const
{
	Complex f;
	switch(pol) 
	{
	case TE:
		switch(cp)
		{
		case EY: return phi(x);
		case HX: f = tef*dzphi(x); f.neg(); return f;
		case HZ: f = tef*dxphi(x); return f;
		case EX: case EZ: case HY: return CC0;
		case SZ: f = tef*phi(x)*(dzphi(x)).conj();
		         return Complex(-0.5*f.re, 0.0);
		default: gberror("field: cp not implemented");
		}
		break;
	case TM:
		switch(cp)
		{
		case HY: return phi(x);
		case EX: f = tmf*dzphi(x); return f;
		case EZ: f = tmf*dxphi(x); f.neg(); return f;
		case HX: case HZ: case EY: return CC0;
		case SZ: f = tmf*(phi(x)).conj()*dzphi(x);
		         return Complex(0.5*f.re, 0.0);
		default: gberror("field: cp not implemented");
		}
		break;
	default: gberror("field: pol");
		break;
	}
	return CC0;
}

/* helper function: princical field component */
Complex Gaussianbeam::phi(double x) const
{
	double dx = x-x0;
	double dxdwq = dx/w;
	dxdwq *= dxdwq;
	return expi(-knsth*dx)*exp(-dxdwq)*amp;
}

/* helper function: princical field component, z-derivative */
Complex Gaussianbeam::dzphi(double x) const
{
	Complex f = CCmI*kncth+2.0/w/w*(x-x0)*knsth/kncth;
	return f*phi(x);
}

/* helper function: princical field component, x-derivative */
Complex Gaussianbeam::dxphi(double x) const
{
	Complex f = CCmI*knsth-2.0/w/w*(x-x0);
	return f*phi(x);
}

/* ---------------------------------------------------------------------- */

/*
 * for the representaion of localized sources in the HCMT approach:
 * Bessel and Hankel functions of integer order, real argument
 */

/* error message */
void besselferror(char *m)
{
        fprintf(stderr, "\nbesself: %s.\n", m);
        exit(1);
}

/* Bessel function J_0, real argument, modified version of 
   float bessj0(float x), (C) Copr. 1986-92 Numerical Recipes Software 5.)13. */
double bessel_J0(const double& x)
{
	double ax,z;
	double xx,y,ans,ans1,ans2;

	if ((ax=fabs(x)) < 8.0) {
		y=x*x;
		ans1=57568490574.0+y*(-13362590354.0+y*(651619640.7
			+y*(-11214424.18+y*(77392.33017+y*(-184.9052456)))));
		ans2=57568490411.0+y*(1029532985.0+y*(9494680.718
			+y*(59272.64853+y*(267.8532712+y*1.0))));
		ans=ans1/ans2;
	} else {
		z=8.0/ax;
		y=z*z;
		xx=ax-0.785398164;
		ans1=1.0+y*(-0.1098628627e-2+y*(0.2734510407e-4
			+y*(-0.2073370639e-5+y*0.2093887211e-6)));
		ans2 = -0.1562499995e-1+y*(0.1430488765e-3
			+y*(-0.6911147651e-5+y*(0.7621095161e-6
			-y*0.934935152e-7)));
		ans=sqrt(0.636619772/ax)*(cos(xx)*ans1-z*sin(xx)*ans2);
	}
	return ans;
}


/* Bessel function J_1, real argument, modified version of 
   float bessj1(float x), (C) Copr. 1986-92 Numerical Recipes Software 5.)13. */
double bessel_J1(const double& x)
{
	double ax,z;
	double xx,y,ans,ans1,ans2;

	if ((ax=fabs(x)) < 8.0) {
		y=x*x;
		ans1=x*(72362614232.0+y*(-7895059235.0+y*(242396853.1
			+y*(-2972611.439+y*(15704.48260+y*(-30.16036606))))));
		ans2=144725228442.0+y*(2300535178.0+y*(18583304.74
			+y*(99447.43394+y*(376.9991397+y*1.0))));
		ans=ans1/ans2;
	} else {
		z=8.0/ax;
		y=z*z;
		xx=ax-2.356194491;
		ans1=1.0+y*(0.183105e-2+y*(-0.3516396496e-4
			+y*(0.2457520174e-5+y*(-0.240337019e-6))));
		ans2=0.04687499995+y*(-0.2002690873e-3
			+y*(0.8449199096e-5+y*(-0.88228987e-6
			+y*0.105787412e-6)));
		ans=sqrt(0.636619772/ax)*(cos(xx)*ans1-z*sin(xx)*ans2);
		if (x < 0.0) ans = -ans;
	}
	return ans;
}


/* Bessel function Y_0, real argument, modified version of 
   float bessy0(float x), (C) Copr. 1986-92 Numerical Recipes Software 5.)13. */
double bessel_Y0(const double& x)
{
	double z;
	double xx,y,ans,ans1,ans2;

	if (x < 8.0) {
		y=x*x;
		ans1 = -2957821389.0+y*(7062834065.0+y*(-512359803.6
			+y*(10879881.29+y*(-86327.92757+y*228.4622733))));
		ans2=40076544269.0+y*(745249964.8+y*(7189466.438
			+y*(47447.26470+y*(226.1030244+y*1.0))));
		ans=(ans1/ans2)+0.636619772*bessel_J0(x)*log(x);
	} else {
		z=8.0/x;
		y=z*z;
		xx=x-0.785398164;
		ans1=1.0+y*(-0.1098628627e-2+y*(0.2734510407e-4
			+y*(-0.2073370639e-5+y*0.2093887211e-6)));
		ans2 = -0.1562499995e-1+y*(0.1430488765e-3
			+y*(-0.6911147651e-5+y*(0.7621095161e-6
			+y*(-0.934945152e-7))));
		ans=sqrt(0.636619772/x)*(sin(xx)*ans1+z*cos(xx)*ans2);
	}
	return ans;
}


/* Bessel function Y_1, real argument, modified version of 
   float bessy1(float x), (C) Copr. 1986-92 Numerical Recipes Software 5.)13. */
double bessel_Y1(const double& x)
{
	double z;
	double xx,y,ans,ans1,ans2;

	if (x < 8.0) {
		y=x*x;
		ans1=x*(-0.4900604943e13+y*(0.1275274390e13
			+y*(-0.5153438139e11+y*(0.7349264551e9
			+y*(-0.4237922726e7+y*0.8511937935e4)))));
		ans2=0.2499580570e14+y*(0.4244419664e12
			+y*(0.3733650367e10+y*(0.2245904002e8
			+y*(0.1020426050e6+y*(0.3549632885e3+y)))));
		ans=(ans1/ans2)+0.636619772*(bessel_J1(x)*log(x)-1.0/x);
	} else {
		z=8.0/x;
		y=z*z;
		xx=x-2.356194491;
		ans1=1.0+y*(0.183105e-2+y*(-0.3516396496e-4
			+y*(0.2457520174e-5+y*(-0.240337019e-6))));
		ans2=0.04687499995+y*(-0.2002690873e-3
			+y*(0.8449199096e-5+y*(-0.88228987e-6
			+y*0.105787412e-6)));
		ans=sqrt(0.636619772/x)*(sin(xx)*ans1+z*cos(xx)*ans2);
	}
	return ans;
}

/* Bessel function J_n, integer order n>=2, real argument, modified version of 
   float bessj(int n, float x) 
   (C) Copr. 1986-92 Numerical Recipes Software 5.)13. */
#define ACC 40.0
#define BIGNO 1.0e10
#define BIGNI 1.0e-10
double bessel_J(int n, const double& x)
{
	int j,jsum,m;
	double ax,bj,bjm,bjp,sum,tox,ans;

//	if(n < 2) besselferror("bessel_J: n < 2");
	ax=fabs(x);
	if (ax == 0.0)
		return 0.0;
	else if (ax > (double) n) {
		tox=2.0/ax;
		bjm=bessel_J0(ax);
		bj=bessel_J1(ax);
		for (j=1;j<n;j++) {
			bjp=j*tox*bj-bjm;
			bjm=bj;
			bj=bjp;
		}
		ans=bj;
	} else {
		tox=2.0/ax;
		m=2*((n+(int) sqrt(ACC*n))/2);
		jsum=0;
		bjp=ans=sum=0.0;
		bj=1.0;
		for (j=m;j>0;j--) {
			bjm=j*tox*bj-bjp;
			bjp=bj;
			bj=bjm;
			if (fabs(bj) > BIGNO) {
				bj *= BIGNI;
				bjp *= BIGNI;
				ans *= BIGNI;
				sum *= BIGNI;
			}
			if (jsum) sum += bj;
			jsum=!jsum;
			if (j == n) ans=bjp;
		}
		sum=2.0*sum-bj;
		ans /= sum;
	}
	return x < 0.0 && (n & 1) ? -ans : ans;
}
#undef ACC
#undef BIGNO
#undef BIGNI

/* Bessel function Y_n, integer order n>=2, real argument, modified version of 
   float bessy(int n, float x) 
   (C) Copr. 1986-92 Numerical Recipes Software 5.)13. */
double bessel_Y(int n, const double& x)
{
	int j;
	double by,bym,byp,tox;

//	if(n < 2) besselferror("bessel_Y: n < 2");
	tox=2.0/x;
	by=bessel_Y1(x);
	bym=bessel_Y0(x);
	for (j=1;j<n;j++) {
		byp=j*tox*by-bym;
		bym=by;
		by=byp;
	}
	return by;
}

/* Hankel function H_n^(2), integer order n>=0, real argument */
Complex hankel_H_2(int n, const double& x)
{
	if(n == 0) return Complex(bessel_J0(x), -bessel_Y0(x)); 
	if(n == 1) return Complex(bessel_J1(x), -bessel_Y1(x)); 
	return Complex(bessel_J(n, x), -bessel_Y(n, x)); 
}

/* Hankel function H_n^(2), integer order n>=0, real argument, 
   first derivative  */
Complex d_hankel_H_2(int n, const double& x)
{
	if(n == 0) return Complex(-bessel_J1(x), bessel_Y1(x)); 
	return hankel_H_2(n-1, x)-hankel_H_2(n, x)*((double)n)/x;
}

/* ---------------------------------------------------------------------- */

/*
 * for the representaion of Gaussian beams in the HCMT approach:
 * helper functions describing a Gaussian beam propagating along the z-axis
 */

Complex gbm_phi(double kn, double w, double x, double z)
{
	Complex f;
	double zr = w*w*kn/2.0;
	double wi = w*sqrt(1.0+z*z/zr/zr);
	double rr = z/(z*z+zr*zr);
	f = Complex(sqrt(w/wi)*exp(-x*x/wi/wi), 0.0);
	f *= expi(-(kn*(z+0.5*x*x*rr)-0.5*atan(z/zr)));
	return f;
}
Complex gbm_dxphi(double kn, double w, double x, double z)
{
	double t1 = w*w;
	double t5 = kn*kn;
	double t8 = t1*t1;
	double t12 = z*z;
	double t16 = x*x;
	double t24 = atan(2.0*z/t1/kn);
	double t26 = t8*t5;
	double t35 = t26+4.0*t12;
	double t45 = sqrt(sqrt(t35));
	Complex t39 = exp(-((2.0*CCI)*t5*kn*z*t8+(8.0*CCI)*kn*t12*z+(4.0*CCI)*kn*z*t16+(CCmI)*t24*t26+(4.0*CCmI)*t24*t12+2.0*t16*t1*t5)/t35/2.0);
	double t42 = sqrt(kn);
	Complex f = -2.0*(t1*kn+(2.0*CCI)*z)*t39*x*t42*kn*w/t45/t35;
	return f;
}
Complex gbm_dzphi(double kn, double w, double x, double z)
{
	double t1 = kn*kn;
	double t2 = t1*t1;
	double t4 = w*w;
	double t5 = t4*t4;
	double t6 = t5*t5;
	double t8 = t1*kn;
	Complex t12 = (2.0*CCI)*t8;
	double t13 = x*x;
	double t17 = z*z;
	double t20 = z*t5;
	double t23 = t4*t13;
	double t31 = t17*t17;
	double t36 = t17*z;
	double t50 = atan(2.0*z/t4/kn);
	double t52 = t5*t1;
	double t60 = t52+4.0*t17;
	Complex t64 = exp(-(t12*t20+8.0*CCI*kn*t36+4.0*CCI*kn*z*t13+CCmI*t50*t52+4.0*CCmI*t50*t17+2.0*t23*t1)/t60/2.0);
	double t66 = sqrt(kn);
	double t69 = t60*t60;
	double t70 = sqrt(sqrt(t60));
	Complex f = -(CCI*t2*kn*t6+CCmI*t8*t5*t4+t12*t13*t5+8.0*CCI*t8*t5*t17+2.0*t20*t1-8.0*t23*z*t1+4.0*CCmI*kn*t4*t17+16.0*CCI*kn*t31+8.0*CCmI*kn*t13*t17+8.0*t36)*t64*t66*w/t70/t69;
	return f;
}
Complex gbm_dxxphi(double kn, double w, double x, double z)
{
	double t1 = w*w;
	double t2 = t1*t1;
	double t4 = kn*kn;
	double t5 = t4*kn;
	double t7 = x*x;
	double t12 = t2*t4;
	double t15 = t7*z;
	double t19 = z*z;
	double t25 = t19*z;
	double t40 = atan(2.0*z/t1/kn);
	double t50 = t12+4.0*t19;
	Complex t54 = exp(-((2.0*CCI)*t5*z*t2+(8.0*CCI)*kn*t25+(4.0*CCI)*kn*t15+(-CCI)*t40*t12+(-4.0*CCI)*t40*t19+2.0*t7*t1*t4)/t50/2.0);
	double t56 = sqrt(kn);
	double t60 = t50*t50;
	double t61 = sqrt(sqrt(t50));
	Complex f = -2.0*(t2*t1*t5-2.0*t5*t7*t2+(2.0*CCI)*z*t12+(-8.0*CCI)*t1*t15*t4+4.0*t1*kn*t19+8.0*kn*t7*t19+(8.0*CCI)*t25)*t54*t56*kn*w/t61/t60;
	return f;
}
Complex gbm_dzzphi(double kn, double w, double x, double z)
{
	double t1 = kn*kn;
	double t2 = t1*t1;
	double t3 = t2*t2;
	double t5 = w*w;
	double t6 = t5*t5;
	double t7 = t6*t6;
	double t8 = t7*t7;
	double t11 = t1*kn;
	double t12 = x*x;
	double t13 = t11*t12;
	double t14 = z*z;
	double t15 = t14*t14;
	double t16 = t15*z;
	double t19 = t7*t6;
	double t20 = t2*t1;
	double t23 = t6*t5;
	double t28 = t2*kn;
	double t29 = t5*t7;
	double t32 = t15*t15;
	double t38 = t6*t1;
	double t45 = t6*t2;
	double t46 = t12*t12;
	double t50 = t1*t12;
	double t54 = t12*t20;
	double t58 = t23*t2;
	double t66 = t2*t11;
	double t69 = t14*z;
	Complex t82 = t3*t1*t8+96.0*CCI*t69*t11*t23+3.0*t19*t20-2.0*t3*t7*t23+4.0*CCmI*t19*z*t66+256.0*t1*t32+12.0*t7*t2*t14-48.0*t38*t15-64.0*t2*t12*t6*t15-96.0*t45*t46*t14+576.0*t50*t15*t5+16.0*t54*t7*t14+96.0*t58*t12*t14+192.0*CCI*t16*kn*t5+192.0*CCmI*t69*t13*t6+12.0*CCI*z*t28*t29+384.0*CCI*t16*kn*t12+256.0*CCI*t5*t13*t16+48.0*CCmI*t7*t69*t28;
	double t87 = t28*t12;
	double t121 = t15*t14;
	Complex t139 = 16.0*CCI*t29*t66*t12*z+128.0*CCI*t23*t87*t69+128.0*CCmI*t5*t11*t46*t69+72.0*CCmI*z*t87*t7+192.0*CCmI*t6*t16*t11+256.0*CCmI*t15*t69*kn+4.0*t3*t12*t19-96.0*t58*t15+4.0*t20*t46*t7-12.0*t54*t29+16.0*t3*t19*t14+96.0*t20*t7*t15+256.0*t45*t121-24.0*t20*t29*t14-256.0*t50*t121-128.0*t1*t5*t121+64.0*t1*t46*t15+32.0*CCI*t23*t28*t46*z-192.0*t121;
	double t154 = atan(2.0*z/t5/kn);
	double t164 = t38+4.0*t14;
	Complex t168 = exp(-(2.0*CCI*t11*z*t6+8.0*CCI*kn*t69+4.0*CCI*kn*z*t12+CCmI*t154*t38+4.0*CCmI*t154*t14+2.0*t12*t5*t1)/t164/2.0);
	double t170 = sqrt(kn);
	double t173 = t164*t164;
	double t174 = t173*t173;
	double t175 = sqrt(sqrt(t164));
	Complex f = -(t82+t139)*t168*t170*w/t175/t174;
	return f;
}

/* ---------------------------------------------------------------------- */

/* a signed square root */
double sgn_sqrt(double x)
{
	if(x >= 0) return sqrt(x);
	return -sqrt(-x);
}

/* ---------------------------------------------------------------------- */

/*
 * for computing parameter scans of resonant structures, narrow peaks in an
 * otherwise regular background:
 * given a range r of arguments and an initial stepsize h0, determine the
 * next value of a series or arguments x (not ordered!, x is being extended
 * by one value), such that initially appearing minima and maxima in the curve
 * x, y are resolved with a minimum stepsize of hm upon completion
 * return value != 0: finished; 
 * ext_type: -1: resolve minima in y(x),
 * ext_type:  1: resolve maxima in y(x), default: resolve both;
 * minydev: minimum absolute deviation in y for an extremum to be identified
 * rough, inefficient, ...
 */
int next(Interval r, double h0, double hm, Dvector &x, Dvector y, int ext_type,
         double minydev)
{
	if(r.x1-r.x0 < h0) return 1;
	if(x.nel == 0) 
	{
		x.append(r.x0);
		return 0;
	}
	double xm;
	xm = x.max();
	if(xm <= r.x1-h0) 
	{
		x.append(xm+h0);
		return 0;
	}
	if(x.nel != y.nel) return 1;

	Dvector xc, yc;
	xc = x; yc = y; sort(xc, yc);

	if(xc.nel <= 2) return 1;
	int p=0;
	while(p+2 <= xc.nel-1)
	{
		double x0, x1, x2;
		double y0, y1, y2;
		x0 = xc(p);
		x1 = xc(p+1);
		x2 = xc(p+2);
		if(x1-x0>hm || x2-x1>hm)
		{
			y0 = yc(p);
			y1 = yc(p+1);
			y2 = yc(p+2);
			if(y0<y1-minydev && y1-minydev>y2 && ext_type != -1) 
			{
				if(x1-x0 >= x2-x1)	
				{
					x.append(0.5*(x0+x1));
					return 0;
				}
				else
				{
					x.append(0.5*(x1+x2));
					return 0;
				}
			}
			if(y0>y1+minydev && y1+minydev<y2 && ext_type != 1) 
			{
				if(x1-x0 >= x2-x1)	
				{
					x.append(0.5*(x0+x1));
					return 0;
				}
				else
				{
					x.append(0.5*(x1+x2));
					return 0;
				}
			}
		}
		++p;
	}
	return 1;
}
int next(Interval r, double h0, double hm, Dvector &x, Dvector y, int ext_type)
{
	return next(r, h0, hm, x, y, ext_type, 0.0);
} 
int next(Interval r, double h0, double hm, Dvector &x, Dvector y)
{
	return next(r, h0, hm, x, y, 0);
} 


