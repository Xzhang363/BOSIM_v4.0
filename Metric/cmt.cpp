/*
 * METRIC --- Mode expansion modeling in integrated optics / photonics
 * http://metric.computational-photonics.eu/ 
 */

/*
 * cmt.cpp
 * Procedures related to the variants of coupled mode theory
 */

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"inout.h"
#include"complex.h"
#include"matrix.h"
#include"structure.h"
#include"gengwed.h"
#include"slamode.h"
#include"slamarr.h"
#include"matlvis.h"
#include"cmt.h"

/* error message */
void cmterror(const char *msg)
{
	fprintf(stderr, "\ncmt: %s.\n", msg);
	exit(1);
}

/* ------------------------------------------------------------------------ */

/*
 * hybrid CMT:
 * analytical modal basis fields,
 * combined with FEM-discretized amplitude functions
 */

/* ------------------------------------------------------------------------ */

/* component identifiers for use by the HCMT solver, translation */
Fcomp fkcp2fcomp(FKcp cp)
{
	switch(cp)
	{
	case fcEx: return EX; break;		
	case fcEy: return EY; break;		
	case fcEz: return EZ; break;		
	case fcHx: return HX; break;		
	case fcHy: return HY; break;		
	case fcHz: return HZ; break;		
	default: ;
	}
	cmterror("fkcp2fcomp: cp");
	return EY;
}

FKcp fcomp2fkcp(Fcomp cp)
{
	switch(cp)
	{
	case EX: return fcEx; break;		
	case EY: return fcEy; break;		
	case EZ: return fcEz; break;		
	case HX: return fcHx; break;		
	case HY: return fcHy; break;		
	case HZ: return fcHz; break;		
	default: ;
	}
	cmterror("fcomp2fkcp: cp");
	return fcEy;
}

/* HCMT basic field types -> characters */
void hcmtbftchr(HcmtBft t, char& c0, char& c1, char &c2)
{
	switch(t)
	{
	case MHF: c0='M'; c1='H'; c2='F'; break;
	case MHB: c0='M'; c1='H'; c2='B'; break;
	case MVU: c0='M'; c1='V'; c2='U'; break;
	case MVD: c0='M'; c1='V'; c2='D'; break;
	case SRC: c0='S'; c1='R'; c2='C'; break;
	case GBM: c0='G'; c1='B'; c2='M'; break;
	case RES: c0='R'; c1='E'; c2='S'; break;
	default: break;
	}
	return;
}

/* for evaluation of Hcmt integrals & mode overlaps:
   parts of guided mode profiles will be neglected where the field strength 
   is below MCROP times the mode field profile maximum */
double MCROP = 0.001;

/* ------------------------------------------------------------------------ 
   segments of the x-z-plane, for piecewise integration <-> FEM matrices 
   ------------------------------------------------------------------------ */

/* part of the initialization */
void Isegment::set_za_zb_al(Interval cwx, Interval cwz)
{
	cwx0 = cwx.x0;
	cwx1 = cwx.x1;
	cwz0 = cwz.x0;
	cwz1 = cwz.x1;
	cal = cos(alpha);
	sal = sin(alpha);
	if(fabs(cal) < 1.0e-8) 
	{
		za = cwz0;
		zb = cwz1;
		return;
	}
	double za0, za1, zb0, zb1;
	za0 = z0+sa*cal-sal/cal*(cwx0-x0-sa*sal);
	za1 = z0+sa*cal-sal/cal*(cwx1-x0-sa*sal);
	zb0 = z0+sb*cal-sal/cal*(cwx0-x0-sb*sal);
	zb1 = z0+sb*cal-sal/cal*(cwx1-x0-sb*sal);
	za = za0;	
	if(za1<za) za = za1;
	if(zb0<za) za = zb0;
	if(zb1<za) za = zb1;
	zb = za0;	
	if(za1>zb) zb = za1;
	if(zb0>zb) zb = zb0;
	if(zb1>zb) zb = zb1;
	if(za < cwz0) za = cwz0;
	if(zb > cwz1) zb = cwz1;
	return;
}

/* the lower boundary */
double Isegment::lbxpos(double z) const 
{
	double dz, dx;
	double xa, xb, x;
	switch(lbt)
	{
	case CST:
		return lbcx;
	case CRV:
		dz = z-lbcz;
		dx = sqrt(fabs(lbr*lbr-dz*dz));
		return lbcx+lbsg*dx;
	case STL:
		if(fabs(sal) < 1.0e-8) return cwx0;
		xa = x0+sa*sal+cal/sal*(z0+sa*cal-z);
		xb = x0+sb*sal+cal/sal*(z0+sb*cal-z);
		x = xa; if(xb<x) x = xb;
		if(x < cwx0) x = cwx0;
		if(x > cwx1) x = cwx1;
		return x;
	}
	return 0.0;
}

/* the upper boundary */
double Isegment::ubxpos(double z) const
{
	double dz, dx;
	double xa, xb, x;
	switch(ubt)
	{
	case CST:
		return ubcx;
	case CRV:
		dz = z-ubcz;
		dx = sqrt(fabs(ubr*ubr-dz*dz));
		return ubcx+ubsg*dx;
	case STL:
		if(fabs(sal) < 1.0e-8) return cwx1;
		xa = x0+sa*sal+cal/sal*(z0+sa*cal-z);
		xb = x0+sb*sal+cal/sal*(z0+sb*cal-z);
		x = xa; if(xb>x) x = xb;
		if(x > cwx1) x = cwx1;
		if(x < cwx0) x = cwx0;
		return x;
	}
	return 0.0;
}
	
/* for inspection purposes: save segment information to a file */
void Isegment::write(FILE *dat)
{
	fprintf(dat, "[za, zb] = [%g, %g]\n", za, zb);
	switch(lbt)
	{
	case CST:
		fprintf(dat, "lb: CST, x = %g\n", lbcx);
		break;
	case CRV:
		fprintf(dat, "lb: CRV, r = %g, sg = %g\n", 
			      lbr, lbsg);
		fprintf(dat, "    xs = %g, zs = %g\n", 
			      lbcx, lbcz);
		break;
	case STL:
		fprintf(dat, "lb: STL, sa = %g, sb = %g\n", 
			      sa, sb);
		fprintf(dat, "    x0 = %g, z0 = %g, al = %g\n", 
			      x0, z0, alpha);
	default: break;
	}
	switch(ubt)
	{
	case CST:
		fprintf(dat, "ub: CST, x = %g\n", ubcx);
		break;
	case CRV:
		fprintf(dat, "ub: CRV, r = %g, sg = %g\n", 
			      ubr, ubsg);
		fprintf(dat, "    xs = %g, zs = %g\n", 
			      ubcx, ubcz);
		break;
	case STL:
		fprintf(dat, "ub: STL\n");
		break;
	default: break;
	}
	return;
}

/* for inspection purposes: MATLAB plot commands for the segment outline */
void Isegment::plot(FILE *dat, char *s)
{
	Dvector zp(203), xp(203);
	double z;
	int zi=0;
	for(int i=0; i<=100; ++i)
	{
		z = za+((double)i)*(zb-za)/100.0;
		zp(zi) = z;
		xp(zi) = lbxpos(z);
		++zi;
	}
	for(int i=100; i>=0; --i)
	{
		z = za+((double)i)*(zb-za)/100.0;
		zp(zi) = z;
		xp(zi) = ubxpos(z);
		++zi;
	}
	zp(zi) = z;
	xp(zi) = lbxpos(z);
	++zi;
	if(zi != 203) cmterror("Isegment:plot");
	fprintf(dat, "plot([ ");
	for(int i=0; i<=202; ++i) fprintf(dat, "%g ", zp(i));
	fprintf(dat, " ], [ ");
	for(int i=0; i<=202; ++i) fprintf(dat, "%g ", xp(i));
	fprintf(dat, " ], '%s');\n", s);
	return;
}

/* ------------------------------------------------------------------------ 
   basis elements for the hybrid CMT, one of the interacting fields 
   ------------------------------------------------------------------------ */

/* initialization: generic */
HcmtElement::HcmtElement()
{
	type = MHF;
	pol = TE;	
	k0 = val_k0(1.0);
	invommu0 = val_invommu0(1.0);
	invomep0 = val_invomep0(1.0);
	dir = FORW;
	s0 = -1.0; 
	sN = 1.0;
	ds_hom = 0.01;
	ds_disc = 0.01;
	initFEMreg();
}

/* initialization, guided modes
   t: MHF or MHB for modes that travel forward / backward along z
      MVU or MVD for modes that travel upward / downward along x
   m: the mode object
   FEM discretization of the amplitude as a function of
   the x- or z-coordinate in [s_0, s_n], stepsize d_s, regular */
HcmtElement::HcmtElement(HcmtBft t, Mode m, double s_0, double s_n, double d_s)
{
	switch(t)
	{
	case MHF: case MHB: case MVU: case MVD: 
		type = t;
		break;
	default: 
		cmterror("HcmtElement constructor, mode");
		break;
	}	
	pol = m.pol;	
	k0 = m.k0;
	invommu0 = m.invommu0;
	invomep0 = m.invomep0;
	mode = m;
	dir = FORW;
	if(type == MHB || type == MVD) dir = BACK;
	d_beta = (dir == FORW) ? mode.beta : -mode.beta;
	mext = mode.extent(MCROP);
	s0 = s_0;
	sN = s_n;
	ds_hom = d_s;
	ds_disc = d_s;
	initFEMreg();
}

/* initialization, guided modes
   t: MHF or MHB for modes that travel forward / backward along z
      MVU or MVD for modes that travel upward / downward along x
   m: the mode object
   FEM discretization of the amplitude as a function of
   the x- or z-coordinate in [s_0, s_n], irregular,
   elements of maximum length d_s_disc symmetrically positioned at each
   respective interface in str, in-between a regular discretization
   with maximum stepsize d_s_hom */
HcmtElement::HcmtElement(HcmtBft t, Mode m, Circuit str, 
                         double s_0, double s_n, 
                         double d_s_hom, double d_s_disc)
{
	switch(t)
	{
	case MHF: case MHB: case MVU: case MVD: 
		type = t;
		break;
	default: 
		cmterror("HcmtElement constructor, mode");
		break;
	}	
	pol = m.pol;	
	k0 = m.k0;
	invommu0 = m.invommu0;
	invomep0 = m.invomep0;
	mode = m;
	dir = FORW;
	if(type == MHB || type == MVD) dir = BACK;
	d_beta = (dir == FORW) ? mode.beta : -mode.beta;
	mext = mode.extent(MCROP);
	s0 = s_0;
	sN = s_n;
	ds_hom = d_s_hom;
	ds_disc = d_s_disc;
	Dvector p;
	switch(t)
	{
	case MHF: case MHB: 
		p = str.hz;
		break;
	case MVU: case MVD: 
		p= str.hx;
		break;
	default: 
		cmterror("HcmtElement constructor, mode");
		break;
	}	
	initFEMstr(p);
}

HcmtElement::HcmtElement(HcmtBft t, Mode m, SegWgStruct str, 
                         double s_0, double s_n, 
                         double d_s_hom, double d_s_disc)
{
	(*this) = HcmtElement(t, m, str.circuit(), 
	                      s_0, s_n, d_s_hom, d_s_disc);
}

/* initialization, localized source of polarization p, wavelength wl,
   outgoing Hankel functions H_2 of order o, localized at x_0, z_0,
   embedded in a medium with refractive index n,
   t: SRC,
   FEM discretization of the amplitude as a function of
   the radial coordinate in [s_0, s_n], stepsize d_s */
HcmtElement::HcmtElement(HcmtBft t, Polarization p, double wl,
                         int o, double x_0, double z_0, double n,
                         double s_0, double s_n, double d_s)
{
	if(p != TE) cmterror("TM polarization: not yet implemented");
	switch(t)
	{
	case SRC: 
		type = t;
		break;
	default: 
		cmterror("HcmtElement constructor, source");
		break;
	}	
	pol = p;	
	k0 = val_k0(wl);
	invommu0 = val_invommu0(wl);
	invomep0 = val_invomep0(wl);
	ord = o;
	ordd = ((double)ord);
	orda = abs(ord);
	x0 = x_0;
	z0 = z_0;
	nb = n;
	kn = k0*nb; 
	kqnq = kn*kn; 
	s0 = s_0;
	sN = s_n;
	ds_hom = d_s;
	ds_disc = d_s;
	initFEMreg();
}

/* initialization, Gaussian beam with polarization p, wavelength wl,
   width w at the waist, beam waist localized at x_0, z_0, a beam that
   propagates at an angle a with respect to the pos. z-axis in a
   medium with refractive index n,
   t: GBM,
   FEM discretization of the amplitude as a function of
   the coordinate along the beam axis in [s_0, s_n], stepsize d_s */
HcmtElement::HcmtElement(HcmtBft t, Polarization p, double wl,
                         double w, double x_0, double z_0, double a, double n,
                         double s_0, double s_n, double d_s)
{
	switch(t)
	{
	case GBM: 
		type = t;
		break;
	default: 
		cmterror("HcmtElement constructor, Gaussian beam");
		break;
	}	
	pol = p;	
	k0 = val_k0(wl);
	invommu0 = val_invommu0(wl);
	invomep0 = val_invomep0(wl);
	width = w,
	x0 = x_0;
	z0 = z_0;
	alpha = a;
	nb = n;
	kn = k0*nb; 
	kqnq = kn*kn; 
	s0 = s_0;
	sN = s_n;
	ds_hom = d_s;
	ds_disc = d_s;
	initFEMreg();
	if(pol == TE)
	{
		double p0 = invommu0/8.0*sqrt(2.0*PI)
			    *(2.0*width*width*kqnq-1.0)/(kn*width);
		baB = 1.0/sqrt(p0);
	}
	else
	{
		double p0 = invomep0/8.0/(nb*nb)*sqrt(2.0*PI)
			    *(2.0*width*width*kqnq-1.0)/(kn*width);
		baB = 1.0/sqrt(p0);
	}
	sal = sin(alpha);
	cal = cos(alpha);
}

/* initialization, bimodal resonance of a dieletric square,
   established by the cores of modes m1, m2, center location at x_0, z_0,
   a single resonance amplitude is introduced */
HcmtElement::HcmtElement(HcmtBft t, Mode m1, Mode m2, double x_0, double z_0)
{
	switch(t)
	{
	case RES: 
		type = t;
		break;
	default: 
		cmterror("HcmtElement constructor, resonance");
	}
	if(m1.pol != TE) cmterror("TM polarization: not yet implemented");
	if(m1.pol != m2.pol) cmterror("RES element: polarization mismatch");
	if(m1.wg.equal(m2.wg) != 1) cmterror("RES element: waveguide mismatch");
	if(m1.wg.nx != 1) cmterror("RES element: only one core layer allowed");
	if(m1.wg.checksymmetry() != 1) cmterror("RES element: symmetry");
	 mode = m1;
	rmode = m2;
	pol = mode.pol;	
	k0 = mode.k0;
	invommu0 = mode.invommu0;
	invomep0 = mode.invomep0;
	 mode.translate(-( mode.wg.hx(0)+ mode.wg.hx(1))/2.0);
	rmode.translate(-(rmode.wg.hx(0)+rmode.wg.hx(1))/2.0);
	x0 = x_0;
	z0 = z_0;
	width = (mode.wg.hx(1)-mode.wg.hx(0))/2.0;
	Interval e, re;
	 e =  mode.extent(MCROP);
	re = rmode.extent(MCROP);
	mext.x0 = e.x0; if(re.x0 < mext.x0) mext.x0=re.x0;
	mext.x1 = e.x1; if(re.x1 > mext.x1) mext.x1=re.x1;
	if(fabs(mext.x0+mext.x1)>1.0e-10) cmterror("RES element: geometry");
	Ns = 0;
	u = Cvector(Ns+1);
	u.init(CC0);
}

/* FEM discretization of the amplitude function: initialization, regular */
void HcmtElement::initFEMreg()
{
	if(s0 >= sN) cmterror("HcmtElement::initFEMreg: s0, sN");
	Ns = (int) floor((sN-s0)/ds_hom+0.5);
	if(Ns < 1) Ns = 1;
	ds_hom = (sN-s0)/((double) Ns);
	ds_disc = ds_hom;
	sbeg = Dvector(Ns+1);
	scen = Dvector(Ns+1);
	send = Dvector(Ns+1);
	sdsL = Dvector(Ns+1);
	sdsR = Dvector(Ns+1);
        for(int k=0; k<=Ns; ++k)
        {
                scen(k) = s0+((double) k)*ds_hom;
                sbeg(k) = scen(k)-ds_hom;
                send(k) = scen(k)+ds_hom;
		sdsL(k) = ds_hom;
		sdsR(k) = ds_hom;
        }
	u = Cvector(Ns+1);
	u.init(CC0);
	return;
}

/* FEM discretization of the amplitude function: initialization,
   irregular, structure-adapted */
void HcmtElement::initFEMstr(Dvector d)
{
	if(s0 >= sN) cmterror("HcmtElement::initFEMstr: s0, sN");
	if(ds_hom <= ds_disc) cmterror("HcmtElement::initFEMstr: d_s");
	int maxnp = 10000;
	Dvector p(maxnp+2);
	double nd, dsd;
	dsd = ds_disc;
	for(int i=1; i<=d.nel-1; ++i)
	{
		if(dsd > (d(i)-d(i-1))/3.0) dsd = (d(i)-d(i-1))/3.0;
	}
	int np = 0;
	p(np) = s0; ++np; 
	for(int i=0; i<=d.nel-1; ++i)
	{
		nd = d(i)-dsd;
		if(nd > s0+dsd-HDIST && nd < sN-dsd+HDIST)
		{
			p(np) = nd; ++np; 
			if(np > maxnp) 
				cmterror("HcmtElement::initFEMstr: maxnp");
		}
		nd = d(i);
		if(nd > s0+dsd-HDIST && nd < sN-dsd+HDIST)
		{
			p(np) = nd; ++np; 
			if(np > maxnp) 
				cmterror("HcmtElement::initFEMstr: maxnp");
		}
		nd = d(i)+dsd;
		if(nd > s0+dsd-HDIST && nd < sN-dsd+HDIST)
		{
			p(np) = nd; ++np; 
			if(np > maxnp) 
				cmterror("HcmtElement::initFEMstr: maxnp");
		}
	}
	p(np) = sN; ++np; 
	Dvector fp(maxnp+2);
	int nfp = 0;
	fp(nfp) = p(0); ++nfp;
	for(int i=1; i<=np-1; ++i)
	{
		if(p(i) - fp(nfp-1) > ds_hom)
		{
			double s, sr, ds;
			int ns;
			sr = p(i);	
			s  = fp(nfp-1);	
			ns = (int) ceil((sr-s)/ds_hom);
			if(ns < 1) ns = 1;
			ds = (sr-s)/((double) ns);
			for(int k=1; k<=ns; ++k)
			{
				fp(nfp) = s+((double) k)*ds; ++nfp; 
				if(nfp > maxnp) 
				   cmterror("HcmtElement::initFEMstr: maxnp");
			}
		}
		else 
		{
			fp(nfp) = p(i); ++nfp;
			if(nfp > maxnp) 
				cmterror("HcmtElement::initFEMstr: maxnp");
		}
	}
	Ns = nfp-1;
	sbeg = Dvector(Ns+1);
	scen = Dvector(Ns+1);
	send = Dvector(Ns+1);
	sdsL = Dvector(Ns+1);
	sdsR = Dvector(Ns+1);
	for(int k=0; k<=Ns; ++k)
	{
		scen(k) = fp(k);
		if(k > 0) sbeg(k)  = fp(k-1);
		else      sbeg(k)  = -AWAY;
		if(k < Ns) send(k) = fp(k+1);
		else       send(k) = AWAY;
		sdsL(k) = scen(k)-sbeg(k);
		sdsR(k) = send(k)-scen(k);
	}
// fprintf(stderr, "\n # = %d\n", Ns+1);
// for(int k=0; k<=Ns; ++k)
// fprintf(stderr, "(%d) [ %g : %g : %g : %g : %g ]\n", 
// k, sbeg(k), sdsL(k), scen(k), sdsR(k), send(k));
	u = Cvector(Ns+1);
	u.init(CC0);
	return;
}

/* linear 1-D elements, triangle functions */ 
double HcmtElement::elf(int k, double s) const
{
	if(k>=1 && k<=Ns-1)
	{
		if(s <= sbeg(k)) return 0.0;
		if(s >= send(k)) return 0.0;
		if(s <= scen(k)) return (s-sbeg(k))/sdsL(k);
		return (send(k)-s)/sdsR(k);
	}
	if(k==0)
	{
		if(s <= scen(0)) return 1.0;
		if(s >= send(0)) return 0.0;
		return (send(0)-s)/sdsR(k);
	}
	if(k==Ns)
	{
		if(s >= scen(Ns)) return 1.0;
		if(s <= sbeg(Ns)) return 0.0;
		return (s-sbeg(Ns))/sdsL(k);
	}
	return 0.0;
}

/* ... and their derivatives */ 
double HcmtElement::d_elf(int k, double s) const
{
	if(k>=1 && k<=Ns-1)
	{
		if(s <= sbeg(k)) return 0.0;
		if(s >= send(k)) return 0.0;
		if(s <= scen(k)) return 1.0/sdsL(k);
		return -1.0/sdsR(k);
	}
	if(k==0)
	{
		if(s <= scen(0)) return 0.0;
		if(s >= send(0)) return 0.0;
		return -1.0/sdsR(k);
	}
	if(k==Ns)
	{
		if(s >= scen(Ns)) return 0.0;
		if(s <= sbeg(Ns)) return 0.0;
		return 1.0/sdsL(k);
	}
	return 0.0;
}

/* the amplitude function */
Complex HcmtElement::amp(double s) const
{
	Complex a = CC0;
	for(int k=0; k<=Ns; ++k) a += u(k)*elf(k, s);	
	return a;
}

/* amplitude function -> .xyf data file 
   foa: MOD, SQR, REP, IMP
   disp: output window on the element coordinate axis 
   np: number of output points
   ext0, ext1: filename id characters */
void HcmtElement::amp2file(Afo foa, Interval disp, int np, 
                           char ext0, char ext1) const
{
	if(np <= 0) cmterror("amp2file: np <= 0");
	char name[15] = "a______";
	char c0, c1, c2;
	hcmtbftchr(type, c0, c1, c2);
	name[1] = c0;
	name[2] = c1;
	name[3] = c2;
	name[4] = ext0;
	name[5] = ext1;
	name[6] = afochr(foa);
	double sa = disp.x0;
	double sb = disp.x1;

	switch(foa)
	{
	case ORG:
		fprintf(stderr, "   a_%c%c%c%c%c [%g, %g] ", 
		                c0, c1, c2, ext0, ext1, sa, sb);
		break;
	case MOD:
		fprintf(stderr, "   |a_%c%c%c%c%c| [%g, %g] ", 
		                c0, c1, c2, ext0, ext1, sa, sb);
		break;
	case SQR:
		fprintf(stderr, "   |a_%c%c%c%c%c|^2 [%g, %g] ", 
		                c0, c1, c2, ext0, ext1, sa, sb);
		break;
	case REP:
		fprintf(stderr, "   Re a_%c%c%c%c%c [%g, %g] ", 
		                c0, c1, c2, ext0, ext1, sa, sb);
		break;
	case IMP:
		fprintf(stderr, "   Im a_%c%c%c%c%c [%g, %g] ", 
		                c0, c1, c2, ext0, ext1, sa, sb);
		break;
	}

	Dvector f(np);
	Dvector s(np);
	if(np == 1) f(0) = realize(amp(0.5*(sa+sb)), foa); 
	else 
	{
		double d = (sb-sa)/((double) (np-1));
		for(int j=0; j<=np-1; ++j)  
		{
			s(j) = sa+((double) j)*d;
			f(j) = realize(amp(s(j)), foa);
		}
	}
	toxyf(name, s, f);
	return;
}
/* as before, with default parameters, absolute value only */
void HcmtElement::amp2file(char ext0, char ext1) const
{
	Interval disp;
	disp.x0 = s0-(sN-s0)/4.0;
	disp.x1 = sN+(sN-s0)/4.0;
	amp2file(MOD, disp, 1000, ext0, ext1);
	return;
}
/* as before, with default parameters, REP, IMP, MOD */
void HcmtElement::amp2files(char ext0, char ext1) const
{
	Interval disp;
	disp.x0 = s0-(sN-s0)/4.0;
	disp.x1 = sN+(sN-s0)/4.0;
	int np = 1000;
	char name[15] = "a______";
	char c0, c1, c2;
	hcmtbftchr(type, c0, c1, c2);
	name[1] = c0;
	name[2] = c1;
	name[3] = c2;
	name[4] = ext0;
	name[5] = ext1;
	double sa = disp.x0;
	double sb = disp.x1;
	fprintf(stderr, "a_%c%c%c%c%c [%g, %g]:\n", 
		                c0, c1, c2, ext0, ext1, sa, sb);
	Cvector f(np);
	Dvector s(np);
	if(np == 1) f(0) = amp(0.5*(sa+sb));
	else 
	{
		double d = (sb-sa)/((double) (np-1));
		for(int j=0; j<=np-1; ++j)  
		{
			s(j) = sa+((double) j)*d;
			f(j) = amp(s(j));
		}
	}
	fprintf(stderr, "   Re: ");
	name[6] = afochr(REP); toxyf(name, s, realize(f, REP));
	fprintf(stderr, "   Im: ");
	name[6] = afochr(IMP); toxyf(name, s, realize(f, IMP));
	fprintf(stderr, "  |.|: ");
	name[6] = afochr(MOD); toxyf(name, s, realize(f, MOD));
	return;
}

/* basis fields, elementwise, for use in the HCMT solver */
Complex HcmtElement::el_field(FKcp cp, int k, double x, double z) const
{
	double a, dxa, dza, dra, dsa;
	Complex e, f, fhx, fhz, fey, fex, fez, fhy;
	double dx, dz;
	double r, rq, knr;
	Complex feyr, dfeyr, ddfeyr, fhyr, dfhyr, ddfhyr;
	double s, xs, zs;
	Complex fEy0, fHx0, fHz0, dzEy0, dxEy0, dzHx0mdxHz0;
	Complex fHy0, fEx0, fEz0, dzHy0, dxHy0, dzEx0mdxEz0;
	double eps;
	double f1, f2;

	if(pol != TE) goto el_field_TM;

	switch(type)
	{
	case MHF: case MHB:
		a = elf(k, z);
		if(fabs(a) < 1.0e-10) return CC0; 
		e = expi(-d_beta*z);
		switch(cp)
		{
		case fcEy:	
			f = mode.cfield(EY, dir, x);
			return a*f*e;
			break;
		case fcHx:
			f = mode.cfield(HX, dir, x);
			return a*f*e;
			break;
		case fcHz:
			f = mode.cfield(HZ, dir, x);
			return a*f*e;
			break;
		case dzEy:
			f = mode.cfield(EY, dir, x);
			dza = d_elf(k, z);
			return (CCmI*d_beta*a+dza)*f*e;
			break;
		case dxEy:
			f = mode.cfield(HZ, dir, x);
			return CCmI*a*f*e/invommu0;
			break;
		case dzHxmdxHz:
			fhx = mode.cfield(HX, dir, x);
			fey = mode.cfield(EY, dir, x);
			dza = d_elf(k, z);
			return (CCmI*d_beta*a+dza)*fhx*e
			       -CCI*invommu0*a*(d_beta*d_beta
			                       -k0*k0*mode.wg.eps(x))
			       *fey*e;
			break;
		default: return CC0;
		}
		return CC0;
		break;

	case MVU: case MVD:
		a = elf(k, x);
		if(fabs(a) < 1.0e-10) return CC0; 
		e = expi(-d_beta*x);
		switch(cp)
		{
		case fcEy:	
			f = mode.vertfield(EY, dir, z);
			return a*f*e;
			break;
		case fcHx:
			f = mode.vertfield(HX, dir, z);
			return a*f*e;
			break;
		case fcHz:
			f = mode.vertfield(HZ, dir, z);
			return a*f*e;
			break;
		case dzEy:
			f = mode.vertfield(HX, dir, z);
			return CCI*a*f*e/invommu0;
			break;
		case dxEy:
			f = mode.vertfield(EY, dir, z);
			dxa = d_elf(k, x);
			return (CCmI*d_beta*a+dxa)*f*e;
			break;
		case dzHxmdxHz:
			fey = mode.vertfield(EY, dir, z);
			fhz = mode.vertfield(HZ, dir, z);
			dxa = d_elf(k, x);
			return CCmI*invommu0*a*(d_beta*d_beta
			                       -k0*k0*mode.wg.eps(z))
			       *fey*e-(CCmI*d_beta*a+dxa)*fhz*e;
			break;
		default: return CC0;
		}
		return CC0;
		break;

	case SRC: 
		dx = x-x0; dz = z-z0;
		rq = dx*dx+dz*dz; r = sqrt(rq);
		a = elf(k, r);
		if(fabs(a) < 1.0e-10) return CC0; 
		e = expi(-ordd*Complex(dx, dz).arg());
		knr = kn*r; if(knr <= 0.01) return CC0;
		  feyr = hankel_H_2(orda, knr);
		 dfeyr = d_hankel_H_2(orda, knr)*kn;
		ddfeyr = (ordd*ordd/rq-kqnq)*feyr-dfeyr/r;
		switch(cp)
		{
		case fcEy:	
			return a*feyr*e;
			break;
		case fcHx:
			return a*CCmI*invommu0
			       *(dfeyr*dz/r-CCI*ordd*feyr*dx/rq)*e;
			break;
		case fcHz:
			return a*CCI*invommu0
			       *(dfeyr*dx/r+CCI*ordd*feyr*dz/rq)*e;
			break;
		case dzEy:
			dra = d_elf(k, r);
			return ((dra*feyr+a*dfeyr)*dz/r
			        -CCI*ordd*a*feyr*dx/rq)*e;
			break;
		case dxEy:
			dra = d_elf(k, r);
			return ((dra*feyr+a*dfeyr)*dx/r
			        +CCI*ordd*a*feyr*dz/rq)*e;
			break;
		case dzHxmdxHz:
			dra = d_elf(k, r);
			return CCmI*invommu0*(dra*dfeyr
			           +a*(ddfeyr+dfeyr/r-ordd*ordd/rq*feyr))*e;
			break;
		default: return CC0;
		}
		return CC0;
		break;

	case GBM: 
		s = sal*(x-x0)+cal*(z-z0);
		a = elf(k, s);
		if(fabs(a) < 1.0e-10) return CC0; 
		dsa = d_elf(k, s);
		xs = cal*(x-x0)-sal*(z-z0);
		zs = s;
		switch(cp)
		{
		case fcEy:	
			fEy0 = gbm_phi(kn, width, xs, zs);
			return a*baB*fEy0;
			break;
		case fcHx: 
			fHx0 = CCmI*invommu0
			       *(gbm_dxphi(kn, width, xs, zs)*(-sal)
				+gbm_dzphi(kn, width, xs, zs)*cal);
			return a*baB*fHx0;
			break;
		case fcHz:
			fHz0 = CCI*invommu0
			       *(gbm_dxphi(kn, width, xs, zs)*cal
				+gbm_dzphi(kn, width, xs, zs)*sal);
			return a*baB*fHz0;
			break;
		case dzEy:
			fEy0 = gbm_phi(kn, width, xs, zs);
			dzEy0 = gbm_dxphi(kn, width, xs, zs)*(-sal)
			       +gbm_dzphi(kn, width, xs, zs)*cal;
			return baB*(dsa*cal*fEy0+a*dzEy0);
			break;
		case dxEy:
			fEy0 = gbm_phi(kn, width, xs, zs);
			dxEy0 = gbm_dxphi(kn, width, xs, zs)*cal
			       +gbm_dzphi(kn, width, xs, zs)*sal;
			return baB*(dsa*sal*fEy0+a*dxEy0);
			break;
		case dzHxmdxHz:
			fEy0 = gbm_phi(kn, width, xs, zs);
			fHx0 = CCmI*invommu0
			       *(gbm_dxphi(kn, width, xs, zs)*(-sal)
				+gbm_dzphi(kn, width, xs, zs)*cal);
			fHz0 = CCI*invommu0
			       *(gbm_dxphi(kn, width, xs, zs)*cal
				+gbm_dzphi(kn, width, xs, zs)*sal);
			return baB*(dsa*(cal*fHx0-sal*fHz0)
				  +a*CCI/invomep0*nb*nb*fEy0);
			break;
		default: return CC0;
		}
		return CC0;
		break;

	case RES: 
		xs = x-x0;
		zs = z-z0;
		switch(cp)
		{
		case fcEy:	
			f =    mode.field(EY, xs)*rmode.field(EY, zs)
			    - rmode.field(EY, xs)* mode.field(EY, zs);
			return f;
			break;
		case fcHx: 
			f =    mode.field(EY, xs)*rmode.field(HZ, zs)
			    - rmode.field(EY, xs)* mode.field(HZ, zs);
			return CCmI*f;
			break;
		case fcHz:
			f =    mode.field(HZ, xs)*rmode.field(EY, zs)
			    - rmode.field(HZ, xs)* mode.field(EY, zs);
			return CCI*f;
			break;
		case dzEy:
			f =    mode.field(EY, xs)*rmode.field(HZ, zs)
			    - rmode.field(EY, xs)* mode.field(HZ, zs);
			return f/invommu0;
			break;
		case dxEy:
			f =    mode.field(HZ, xs)*rmode.field(EY, zs)
			    - rmode.field(HZ, xs)* mode.field(EY, zs);
			return f/invommu0;
			break;
		case dzHxmdxHz:
			f = CC0;
			f1 = mode.field(EY, xs);
				eps = rmode.wg.eps(zs); 
			f2 = (rmode.betaq-k0*k0*eps)*rmode.field(EY, zs);
			f += f1*f2;
			f1 = rmode.field(EY, xs);
				eps = mode.wg.eps(zs); 
			f2 = (mode.betaq-k0*k0*eps)*mode.field(EY, zs);
			f -= f1*f2;
				eps = mode.wg.eps(xs); 
			f1 = (mode.betaq-k0*k0*eps)*mode.field(EY, xs);
			f2 = rmode.field(EY, zs);
			f += f1*f2;
				eps = rmode.wg.eps(xs); 
			f1 = (rmode.betaq-k0*k0*eps)*rmode.field(EY, xs);
			f2 = mode.field(EY, zs);
			f -= f1*f2;
			return CCmI*invommu0*f;
			break;

		default: return CC0;
		}
		return CC0;
		break;
	}
	return CC0;

	el_field_TM: ;;

	switch(type)
	{
	case MHF: case MHB:
		a = elf(k, z);
		if(fabs(a) < 1.0e-10) return CC0; 
		e = expi(-d_beta*z);
		switch(cp)
		{
		case fcHy:	
			f = mode.cfield(HY, dir, x);
			return a*f*e;
			break;
		case fcEx:
			f = mode.cfield(EX, dir, x);
			return a*f*e;
			break;
		case fcEz:
			f = mode.cfield(EZ, dir, x);
			return a*f*e;
			break;
		case dzHy:
			f = mode.cfield(HY, dir, x);
			dza = d_elf(k, z);
			return (CCmI*d_beta*a+dza)*f*e;
			break;
		case dxHy:
			f = mode.cfield(EZ, dir, x);
			return CCI*a*f*e/invomep0*mode.wg.eps(x);
			break;
		case dzExmdxEz:
			fex = mode.cfield(EX, dir, x);
			fhy = mode.cfield(HY, dir, x);
			dza = d_elf(k, z);
			eps = mode.wg.eps(x);
			return (CCmI*d_beta*a+dza)*fex*e
			       +CCI*invomep0*a/eps
			        *(d_beta*d_beta-k0*k0*eps)*fhy*e;
			break;
		default: return CC0;
		}
		return CC0;
		break;

	case MVU: case MVD:
		a = elf(k, x);
		if(fabs(a) < 1.0e-10) return CC0; 
		e = expi(-d_beta*x);
		switch(cp)
		{
		case fcHy:	
			f = mode.vertfield(HY, dir, z);
			return a*f*e;
			break;
		case fcEx:
			f = mode.vertfield(EX, dir, z);
			return a*f*e;
			break;
		case fcEz:
			f = mode.vertfield(EZ, dir, z);
			return a*f*e;
			break;
		case dzHy:
			f = mode.vertfield(EX, dir, z);
			return CCmI*a*f*e/invomep0*mode.wg.eps(z);
			break;
		case dxHy:
			f = mode.vertfield(HY, dir, z);
			dxa = d_elf(k, x);
			return (CCmI*d_beta*a+dxa)*f*e;
			break;
		case dzExmdxEz:
			fhy = mode.vertfield(HY, dir, z);
			fez = mode.vertfield(EZ, dir, z);
			dxa = d_elf(k, x);
			eps = mode.wg.eps(z);
			return CCI*invomep0*a/eps
			       *(d_beta*d_beta-k0*k0*eps)
			       *fhy*e-(CCmI*d_beta*a+dxa)*fez*e;
			break;
		default: return CC0;
		}
		return CC0;
		break;

	case SRC: 
		cmterror("HcmtElement::el_field: SRC, TM not yet implemented");
		return CC0;
		break;

	case GBM: 
		s = sal*(x-x0)+cal*(z-z0);
		a = elf(k, s);
		if(fabs(a) < 1.0e-10) return CC0; 
		dsa = d_elf(k, s);
		xs = cal*(x-x0)-sal*(z-z0);
		zs = s;
		switch(cp)
		{
		case fcHy:	
			fHy0 = gbm_phi(kn, width, xs, zs);
			return a*baB*fHy0;
			break;
		case fcEx: 
			fEx0 = CCI*invomep0/(nb*nb)
			       *(gbm_dxphi(kn, width, xs, zs)*(-sal)
				+gbm_dzphi(kn, width, xs, zs)*cal);
			return a*baB*fEx0;
			break;
		case fcEz:
			fEz0 = CCmI*invomep0/(nb*nb)
			       *(gbm_dxphi(kn, width, xs, zs)*cal
				+gbm_dzphi(kn, width, xs, zs)*sal);
			return a*baB*fEz0;
			break;
		case dzHy:
			fHy0 = gbm_phi(kn, width, xs, zs);
			dzHy0 = gbm_dxphi(kn, width, xs, zs)*(-sal)
			       +gbm_dzphi(kn, width, xs, zs)*cal;
			return baB*(dsa*cal*fHy0+a*dzHy0);
			break;
		case dxHy:
			fHy0 = gbm_phi(kn, width, xs, zs);
			dxHy0 = gbm_dxphi(kn, width, xs, zs)*cal
			       +gbm_dzphi(kn, width, xs, zs)*sal;
			return baB*(dsa*sal*fHy0+a*dxHy0);
			break;
		case dzExmdxEz:
			fHy0 = gbm_phi(kn, width, xs, zs);
			fEx0 = CCI*invomep0/(nb*nb)
			       *(gbm_dxphi(kn, width, xs, zs)*(-sal)
				+gbm_dzphi(kn, width, xs, zs)*cal);
			fEz0 = CCmI*invomep0/(nb*nb)
			       *(gbm_dxphi(kn, width, xs, zs)*cal
				+gbm_dzphi(kn, width, xs, zs)*sal);
			return baB*(dsa*(cal*fEx0-sal*fEz0)
				  +a*CCmI/invommu0*fHy0);
			break;
		default: return CC0;
		}
		return CC0;
		break;

	case RES: 
		cmterror("HcmtElement::el_field: RES, TM not yet implemented");
		return CC0;
		break;

	}
	return CC0;
}

/* basis fields, elementwise, for use in the HCMT solver, all components */
Cvector HcmtElement::el_field(int k, double x, double z) const
{
	Cvector f(12);
	f.init(CC0);
	double a, dza, dxa, dra;
	Complex e, fey, fhx, fhz, fhy, fex, fez;
	double dx, dz, r, knr, rq;
	Complex feyr, dfeyr, ddfeyr, fhyr, dfhyr, ddfhyr;
	double aB, dsaB;
	double s, xs, zs; 
	Complex phi, dxphi, dzphi;
	Complex fEy0, fHx0, fHz0, dzEy0, dxEy0, dzHx0mdxHz0;
	Complex fHy0, fEx0, fEz0, dzHy0, dxHy0, dzEx0mdxEz0;
	Complex ft, mfEx, mfEz, mfHx, mfHz, rfEx, rfEz, rfHx, rfHz;
	double eps;

	if(pol != TE) goto el_field_ac_TM;
	
	switch(type)
	{
	case MHF: case MHB:
		e = expi(-d_beta*z);
		a = elf(k, z);
		dza = d_elf(k, z);
		fey = mode.cfield(EY, dir, x);
		fhx = mode.cfield(HX, dir, x);
		fhz = mode.cfield(HZ, dir, x);
		f(fcEy) = a*fey*e;
		f(fcHx) = a*fhx*e;
		f(fcHz) = a*fhz*e;
		f(dzEy) = (CCmI*d_beta*a+dza)*fey*e;
		f(dxEy) = CCmI*a*fhz*e/invommu0;
		f(dzHxmdxHz) = (CCmI*d_beta*a+dza)*fhx*e
			      -CCI*invommu0*a*(d_beta*d_beta
			      -k0*k0*mode.wg.eps(x))*fey*e;
		return f;
		break;

	case MVU: case MVD:
		e = expi(-d_beta*x);
		a = elf(k, x);
		dxa = d_elf(k, x);
		fey = mode.vertfield(EY, dir, z);
		fhx = mode.vertfield(HX, dir, z);
		fhz = mode.vertfield(HZ, dir, z);
		f(fcEy) = a*fey*e;
		f(fcHx) = a*fhx*e;
		f(fcHz) = a*fhz*e;
		f(dzEy) = CCI*a*fhx*e/invommu0;
		f(dxEy) = (CCmI*d_beta*a+dxa)*fey*e;
		f(dzHxmdxHz) = CCmI*invommu0*a*(d_beta*d_beta
		               -k0*k0*mode.wg.eps(z))*fey*e
			       -(CCmI*d_beta*a+dxa)*fhz*e;
		return f;
		break;

	case SRC: 
		dx = x-x0; dz = z-z0;
		rq = dx*dx+dz*dz; r = sqrt(rq);
		knr = kn*r; if(knr <= 0.01) return f;
		e = expi(-ordd*Complex(dx, dz).arg());
		  feyr = hankel_H_2(orda, knr);
		 dfeyr = d_hankel_H_2(orda, knr)*kn;
		ddfeyr = (ordd*ordd/rq-kqnq)*feyr-dfeyr/r;
		a = elf(k, r);
		dra = d_elf(k, r);
		f(fcEy) = a*feyr*e;
		f(fcHx) = a*CCmI*invommu0*(dfeyr*dz/r-CCI*ordd*feyr*dx/rq)*e;
		f(fcHz) = a*CCI*invommu0*(dfeyr*dx/r+CCI*ordd*feyr*dz/rq)*e;
		f(dzEy) = ((dra*feyr+a*dfeyr)*dz/r-CCI*ordd*a*feyr*dx/rq)*e;
		f(dxEy) = ((dra*feyr+a*dfeyr)*dx/r+CCI*ordd*a*feyr*dz/rq)*e;
		f(dzHxmdxHz) = CCmI*invommu0*(dra*dfeyr
			     +a*(ddfeyr+dfeyr/r-ordd*ordd/rq*feyr))*e;
		return f;
		break;

	case GBM: 
		s = sal*(x-x0)+cal*(z-z0);
		aB = elf(k, s)*baB;
		dsaB = d_elf(k, s)*baB;
		xs = cal*(x-x0)-sal*(z-z0);
		zs = s;
		phi = gbm_phi(kn, width, xs, zs);
		dxphi = gbm_dxphi(kn, width, xs, zs);
		dzphi = gbm_dzphi(kn, width, xs, zs);
		fEy0 = phi;
		dzEy0 = dxphi*(-sal)+dzphi*cal;
		dxEy0 = dxphi*cal+dzphi*sal;
		fHx0 = CCmI*invommu0*dzEy0;
		fHz0 = CCI*invommu0*dxEy0;
		f(fcEy) = aB*fEy0;
		f(fcHx) = aB*fHx0;
		f(fcHz) = aB*fHz0;
		f(dzEy) = dsaB*cal*fEy0+aB*dzEy0;
		f(dxEy) = dsaB*sal*fEy0+aB*dxEy0;
		f(dzHxmdxHz) = dsaB*(cal*fHx0-sal*fHz0)
		               +aB*CCI/invomep0*nb*nb*fEy0;
		return f;
		break;

	case RES: 
		xs = x-x0;
		zs = z-z0;
		mfEx =  mode.field(EY, xs);
		mfEz =  mode.field(EY, zs);
		mfHx =  mode.field(HZ, xs);
		mfHz =  mode.field(HZ, zs);
		rfEx = rmode.field(EY, xs);
		rfEz = rmode.field(EY, zs);
		rfHx = rmode.field(HZ, xs);
		rfHz = rmode.field(HZ, zs);
		f(fcEy) = mfEx*rfEz-rfEx*mfEz;
		f(fcHx) = CCmI*(mfEx*rfHz-rfEx*mfHz);
		f(fcHz) = CCI*(mfHx*rfEz-rfHx*mfEz);
		f(dzEy) = (mfEx*rfHz-rfEx*mfHz)/invommu0;
		f(dxEy) = (mfHx*rfEz-rfHx*mfEz)/invommu0;
		ft = CC0;
		eps = rmode.wg.eps(zs); 
		ft += mfEx*(rmode.betaq-k0*k0*eps)*rfEz;
		eps = mode.wg.eps(zs); 
		ft -= rfEx*(mode.betaq-k0*k0*eps)*mfEz;
		eps = mode.wg.eps(xs); 
		ft += (mode.betaq-k0*k0*eps)*mfEx*rfEz;
		eps = rmode.wg.eps(xs); 
		ft -= (rmode.betaq-k0*k0*eps)*rfEx*mfEz;
		f(dzHxmdxHz) = CCmI*invommu0*ft;
		return f;
		break;
	}
	return f;

	el_field_ac_TM: ;;

	switch(type)
	{
	case MHF: case MHB:
		e = expi(-d_beta*z);
		a = elf(k, z);
		dza = d_elf(k, z);
		fhy = mode.cfield(HY, dir, x);
		fex = mode.cfield(EX, dir, x);
		fez = mode.cfield(EZ, dir, x);
		eps = mode.wg.eps(x);
		f(fcHy) = a*fhy*e;
		f(fcEx) = a*fex*e;
		f(fcEz) = a*fez*e;
		f(dzHy) = (CCmI*d_beta*a+dza)*fhy*e;
		f(dxHy) = CCI*a*fez*e*eps/invomep0;
		f(dzExmdxEz) = (CCmI*d_beta*a+dza)*fex*e
			      +CCI*invomep0/eps*a*(d_beta*d_beta
			      -k0*k0*eps)*fhy*e;
		return f;
		break;

	case MVU: case MVD:
		e = expi(-d_beta*x);
		a = elf(k, x);
		dxa = d_elf(k, x);
		fhy = mode.vertfield(HY, dir, z);
		fex = mode.vertfield(EX, dir, z);
		fez = mode.vertfield(EZ, dir, z);
		eps = mode.wg.eps(z);
		f(fcHy) = a*fhy*e;
		f(fcEx) = a*fex*e;
		f(fcEz) = a*fez*e;
		f(dzHy) = CCmI*a*fex*e*eps/invomep0;
		f(dxHy) = (CCmI*d_beta*a+dxa)*fhy*e;
		f(dzExmdxEz) = CCI*invomep0/eps*a*(d_beta*d_beta
		               -k0*k0*eps)*fhy*e
			       -(CCmI*d_beta*a+dxa)*fez*e;
		return f;
		break;

	case SRC: 
		cmterror("HcmtElement::el_field: SRC, TM not yet implemented");
		return f;
		break;

	case GBM: 
		s = sal*(x-x0)+cal*(z-z0);
		aB = elf(k, s)*baB;
		dsaB = d_elf(k, s)*baB;
		xs = cal*(x-x0)-sal*(z-z0);
		zs = s;
		phi = gbm_phi(kn, width, xs, zs);
		dxphi = gbm_dxphi(kn, width, xs, zs);
		dzphi = gbm_dzphi(kn, width, xs, zs);
		fHy0 = phi;
		dzHy0 = dxphi*(-sal)+dzphi*cal;
		dxHy0 = dxphi*cal+dzphi*sal;
		fEx0 = CCI*invomep0/(nb*nb)*dzHy0;
		fEz0 = CCmI*invomep0/(nb*nb)*dxHy0;
		f(fcHy) = aB*fHy0;
		f(fcEx) = aB*fEx0;
		f(fcEz) = aB*fEz0;
		f(dzHy) = dsaB*cal*fHy0+aB*dzHy0;
		f(dxHy) = dsaB*sal*fHy0+aB*dxHy0;
		f(dzExmdxEz) = dsaB*(cal*fEx0-sal*fEz0)
		               +aB*CCmI/invommu0*fHy0;
		return f;
		break;

	case RES: 
		cmterror("HcmtElement::el_field: RES, TM not yet implemented");
		return f;
		break;

	}
	return f;
}

/* prepare the element for the HCMT solver */
void HcmtElement::prepare(Interval cwx, Interval cwz)
{
	given = Ivector(Ns+1);
	given.init(NO);
	u.init(CC0);
	switch(type)
	{	
	case MHB: case MVD:
		u(Ns) = ain;
		given(Ns) = YES;
		break;
	case RES:
		break;
	default: 
		u(0) = ain;
		given(0) = YES;
		break;
	}
	nseg = Ivector(Ns+1);
	seg = new Isegment*[Ns+1];
	for(int k=0; k<=Ns; ++k)
	{
		seg[k] = new Isegment[MaxNumIsegs];
		nseg(k) = fillintsegs(k, seg[k], cwx, cwz);
	}
	return;
}

/* determine the segments for piecewise evaluation of the FEM integrals */
int HcmtElement::fillintsegs(int k, Isegment *lseg, Interval cwx, Interval cwz)
{
	int lnd = 0; 
	double cwx0 = cwx.x0;
	double cwx1 = cwx.x1;
	double cwz0 = cwz.x0;
	double cwz1 = cwz.x1;

	Isegment seg;
	double p0, p1;
	double ebeg, ecen, eend;

	switch(type)
	{
	case MHF: case MHB:
		p0 = mext.x0;
		p1 = mext.x1;
		if(p0<cwx0) p0 = cwx0;
		if(p1>cwx1) p1 = cwx1;
		ebeg = sbeg(k);
		ecen = scen(k);
		eend = send(k);
		if(k == 0)
		{
			seg.za   = cwz0;
			seg.zb   = ecen;
			seg.lbt  = CST; seg.lbcx = p0;
			seg.ubt  = CST; seg.ubcx = p1;
			lseg[lnd] = seg; ++lnd;
		}
		if(k > 0)
		{
			seg.za   = ebeg;
			seg.zb   = ecen;
			seg.lbt  = CST; seg.lbcx = p0;
			seg.ubt  = CST; seg.ubcx = p1;
			lseg[lnd] = seg; ++lnd;
		}
		if(k < Ns)
		{
			seg.za   = ecen;
			seg.zb   = eend;
			seg.lbt  = CST; seg.lbcx = p0;
			seg.ubt  = CST; seg.ubcx = p1;
			lseg[lnd] = seg; ++lnd;
		}
		if(k == Ns)
		{
			seg.za   = ecen;
			seg.zb   = cwz1;
			seg.lbt  = CST; seg.lbcx = p0;
			seg.ubt  = CST; seg.ubcx = p1;
			lseg[lnd] = seg; ++lnd;
		}
		break;

	case MVU: case MVD:
		p0 = mext.x0;
		p1 = mext.x1;
		if(p0<cwz0) p0 = cwz0;
		if(p1>cwz1) p1 = cwz1;
		ebeg = sbeg(k);
		ecen = scen(k);
		eend = send(k);
		if(k == 0)
		{
			seg.za   = p0;
			seg.zb   = p1;
			seg.lbt  = CST; seg.lbcx = cwx0;
			seg.ubt  = CST; seg.ubcx = ecen;
			lseg[lnd] = seg; ++lnd;
		}
		if(k > 0)
		{
			seg.za   = p0;
			seg.zb   = p1;
			seg.lbt  = CST; seg.lbcx = ebeg;
			seg.ubt  = CST; seg.ubcx = ecen;
			lseg[lnd] = seg; ++lnd;
		}
		if(k < Ns)
		{
			seg.za   = p0;
			seg.zb   = p1;
			seg.lbt  = CST; seg.lbcx = ecen;
			seg.ubt  = CST; seg.ubcx = eend;
			lseg[lnd] = seg; ++lnd;
		}
		if(k == Ns)
		{
			seg.za   = p0;
			seg.zb   = p1;
			seg.lbt  = CST; seg.lbcx = ecen;
			seg.ubt  = CST; seg.ubcx = cwx1;
			lseg[lnd] = seg; ++lnd;
		}
		break;

	case SRC:
		seg.za   = z0-scen(k);
		seg.zb   = z0-sbeg(k);
		seg.lbt  = CRV;
		seg.lbcx = x0;
		seg.lbcz = z0;
		seg.lbr  = scen(k);
		seg.lbsg = -1.0;
		seg.ubt  = CRV;
		seg.ubcx = x0;
		seg.ubcz = z0;
		seg.ubr  = scen(k);
		seg.ubsg =  1.0;
		lseg[lnd] = seg; ++lnd;

		seg.za   = z0-sbeg(k);
		seg.zb   = z0+sbeg(k);
		seg.lbt  = CRV;
		seg.lbcx = x0;
		seg.lbcz = z0;
		seg.lbr  = scen(k);
		seg.lbsg = -1.0;
		seg.ubt  = CRV;
		seg.ubcx = x0;
		seg.ubcz = z0;
		seg.ubr  = sbeg(k);
		seg.ubsg = -1.0;
		lseg[lnd] = seg; ++lnd;

		seg.za   = z0-sbeg(k);
		seg.zb   = z0+sbeg(k);
		seg.lbt  = CRV;
		seg.lbcx = x0;
		seg.lbcz = z0;
		seg.lbr  = sbeg(k);
		seg.lbsg =  1.0;
		seg.ubt  = CRV;
		seg.ubcx = x0;
		seg.ubcz = z0;
		seg.ubr  = scen(k);
		seg.ubsg =  1.0;
		lseg[lnd] = seg; ++lnd;

		seg.za   = z0+sbeg(k);
		seg.zb   = z0+scen(k);
		seg.lbt  = CRV;
		seg.lbcx = x0;
		seg.lbcz = z0;
		seg.lbr  = scen(k);
		seg.lbsg = -1.0;
		seg.ubt  = CRV;
		seg.ubcx = x0;
		seg.ubcz = z0;
		seg.ubr  = scen(k);
		seg.ubsg =  1.0;
		lseg[lnd] = seg; ++lnd;

		if(k < Ns)
		{
			seg.za   = z0-send(k);
			seg.zb   = z0-scen(k);
			seg.lbt  = CRV;
			seg.lbcx = x0;
			seg.lbcz = z0;
			seg.lbr  = send(k);
			seg.lbsg = -1.0;
			seg.ubt  = CRV;
			seg.ubcx = x0;
			seg.ubcz = z0;
			seg.ubr  = send(k);
			seg.ubsg =  1.0;
			lseg[lnd] = seg; ++lnd;

			seg.za   = z0-scen(k);
			seg.zb   = z0+scen(k);
			seg.lbt  = CRV;
			seg.lbcx = x0;
			seg.lbcz = z0;
			seg.lbr  = send(k);
			seg.lbsg = -1.0;
			seg.ubt  = CRV;
			seg.ubcx = x0;
			seg.ubcz = z0;
			seg.ubr  = scen(k);
			seg.ubsg = -1.0;
			lseg[lnd] = seg; ++lnd;

			seg.za   = z0-scen(k);
			seg.zb   = z0+scen(k);
			seg.lbt  = CRV;
			seg.lbcx = x0;
			seg.lbcz = z0;
			seg.lbr  = scen(k);
			seg.lbsg =  1.0;
			seg.ubt  = CRV;
			seg.ubcx = x0;
			seg.ubcz = z0;
			seg.ubr  = send(k);
			seg.ubsg =  1.0;
			lseg[lnd] = seg; ++lnd;

			seg.za   = z0+scen(k);
			seg.zb   = z0+send(k);
			seg.lbt  = CRV;
			seg.lbcx = x0;
			seg.lbcz = z0;
			seg.lbr  = send(k);
			seg.lbsg = -1.0;
			seg.ubt  = CRV;
			seg.ubcx = x0;
			seg.ubcz = z0;
			seg.ubr  = send(k);
			seg.ubsg =  1.0;
			lseg[lnd] = seg; ++lnd;
		}
		if(k == Ns)
		{
			seg.za   = cwz0;
			seg.zb   = z0-scen(k);
			seg.lbt  = CST; seg.lbcx = cwx0;
			seg.ubt  = CST; seg.ubcx = cwx1;
			lseg[lnd] = seg; ++lnd;

			seg.za   = z0-scen(k);
			seg.zb   = z0+scen(k);
			seg.lbt  = CST; 
			seg.lbcx = cwx0;
			seg.ubt  = CRV;
			seg.ubcx = x0;
			seg.ubcz = z0;
			seg.ubr  = scen(k);
			seg.ubsg = -1.0;
			lseg[lnd] = seg; ++lnd;

			seg.za   = z0-scen(k);
			seg.zb   = z0+scen(k);
			seg.lbt  = CRV;
			seg.lbcx = x0;
			seg.lbcz = z0;
			seg.lbr  = scen(k);
			seg.lbsg =  1.0;
			seg.ubt  = CST; 
			seg.ubcx = cwx1;
			lseg[lnd] = seg; ++lnd;

			seg.za   = z0+scen(k);
			seg.zb   = cwz1;
			seg.lbt  = CST; seg.lbcx = cwx0;
			seg.ubt  = CST; seg.ubcx = cwx1;
			lseg[lnd] = seg; ++lnd;
		}
		break;

	case GBM:
		ebeg = sbeg(k);
		ecen = scen(k);
		eend = send(k);
		seg.lbt = STL; seg.ubt = STL;
		seg.x0 = x0; seg.z0 = z0; seg.alpha = alpha;
		if(k == 0) seg.sa = 
		   s0-sqrt((cwx1-cwx0)*(cwx1-cwx0)+(cwz1-cwz0)*(cwz1-cwz0));
		else seg.sa = ebeg;
		     seg.sb = ecen;
		seg.set_za_zb_al(cwx, cwz);
		lseg[lnd] = seg; ++lnd;

		     seg.sa = ecen;
		if(k == Ns) seg.sb = 
		   sN+sqrt((cwx1-cwx0)*(cwx1-cwx0)+(cwz1-cwz0)*(cwz1-cwz0));
		else seg.sb = eend;
		seg.set_za_zb_al(cwx, cwz);
		lseg[lnd] = seg; ++lnd;
		break;

	case RES: 
		seg.za   = z0+mext.x0;
		seg.zb   = z0-width;
		seg.lbt  = CST; seg.lbcx = x0+mext.x0;
		seg.ubt  = CST; seg.ubcx = x0+mext.x1;
		lseg[lnd] = seg; ++lnd;

		seg.za   = z0-width;
		seg.zb   = z0+width;
		seg.lbt  = CST; seg.lbcx = x0+mext.x0;
		seg.ubt  = CST; seg.ubcx = x0-width;
		lseg[lnd] = seg; ++lnd;

		seg.za   = z0-width;
		seg.zb   = z0+width;
		seg.lbt  = CST; seg.lbcx = x0-width;
		seg.ubt  = CST; seg.ubcx = x0+width;
		lseg[lnd] = seg; ++lnd;

		seg.za   = z0-width;
		seg.zb   = z0+width;
		seg.lbt  = CST; seg.lbcx = x0+width;
		seg.ubt  = CST; seg.ubcx = x0+mext.x1;
		lseg[lnd] = seg; ++lnd;

		seg.za   = z0+width;
		seg.zb   = z0+mext.x1;
		seg.lbt  = CST; seg.lbcx = x0+mext.x0;
		seg.ubt  = CST; seg.ubcx = x0+mext.x1;
		lseg[lnd] = seg; ++lnd;

		// for(int i=0; i<=lnd-1; ++i) (lseg[i]).write(stderr);
		break;

	default: 
		break;
	}
	if(lnd >= MaxNumIsegs-1) 
		cmterror("HcmtElement::fillintsegs: MaxNumIsegs exceeded");
	return lnd;
}

/* polish the element, upon completed solver procedure */
void HcmtElement::polish()
{
	switch(type)
	{	
	case MHB: case MVD:
		aout = u(0);
		break;
	default: 
		aout = u(Ns);
		break;
	}
	for(int k=0; k<=Ns; ++k) delete[] seg[k];
	delete[] seg;
	return;
}

/* write element information to stderr */
void HcmtElement::info() const
{
	char c0, c1, c2; hcmtbftchr(type, c0, c1, c2);
	switch(type)
	{	
	case MHF: case MHB: case MVU: case MVD:
		fprintf(stderr, 
		        "%c%c%c T%c%c%c lambda=%g neff=%g |a_in|^2=%g",  
	                c0, c1, c2, polCHR(pol), 
		        dig10(mode.ord), dig1(mode.ord), 
		        2.0*PI/k0, mode.neff, ain.sqabs());
		break;
	case SRC:
		fprintf(stderr, 
		        "%c%c%c T%c ord=%d x0=%g z0=%g lambda=%g |a_in|^2=%g",
	                c0, c1, c2, polCHR(pol), ord, x0, z0,
		        2.0*PI/k0, ain.sqabs());
		break;
	case GBM:
		fprintf(stderr, 
		"%c%c%c T%c lambda=%g w=%g n=%g al=%g x0=%g z0=%g |a_in|^2=%g",
	          c0, c1, c2, polCHR(pol), 2.0*PI/k0, width, nb, alpha/PI*180.0,
		  x0, z0, ain.sqabs());
		break;
	case RES:
		fprintf(stderr, 
		"%c%c%c T%c lambda=%g w=%g x0=%g z0=%g",
	          c0, c1, c2, polCHR(pol), 2.0*PI/k0, width*2.0, x0, z0);
		break;
	}
	switch(type)
	{	
	case RES: 
		fprintf(stderr, "\n    Amp.\n");
		break;
	default: 
		fprintf(stderr, 
			"\n    FEM-disc.: [%g, %g] #%d\n", s0, sN, Ns+1);
		break;
	}
	return;
}

/* the optical field associated with the element, including FEM coefficients */
Complex HcmtElement::field(Fcomp cp, double x, double z) const
{
	Complex f = CC0;
	Complex v;
	FKcp c = fcomp2fkcp(cp);
	for(int k=0; k<=Ns; ++k)
	{
		v = u(k);	
		if(v.re != 0.0 || v.im != 0.0) f += v*el_field(c, k, x, z);
	}
	return f;
}

/* ------------------------------------------------------------------------
   container for the full hybrid CMT model, including the solver procedure 
   ------------------------------------------------------------------------ */

/* initialize */
HcmtField::HcmtField(SegWgStruct s, Polarization p, double wl,
                     Interval Cwx, Interval Cwz, int Nispwl)
{
	str = s;
	pol = p;
	lambda = wl;
	k0 = val_k0(lambda);
	invommu0 = val_invommu0(lambda);
	invomep0 = val_invomep0(lambda);
	nel = 0;
	evec = NULL;
	cwx = Cwx;
	cwz = Cwz;
	nispwl = Nispwl;
}

/* destroy */
HcmtField::~HcmtField()
{
	if(evec != NULL) delete[] evec;
        evec = NULL;
        nel = 0;
}

/* copy constructor */
HcmtField::HcmtField(const HcmtField& hc)
{
	nel = hc.nel;
	str = hc.str;
	pol = hc.pol;
	lambda = hc.lambda;
	k0 = hc.k0;
	invommu0 = hc.invommu0;
	invomep0 = hc.invomep0;
        evec = new HcmtElement[nel];
        HcmtElement* ap = hc.evec;
        HcmtElement* ep =    evec;
        for(int i=0; i<=nel-1; ++i) *ep++ = *ap++;
	cwx = hc.cwx;
	cwz = hc.cwz;
	nispwl = hc.nispwl;
}

/* assignment */
HcmtField& HcmtField::operator=(const HcmtField& hc)
{
        if(this != &hc)
        {
                if(evec != NULL) delete[] evec;
                nel = hc.nel;
		str = hc.str;
		pol = hc.pol;
		lambda = hc.lambda;
		k0 = hc.k0;
		invommu0 = hc.invommu0;
		invomep0 = hc.invomep0;
                evec = new HcmtElement[nel];
                HcmtElement *ap = hc.evec;
                HcmtElement *ep =    evec;
                for(int i=0; i<=nel-1; ++i) *ep++ = *ap++;
		cwx = hc.cwx;
		cwz = hc.cwz;
		nispwl = hc.nispwl;
        }
        return *this;
}

/* delete all field entries */
void HcmtField::clear()
{
        if(evec != NULL) delete[] evec;
        evec = NULL;
        nel = 0;
}

/* add a constituting field;
   return value: the access index of fe in (*this) */
int HcmtField::addcf(HcmtElement fe)
{
	if(fabs(fe.k0-k0)>1.0e-10 && fe.type != RES) 
		cmterror("HcmtField::addcf: wavelength mismatch");
	if(fe.pol != pol) cmterror("HcmtField::addcf: polarization mismatch");
	HcmtElement *avec;
        avec = new HcmtElement[nel+1];
        HcmtElement* ap = avec;
        HcmtElement* ep = evec;
        for(int i=0; i<=nel-1; ++i) *ap++ = *ep++;
        *ap = fe;
        if(evec != NULL) delete[] evec;
        evec = avec;
        ++nel;
        return nel-1;
}

/* add two reciprocal constituting fields, guided modes
   t: MHF for modes that travel forward / backward along z
      MVU for modes that travel upward / downward along x
   m: the mode object
   FEM discretization of the amplitude as a function of
   the x- or z-coordinate in [s_0, s_n], stepsize d_s, regular
   mif, mib (output): element indices of the of the forward/upwards
                      and backward/downwards traveling waves */
void HcmtField::addchannel(HcmtBft t, Mode m, 
                           double s_0, double s_n, double d_s,
                           int& mif, int& mib)
{
	HcmtElement f, b;
	switch(t)
	{	
	case MHF:
		f = HcmtElement(MHF, m, s_0, s_n, d_s);
		b = HcmtElement(MHB, m, s_0, s_n, d_s);
		break;
	case MVU:
		f = HcmtElement(MVU, m, s_0, s_n, d_s);
		b = HcmtElement(MVD, m, s_0, s_n, d_s);
		break;
	default: 
		cmterror("HcmtField, addchannel, type");
		break;
	}
	mif = addcf(f); 
	mib = addcf(b);
	(evec[mif]).recEli = mib;
	(evec[mib]).recEli = mif;
	return;
}

/* Variational approach: integration over products of elements */

/* integral kernel */
Cvector HcmtField::fkernel(int l, int m, double x, double z) const
{
	Cvector s(2); s.init(CC0);
	Cvector lf, mf;
	Complex ley, lhx, lhz, mey, mhx, mhz;
	Complex lhy, lex, lez, mhy, mex, mez;
	double e = str.eps(x, z);
	Complex inndep0(0.0, e/invomep0);
	Complex idmu0(0.0, 1.0/invommu0);

	if(cckernel == 1) goto cc_kernel;

	if(pol != TE) goto fkernel_TM;

	lf = (evec[U_bfi(l)]).el_field(U_eli(l), x, z);
	if(m == l) mf = lf;
	else       mf = (evec[U_bfi(m)]).el_field(U_eli(m), x, z);
	ley = lf(fcEy);
	lhx = lf(fcHx);
	lhz = lf(fcHz);
	mey = mf(fcEy);
	mhx = mf(fcHx);
	mhz = mf(fcHz);
	s(0) += ley * mf(dzHxmdxHz);
	s(0) -= lhx * mf(dzEy);
	s(0) += lhz * mf(dxEy);
	s(0) -= ley * mey*inndep0;
	s(0) += lhx * mhx*idmu0;
	s(0) += lhz * mhz*idmu0;

	s(1) += mey * lf(dzHxmdxHz);
	s(1) -= mhx * lf(dzEy);
	s(1) += mhz * lf(dxEy);
	s(1) -= mey * ley*inndep0;
	s(1) += mhx * lhx*idmu0;
	s(1) += mhz * lhz*idmu0;

	return s;	

	fkernel_TM: ;;

	lf = (evec[U_bfi(l)]).el_field(U_eli(l), x, z);
	if(m == l) mf = lf;
	else       mf = (evec[U_bfi(m)]).el_field(U_eli(m), x, z);
	lhy = lf(fcHy);
	lex = lf(fcEx);
	lez = lf(fcEz);
	mhy = mf(fcHy);
	mex = mf(fcEx);
	mez = mf(fcEz);
	s(0) += lhy * mf(dzExmdxEz);
	s(0) -= lex * mf(dzHy);
	s(0) += lez * mf(dxHy);
	s(0) += lhy * mhy*idmu0;
	s(0) -= lex * mex*inndep0;
	s(0) -= lez * mez*inndep0;

	s(1) += mhy * lf(dzExmdxEz);
	s(1) -= mex * lf(dzHy);
	s(1) += mez * lf(dxHy);
	s(1) += mhy * lhy*idmu0;
	s(1) -= mex * lex*inndep0;
	s(1) -= mez * lez*inndep0;

	return s;	

	cc_kernel: ;;

	if(pol != TE) goto cc_fkernel_TM;

	lf = (evec[U_bfi(l)]).el_field(U_eli(l), x, z);
	if(m == l) mf = lf;
	else       mf = (evec[U_bfi(m)]).el_field(U_eli(m), x, z);
	ley = lf(fcEy);
	lhx = lf(fcHx);
	lhz = lf(fcHz);
	mey = mf(fcEy);
	mhx = mf(fcHx);
	mhz = mf(fcHz);
	s(0) += ley.conj() * mf(dzHxmdxHz);
	s(0) += lhx.conj() * mf(dzEy);
	s(0) -= lhz.conj() * mf(dxEy);
	s(0) -= ley.conj() * mey*inndep0;
	s(0) -= lhx.conj() * mhx*idmu0;
	s(0) -= lhz.conj() * mhz*idmu0;

	s(1) += mey.conj() * lf(dzHxmdxHz);
	s(1) += mhx.conj() * lf(dzEy);
	s(1) -= mhz.conj() * lf(dxEy);
	s(1) -= mey.conj() * ley*inndep0;
	s(1) -= mhx.conj() * lhx*idmu0;
	s(1) -= mhz.conj() * lhz*idmu0;

	return s;	

	cc_fkernel_TM: ;;

	lf = (evec[U_bfi(l)]).el_field(U_eli(l), x, z);
	if(m == l) mf = lf;
	else       mf = (evec[U_bfi(m)]).el_field(U_eli(m), x, z);
	lhy = lf(fcHy);
	lex = lf(fcEx);
	lez = lf(fcEz);
	mhy = mf(fcHy);
	mex = mf(fcEx);
	mez = mf(fcEz);
	s(0) -= lhy.conj() * mf(dzExmdxEz);
	s(0) -= lex.conj() * mf(dzHy);
	s(0) += lez.conj() * mf(dxHy);
	s(0) -= lhy.conj() * mhy*idmu0;
	s(0) -= lex.conj() * mex*inndep0;
	s(0) -= lez.conj() * mez*inndep0;

	s(1) -= mhy.conj() * lf(dzExmdxEz);
	s(1) -= mex.conj() * lf(dzHy);
	s(1) += mez.conj() * lf(dxHy);
	s(1) -= mhy.conj() * lhy*idmu0;
	s(1) -= mex.conj() * lex*inndep0;
	s(1) -= mez.conj() * lez*inndep0;

	return s;	

}

/* integrate over x, one continuous piece */
Cvector HcmtField::fpintegx(int l, int m, double xa, double xb, double z) const
{
	double xr, xm, dx, x;
	static double xc[] = {0.0, 0.1488743389, 0.4333953941,
		              0.6794095682, 0.8650633666, 0.9739065285};
	static double wc[] = {0.0, 0.2955242247, 0.2692667193,
		              0.2190863625, 0.1494513491, 0.0666713443};
	Cvector sum(2); sum.init(CC0); 
	double a, b, step;
	int numx; 
	numx = (int) ceil((xb-xa)/lambda*nispwl);
	step = (xb-xa)/((double) numx);
	Cvector s, fval; 
	for(int i=0; i<=numx-1; ++i)
	{
		a  = xa+((double) i)*step;
		b  = a+step;
		xm = 0.5*(b+a);
		xr = 0.5*(b-a);
		s = Cvector(2); s.init(CC0);
		for(int j=1; j<=5; j++) 
		{
			dx = xr*xc[j];
			   x  = xm+dx;
			fval  = fkernel(l, m, x, z);
			   x  = xm-dx;
			fval.addeq(fkernel(l, m, x, z));
			s.addeq(mult(fval, wc[j]));
		}
		sum.addeq(mult(s, xr));
	}
	return sum;
}

/* integrate over x, piecewise over parts of the structure */
Cvector HcmtField::fintegx(int l, int m, double xa, double xb, double z) const
{
	Cvector sum(2); sum.init(CC0); 
	if(xb-xa < HDIST) return sum;
	Waveguide wg = str(str.segidx(z));
	double x0, x1;
	x0 = xa; x1 = xa;
	int li = wg.layeridx(x0+HDIST);
	Interval lay = wg.layer(li);
	while(x1 < xb-HDIST)
	{
		x1 = lay.x1;
		if(x1 > xb) x1 = xb;
		sum.addeq(fpintegx(l, m, x0, x1, z));
		x0 = x1;
		++li;
		lay = wg.layer(li);
	}
	return sum;
}

/* integrate over z, one continuous piece */
Cvector HcmtField::fpinteg(int l, int m, 
                           const Isegment& lseg, const Isegment& mseg, 
                           double za, double zb) const
{
	Cvector sum(2); sum.init(CC0); 
	double xa, xb, txa, txb;
	double zr, zm, dz, z;
	static double zc[] = {0.0, 0.1488743389, 0.4333953941,
		              0.6794095682, 0.8650633666, 0.9739065285};
	static double wc[] = {0.0, 0.2955242247, 0.2692667193,
		              0.2190863625, 0.1494513491, 0.0666713443};
	double a, b, step;
	int numz; 
	numz = (int) ceil((zb-za)/lambda*nispwl);
	step = (zb-za)/((double) numz);
	Cvector s, fval; 
	for(int i=0; i<=numz-1; ++i)
	{
		a  = za+((double) i)*step;
		b  = a+step;
		zm = 0.5*(b+a);
		zr = 0.5*(b-a);
		s = Cvector(2); s.init(CC0);
		for(int j=1; j<=5; j++) 
		{
			dz = zr*zc[j];

			z  = zm+dz;
			 xa = lseg.lbxpos(z);
			 xb = lseg.ubxpos(z);
			txa = mseg.lbxpos(z);
			txb = mseg.ubxpos(z);
			if(txa > xa) xa = txa;
			if(txb < xb) xb = txb;
		 	fval = fintegx(l, m, xa, xb, z);

			z  = zm-dz;
			 xa = lseg.lbxpos(z);
			 xb = lseg.ubxpos(z);
			txa = mseg.lbxpos(z);
			txb = mseg.ubxpos(z);
			if(txa > xa) xa = txa;
			if(txb < xb) xb = txb;
			fval.addeq(fintegx(l, m, xa, xb, z));
			s.addeq(mult(fval,wc[j]));
		}
		sum.addeq(mult(s,zr));
	}
	return sum;
}

/* HCMT system, functional kernel, 
   integrate over z, piecewise over parts of the structure */
Cvector HcmtField::finteg(int l, int m, 
                          const Isegment& lseg, const Isegment& mseg) const
{
	Cvector sum(2); sum.init(CC0); 
	double za = lseg.za;
	double zb = lseg.zb;
	if(mseg.za > za) za = mseg.za;
	if(mseg.zb < zb) zb = mseg.zb;
	if(zb-za < HDIST) return sum;
	double z0, z1;
	z0 = za; z1 = za;
	int si = str.segidx(z0+HDIST);
	Interval sg = str.segment(si);
	while(z1 < zb-HDIST)
	{
		z1 = sg.x1;
		if(z1 > zb) z1 = zb;
		sum.addeq(fpinteg(l, m, lseg, mseg, z0, z1));
		z0 = z1;
		++si;
		sg = str.segment(si);
	}
	return sum;
}

/* HCMT system, quadratic boundary terms */
Cvector HcmtField::btbeval(int l, int m) const
{
	Cvector b(2); b.init(CC0); 
	int lbfi = U_bfi(l);
	int mbfi = U_bfi(m);
	if(mbfi != (evec[lbfi]).recEli) return b;
	int leli = U_eli(l);
	int meli = U_eli(m);
	if(leli != meli) return b; 
	int lns = (evec[lbfi]).Ns;
	if(leli != 0 && leli != lns) return b; 
	Complex ov;
	switch((evec[lbfi]).type)
	{
		case MHF: case MHB: case MVU: case MVD:
			ov = -2.0*overlap_ncns((evec[lbfi]).mode, FORW,
			                      (evec[lbfi]).mode, FORW);
			b(0) = ov;
			b(1) = ov;
			return b;
			break;
		default: 
			cmterror("HcmtField::btbeval: type");
			break;
	}
	return b;
}

/* HCMT system, linear boundary terms, inhomogenities */
Complex HcmtField::btreval(int l) const
{
	int bfi = U_bfi(l);
	int ns = (evec[bfi]).Ns;
	int eli = U_eli(l);
	if(eli != 0 && eli != ns) return CC0; 
	Complex r = CC0; 
	switch((evec[bfi]).type)
	{
		case MHF: 
			if(eli == ns) 
			{
				int re = (evec[bfi]).recEli;
				Complex a = (evec[re]).ain;
				Complex ov = 
					overlap_ncns((evec[bfi]).mode, FORW,
					             (evec[bfi]).mode, FORW);
				return -8.0*a*ov;
			}
			return CC0;
			break;
		case MHB:
			if(eli == 0) 
			{
				int re = (evec[bfi]).recEli;
				Complex a = (evec[re]).ain;
				Complex ov = 
				        overlap_ncns((evec[bfi]).mode, FORW,
				                     (evec[bfi]).mode, FORW);
				return -8.0*a*ov;
			}
			return CC0;
			break;
		case MVU: 
			if(eli == ns) 
			{
				int re = (evec[bfi]).recEli;
				Complex a = (evec[re]).ain;
				Complex ov = 
				        overlap_ncns((evec[bfi]).mode, FORW,
				                     (evec[bfi]).mode, FORW);
				return -8.0*a*ov;
			}
			return CC0;
			break;
		case MVD:
			if(eli == 0) 
			{
				int re = (evec[bfi]).recEli;
				Complex a = (evec[re]).ain;
				Complex ov = 
				        overlap_ncns((evec[bfi]).mode, FORW,
				                     (evec[bfi]).mode, FORW);
				return -8.0*a*ov;
			}
			return CC0;
			break;
		default: 
			cmterror("HcmtField::btreval: type");
			break;
	}
	return r;
}

/* the HCMt solver, complex conjugate fields, Galerkin procedure */
void HcmtField::solve()
{
	fprintf(stderr, "\n");
	fprintf(stderr, "------------- HCMT ------------------------------------------------- '06 ---\n");
	fprintf(stderr, 
	        "T%c  x in (%g, %g)  z in (%g, %g)  nispwl: %d\n",
	        polCHR(pol), cwx.x0, cwx.x1, cwz.x0, cwz.x1, nispwl);
	fprintf(stderr, "------------- circuit ------------------------------------------------------\n");
	Circuit rc = str.circuit();
fprintf(stderr, "    Nx: %d\n", rc.nx);
fprintf(stderr, "    hx: ");
for(int j=0; j<=rc.nx; ++j) fprintf(stderr, "%6.10g  ", rc.hx(j));
fprintf(stderr, "\n");
fprintf(stderr, "    Nz: %d\n", rc.nz);
fprintf(stderr, "    hz: ");
for(int j=0; j<=rc.nz; ++j) fprintf(stderr, "%6.10g  ", rc.hz(j));
fprintf(stderr, "\n");
if(rc.special) fprintf(stderr, "   eps:\n");
else           fprintf(stderr, "     n:\n");
for(int i=rc.nx+1; i>=0; --i) 
{
fprintf(stderr,"layer %d:  ", i);
for(int j=0; j<=rc.nz+1; ++j) fprintf(stderr, "%6.10g  ", rc.n(i, j));
fprintf(stderr,"\n");
}
fprintf(stderr, "lambda: %.10g  k0: %g", rc.lambda, val_k0(rc.lambda));
if(rc.special) fprintf(stderr, "  (!)\n");
else           fprintf(stderr, "\n");
	fprintf(stderr, "------------- elements -----------------------------------------------------\n");
	for(int j=0; j<=nel-1; ++j) (evec[j]).info();
	fprintf(stderr, "----------------------------------------------------------------------------\n");
	
	NumU=0; for(int j=0; j<=nel-1; ++j) NumU += (evec[j]).u.nel;
	U_bfi = Ivector(NumU);
	U_eli = Ivector(NumU);
	U_val = Cvector(NumU);

	int u = 0; 
	int g = NumU-1;	
	for(int j=0; j<=nel-1; ++j)
	{
		(evec[j]).prepare(cwx, cwz);
		for(int k=0; k<=(evec[j]).Ns; ++k)
		{
			if((evec[j]).given(k)==NO)
			{
				U_bfi(u) = j;
				U_eli(u) = k;
				U_val(u) = (evec[j]).u(k);
				++u;
			}
			else
			{
				U_bfi(g) = j;
				U_eli(g) = k;
				U_val(g) = (evec[j]).u(k);
				--g;
			}
		}
		
	}
	if(u!=g+1) cmterror("HcmtField::solve: unknowns, numbering");

	g = NumU-u;
	// unknowns: u, indices 0 -> u-1 
	// given:    g, indices u -> NumU-1

	fprintf(stderr, "HybCMTsolver_Gal(%d, %du, %dg):\n", NumU, u, g);

	Cmatrix F(NumU, NumU);
	F.init(CC0);

	cckernel = 1;

	int lnd, mnd, lbfi, mbfi, leli, meli;
	for(int l=0; l<=NumU-1; ++l)
	{
		lbfi = U_bfi(l);
		leli = U_eli(l);
		lnd = (evec[lbfi]).nseg(leli);
		for(int m=l; m<=NumU-1; ++m)
		{
			mbfi = U_bfi(m);
			meli = U_eli(m);
			mnd = (evec[mbfi]).nseg(meli);
			Cvector mc(2); mc.init(CC0);
			for(int lr=0; lr<=lnd-1; ++lr)
			{
				for(int mr=0; mr<=mnd-1; ++mr)
				{
			   		mc.addeq(finteg(l, m, 
				                (evec[lbfi]).seg[leli][lr],
				                (evec[mbfi]).seg[meli][mr]));
				}
			}
			F(l, m) = mc(0);
			F(m, l) = mc(1);
		}
		fprintf(stderr, ".");
	}
	fprintf(stderr, "|");

	Cvector uv(u);
	Cvector gv(g);
	for(int i=0; i<=g-1; ++i) gv(i) = U_val(u+i);

	Cmatrix Fu, Fg, Fut, FutFu;
	Fu = F.submatrix(u+g, u, 0, 0);
	Fg = F.submatrix(u+g, g, 0, u);

	Fut = Fu;
	Fut.adjoint();
	FutFu = mult(Fut, Fu);
	fprintf(stderr, ".");

	Cvector rhs;
	rhs = mult(Fut, mult(Fg, gv));
	uv = FutFu.CDsolve(rhs);
	uv.multeq(-1.0);

	for(int i=0; i<=u-1; ++i) U_val(i) = uv(i);
	for(int r=0; r<=NumU-1; ++r) (evec[U_bfi(r)]).u(U_eli(r)) = U_val(r);
	for(int j=0; j<=nel-1; ++j) (evec[j]).polish();
	fprintf(stderr, " Ok.\n");
}


/* the HCMT solver, non complex conjugated fields,
                    variational scheme incl. boundary terms;
                !!! bidirectional versions of all fields required,
                <-> addchannel, field references */
void HcmtField::varsolve()
{
	fprintf(stderr, "\n");
	fprintf(stderr, "------------- variational HCMT ------------------------------------- '07 ---\n");
	fprintf(stderr, 
	        "T%c  x in (%g, %g)  z in (%g, %g)  nispwl: %d\n",
	        polCHR(pol), cwx.x0, cwx.x1, cwz.x0, cwz.x1, nispwl);
	fprintf(stderr, "------------- circuit ------------------------------------------------------\n");
	Circuit rc = str.circuit();
fprintf(stderr, "    Nx: %d\n", rc.nx);
fprintf(stderr, "    hx: ");
for(int j=0; j<=rc.nx; ++j) fprintf(stderr, "%6.10g  ", rc.hx(j));
fprintf(stderr, "\n");
fprintf(stderr, "    Nz: %d\n", rc.nz);
fprintf(stderr, "    hz: ");
for(int j=0; j<=rc.nz; ++j) fprintf(stderr, "%6.10g  ", rc.hz(j));
fprintf(stderr, "\n");
if(rc.special) fprintf(stderr, "   eps:\n");
else           fprintf(stderr, "     n:\n");
for(int i=rc.nx+1; i>=0; --i) 
{
fprintf(stderr,"layer %d:  ", i);
for(int j=0; j<=rc.nz+1; ++j) fprintf(stderr, "%6.10g  ", rc.n(i, j));
fprintf(stderr,"\n");
}
fprintf(stderr, "lambda: %.10g  k0: %g", rc.lambda, val_k0(rc.lambda));
if(rc.special) fprintf(stderr, "  (!)\n");
else           fprintf(stderr, "\n");
	fprintf(stderr, "------------- elements -----------------------------------------------------\n");
	for(int j=0; j<=nel-1; ++j) (evec[j]).info();
	fprintf(stderr, "----------------------------------------------------------------------------\n");
	
	NumU=0; for(int j=0; j<=nel-1; ++j) NumU += (evec[j]).u.nel;
	U_bfi = Ivector(NumU);
	U_eli = Ivector(NumU);
	U_val = Cvector(NumU);

	int u = 0; 
	int g = NumU-1;	
	for(int j=0; j<=nel-1; ++j)
	{
		(evec[j]).prepare(cwx, cwz);
		for(int k=0; k<=(evec[j]).Ns; ++k)
		{
			if((evec[j]).given(k)==NO)
			{
				U_bfi(u) = j;
				U_eli(u) = k;
				U_val(u) = (evec[j]).u(k);
				++u;
			}
			else
			{
				U_bfi(g) = j;
				U_eli(g) = k;
				U_val(g) = (evec[j]).u(k);
				--g;
			}
		}
		
	}
	if(u!=g+1) cmterror("HcmtField::solve: unknowns, numbering");

	g = NumU-u;
	// unknowns: u, indices 0 -> u-1 
	// given:    g, indices u -> NumU-1

	fprintf(stderr, "HybCMTsolver_var(%d, %du, %dg):\n", NumU, u, g);

	Cmatrix F(NumU, NumU);
	F.init(CC0);
	Cvector R(NumU);
	R.init(CC0);

	cckernel = 0;

	int lnd, mnd, lbfi, mbfi, leli, meli;
	for(int l=0; l<=NumU-1; ++l)
	{
		lbfi = U_bfi(l);
		leli = U_eli(l);
		lnd = (evec[lbfi]).nseg(leli);
		for(int m=l; m<=NumU-1; ++m)
		{
			mbfi = U_bfi(m);
			meli = U_eli(m);
			mnd = (evec[mbfi]).nseg(meli);
			Cvector mc(2); mc.init(CC0);
			for(int lr=0; lr<=lnd-1; ++lr)
			{
				for(int mr=0; mr<=mnd-1; ++mr)
				{
			   		mc.addeq(finteg(l, m, 
				                (evec[lbfi]).seg[leli][lr],
				                (evec[mbfi]).seg[meli][mr]));
				}
			}
			F(l, m) = mc(0);
			F(m, l) = mc(1);
			
			mc = btbeval(l, m);
			F(l, m) += mc(0);
			F(m, l) += mc(1);

		}
		fprintf(stderr, ".");
		R(l) = btreval(l);
	}
	fprintf(stderr, "|");

	Cvector uv(u);
        Cvector gv(g);
        for(int i=0; i<=g-1; ++i) gv(i) = U_val(u+i);

	Cmatrix Ft, FpFt;
	Ft = F; Ft.transpose();
	FpFt = add(F, Ft);

	Cmatrix Mu, Mg, Mut, MutMu;
	Mu = FpFt.submatrix(u+g, u, 0, 0);
	Mg = FpFt.submatrix(u+g, g, 0, u);

	Mut = Mu;
	Mut.adjoint();
	MutMu = mult(Mut, Mu);
	fprintf(stderr, ".");

	Cvector rhs;
	rhs = mult(Mut, sub(R, mult(Mg, gv)));
	uv = MutMu.CDsolve(rhs);

	fprintf(stderr, ".");

	for(int i=0; i<=u-1; ++i) U_val(i) = uv(i);
	for(int r=0; r<=NumU-1; ++r) (evec[U_bfi(r)]).u(U_eli(r)) = U_val(r);
	for(int j=0; j<=nel-1; ++j) (evec[j]).polish();
	fprintf(stderr, " Ok.\n");
}


/* the resulting field */
Complex HcmtField::field(Fcomp cp, double x, double z) const
{
	Complex f;
	for(int m=0; m<=nel-1; ++m) f += (evec[m]).field(cp, x, z);
	return f;
}

/* values on a rectangular mesh */
Cmatrix HcmtField::field(Fcomp cp, Interval wx, int npx, 
                                   Interval wz, int npz) const
{
	Cmatrix f(npx, npz);
	double dx = (wx.x1-wx.x0)/((double)(npx-1));
	double dz = (wz.x1-wz.x0)/((double)(npz-1));
	double x, z;
	z = wz.x0;
	for(int j=0; j<=npz-1; ++j)
	{
		x = wx.x0;
		for(int i=0; i<=npx-1; ++i) 
		{ 
			f(i, j) = field(cp, x, z); 
			x += dx;
		}
		z += dz;
	}
	return f;
}

/* multiply the entire field by a phase factor exp(i phi),
   the internal representaion is modified accordingly */
void HcmtField::adjustphase(double phi)
{
	Complex a;
	a = expi(phi);
	for(int m=0; m<=nel-1; ++m) (evec[m]).u.multeq(a);
	return;
}

/* adjust the global phase, such that a plot(cp, ORG) of the physical
   basic field component (cp = EY for TE, cp = HY for TM) exhibits the
   maximum field at position (x, z) */
void HcmtField::adjustphase(double x, double z)
{
	Fcomp cp = principalcomp(pol);
	adjustphase(-field(cp, x, z).arg());
	return;
}

/* adjust the global phase, such that a plot(cp, ORG) of the physical
   basic field component (cp = EY for TE, cp = HY for TM) exhibits an 
   overall field maximum (-> time snapshot of an extremal state  
   in case of a configuration with partially standing waves)   
   ... determine the maximum on a regular mesh of numx * mumz points
       on the window given by xbeg, xend, zbeg, zend */ 
void HcmtField::adjustphase(double xbeg, double xend, double zbeg, double zend,
                            int numx, int numz)
{
	Fcomp cp = principalcomp(pol);
	double x, z;
	double xs, zs;
	xs = (xend-xbeg)/((double) numx);
	zs = (zend-zbeg)/((double) numz);
	x = xbeg;
	double xm = 0.0, zm = 0.0, maxf = 0.0;
	double f;
	for(int xi=0; xi <=numx; ++xi)
	{
		z = zbeg;
		for(int zi=0; zi <=numz; ++zi)
		{
			f = field(cp, x, z).sqabs();
			if(f > maxf) { xm=x; zm=z; maxf=f; }
			z += zs;
		}
		x += xs;
	}
	adjustphase(-field(cp, xm, zm).arg());
	return;
}

/* overlap at position z between the HCMT field and
   mode m, traveling in direction d along the z-axis 
   coarse approximation for fields with pronounced discontinuities;
   the routines assume continuous fields with continuous derivatives */
Complex HcmtField::ovlkernel_x(const Mode& m, Propdir d, 
                               double x, double z) const
{
	Complex k = CC0;
	k += m.cfield(EX, d, x).conj()*field(HY, x, z);
	k += m.cfield(HY, d, x).conj()*field(EX, x, z);
	k -= m.cfield(EY, d, x).conj()*field(HX, x, z);
	k -= m.cfield(HX, d, x).conj()*field(EY, x, z);
	return k;
}
Complex HcmtField::overlap_x(const Mode& m, Propdir d, double z) const
{
	double xr, xm, dx, x;
	static double xc[] = {0.0, 0.1488743389, 0.4333953941,
		              0.6794095682, 0.8650633666, 0.9739065285};
	static double wc[] = {0.0, 0.2955242247, 0.2692667193,
		              0.2190863625, 0.1494513491, 0.0666713443};
	Complex sum = CC0; 
	double a, b, step;
	int numx; 
	Interval ext;
	ext = m.extent(MCROP);
	double xa = ext.x0;
	double xb = ext.x1;
	numx = (int) (ceil((xb-xa)/lambda*nispwl)*10.0);
	step = (xb-xa)/((double) numx);
	Complex s, fval; 
	for(int i=0; i<=numx-1; ++i)
	{
		a  = xa+((double) i)*step;
		b  = a+step;
		xm = 0.5*(b+a);
		xr = 0.5*(b-a);
		s  = CC0;
		for(int j=1; j<=5; j++) 
		{
			dx = xr*xc[j];
			   x  = xm+dx;
			fval  = ovlkernel_x(m, d, x, z);
			   x  = xm-dx;
			fval += ovlkernel_x(m, d, x, z);
			s += wc[j]*fval;
		}
		sum += s*xr;
	}
	return sum/4.0;
}

/* overlap at position x between the HCMT field and
   mode m, traveling in direction d along the x-axis; 
   coarse approximation for fields with pronounced discontinuities,
   the routines assume continuous fields with continuous derivatives */
Complex HcmtField::ovlkernel_z(const Mode& m, Propdir d, 
                               double x, double z) const
{
	Complex k = CC0;
	k += m.vertfield(EY, d, z).conj()*field(HZ, x, z);
	k += m.vertfield(HZ, d, z).conj()*field(EY, x, z);
	k -= m.vertfield(EZ, d, z).conj()*field(HY, x, z);
	k -= m.vertfield(HY, d, z).conj()*field(EZ, x, z);
	return k;
}
Complex HcmtField::overlap_z(const Mode& m, Propdir d, double x) const
{
	double zr, zm, dz, z;
	static double zc[] = {0.0, 0.1488743389, 0.4333953941,
		              0.6794095682, 0.8650633666, 0.9739065285};
	static double wc[] = {0.0, 0.2955242247, 0.2692667193,
		              0.2190863625, 0.1494513491, 0.0666713443};
	Complex sum = CC0; 
	double a, b, step;
	int numz; 
	Interval ext;
	ext = m.extent(MCROP);
	double za = ext.x0;
	double zb = ext.x1;
	numz = (int) (ceil((zb-za)/lambda*nispwl)*10.0);
	step = (zb-za)/((double) numz);
	Complex s, mf, bf, fval; 
	for(int i=0; i<=numz-1; ++i)
	{
		a  = za+((double) i)*step;
		b  = a+step;
		zm = 0.5*(b+a);
		zr = 0.5*(b-a);
		s  = CC0;
		for(int j=1; j<=5; j++) 
		{
			dz = zr*zc[j];
			   z  = zm+dz;
			fval  = ovlkernel_z(m, d, x, z);
			   z  = zm-dz;
			fval += ovlkernel_z(m, d, x, z);
			s += wc[j]*fval;
		}
		sum += s*zr;
	}
	return sum/4.0;
}

/* - Output to MATLAB .m files ---------------------------------------- */

/* mode interference plots, image of component cp
   cp: one of EX, EY, EZ, HX, HY, HZ, SX, SY, SZ
   foa: MOD, SQR, REP, IMP, ORG = REP
   xbeg, xend, zbeg, zend: x resp. z extensions of the plot window
   npx, npz: number of plot points in the x and z directions
   ext0, ext1: filename id characters for the m.file */
void HcmtField::plot(Fcomp cp, Afo foa,
                     double xbeg, double xend, double zbeg, double zend, 
                     int npx, int npz, char ext0, char ext1) const
{
	FILE *dat;
	char name[13] = "pl_____I.m";
	name[2] = afochr(foa);
        name[3] = fldchr(cp);
        name[4] = cpchr(cp);      
	name[5] = ext0;
	name[6] = ext1;
	fprintf(stderr, "plot([%g, %g] x [%g, %g]) >> %s\n", 
	                xbeg, xend, zbeg, zend, name);
	dat = fopen(name, "w+");
	mlout_title(dat, name, "Interference field");
	mlout_gengeoxz(dat, str, xbeg, xend, zbeg, zend);
	mlout_meshxz(dat, xbeg, xend, npx, zbeg, zend, npz);
	Cmatrix cfld = field(cp, Interval(xbeg, xend), npx, 
	                         Interval(zbeg, zend), npz);
	Dmatrix fld = realize(cfld, foa); 
	mlout_fld(dat, npx, npz, cp, fld);
	name[8] = 0; 
	char desc[10];
	afocpdesc(foa, cp, desc);
	mlout_genimage(cp, foa, name, desc, dat); 
	if(foa == MOD || foa == SQR) mlout_lincolormap(dat);
	else                         mlout_magcolormap(dat);
	mlout_print(dat, name, 'e'); 
	fclose(dat);
	return;
}

/* export full field data into a viewer m-file
   xbeg, xend, zbeg, zend: x resp. z extensions of the plot window
   npx, npz: number of plot points in the x and z directions
   ext0, ext1: filename id characters */
void HcmtField::viewer(double xbeg, double xend, double zbeg, double zend,
                       int npx, int npz, char ext0, char ext1) const
{
	FILE *dat;
	char name[13] = "fld__A.m";
	name[3] = ext0;
	name[4] = ext1;
	fprintf(stderr, 
	   "viewer([%g (%d) %g] x [%g (%d) %g]) >> %s\n", 
	   xbeg, npx, xend, zbeg, npz, zend, name);
	dat = fopen(name, "w+");
	name[6] = 0; 
	mlout_viewertop(dat, name, pol, lambda);
	mlout_gengeoxz(dat, str, xbeg, xend, zbeg, zend);
	mlout_meshxz(dat, xbeg, xend, npx, zbeg, zend, npz);
	Cmatrix f;
	Fcomp cp;
	if(pol == TE)
	{
		cp = EX;
		mlout_0fld(dat, cp);
		mlout_fldtore(dat, cp);
		mlout_0fld(dat, cp);
		mlout_fldtoim(dat, cp);
		cp = EY;
		f = field(cp, Interval(xbeg, xend), npx, 
			      Interval(zbeg, zend), npz); 
		mlout_fld(dat, npx, npz, cp, f.re());
		mlout_fldtore(dat, cp);
		mlout_fld(dat, npx, npz, cp, f.im());
		mlout_fldtoim(dat, cp);
		cp = EZ;
		mlout_0fld(dat, cp);
		mlout_fldtore(dat, cp);
		mlout_0fld(dat, cp);
		mlout_fldtoim(dat, cp);
		cp = HX;
		f = field(cp, Interval(xbeg, xend), npx, 
			      Interval(zbeg, zend), npz); 
		mlout_fld(dat, npx, npz, cp, f.re());
		mlout_fldtore(dat, cp);
		mlout_fld(dat, npx, npz, cp, f.im());
		mlout_fldtoim(dat, cp);
		cp = HY;
		mlout_0fld(dat, cp);
		mlout_fldtore(dat, cp);
		mlout_0fld(dat, cp);
		mlout_fldtoim(dat, cp);
		cp = HZ;
		f = field(cp, Interval(xbeg, xend), npx, 
			      Interval(zbeg, zend), npz); 
		mlout_fld(dat, npx, npz, cp, f.re());
		mlout_fldtore(dat, cp);
		mlout_fld(dat, npx, npz, cp, f.im());
		mlout_fldtoim(dat, cp);
	}
	else 	
	{
		cp = EX;
		f = field(cp, Interval(xbeg, xend), npx, 
			      Interval(zbeg, zend), npz); 
		mlout_fld(dat, npx, npz, cp, f.re());
		mlout_fldtore(dat, cp);
		mlout_fld(dat, npx, npz, cp, f.im());
		mlout_fldtoim(dat, cp);
		cp = EY;
		mlout_0fld(dat, cp);
		mlout_fldtore(dat, cp);
		mlout_0fld(dat, cp);
		mlout_fldtoim(dat, cp);
		cp = EZ;
		f = field(cp, Interval(xbeg, xend), npx, 
			      Interval(zbeg, zend), npz); 
		mlout_fld(dat, npx, npz, cp, f.re());
		mlout_fldtore(dat, cp);
		mlout_fld(dat, npx, npz, cp, f.im());
		mlout_fldtoim(dat, cp);
		cp = HX;
		mlout_0fld(dat, cp);
		mlout_fldtore(dat, cp);
		mlout_0fld(dat, cp);
		mlout_fldtoim(dat, cp);
		cp = HY;
		f = field(cp, Interval(xbeg, xend), npx, 
			      Interval(zbeg, zend), npz); 
		mlout_fld(dat, npx, npz, cp, f.re());
		mlout_fldtore(dat, cp);
		mlout_fld(dat, npx, npz, cp, f.im());
		mlout_fldtoim(dat, cp);
		cp = HZ;
		mlout_0fld(dat, cp);
		mlout_fldtore(dat, cp);
		mlout_0fld(dat, cp);
		mlout_fldtoim(dat, cp);
	}

	Dmatrix n(npx, npz);
	double dx = (xend-xbeg)/((double)(npx-1));
	double dz = (zend-zbeg)/((double)(npz-1));
	double x, z;
	z = zbeg;
	for(int j=0; j<=npz-1; ++j)
	{
		x = xbeg;
		for(int i=0; i<=npx-1; ++i) { n(i, j) = str.n(x, z); x += dx; }
		z += dz;
	}
	mlout_n(dat, npx, npz, n);
	mlout_fldviewer(dat, name);
	fclose(dat);
	return;
}

/* ------------------------------------------------------------------------   
   -                                                                      -
   ------------------------------------------------------------------------ */

/* 
 * conventional coupled mode theory, 
 * codirectional guided wave propagation along parallel waveguide cores
 */

/* minimum distance between boundaries to be considered separated  */
#define HDIST 1.0e-8

/* subtract the permittivity profile in waveguide wp from that in wu  
   the PERMITTIVITY difference is returned in the Dmatrix n of wd */
#define MAXNUMBD 100
Waveguide permdifference(Waveguide wu, Waveguide wp)
{
	Waveguide wd;

	double x;
	double p, u;
	int i, ip, iu, id;
	Dvector th(MAXNUMBD);
	Interval r;
	int l;

	iu = 0; ip = 0; id = 0;
	while((iu < wu.nx+1 || ip < wp.nx+1) && id < MAXNUMBD-1) 
	{
		u = wu.layer(iu).x1;
		p = wp.layer(ip).x1;
		if(fabs(u-p) < HDIST) { x = u; ++ip; ++iu; }
		else
		{
			if(u < p) { x = u; ++iu; }
			else      { x = p; ++ip; }
		}
		th(id) = x; 
		++id;
	}
	if(id>=MAXNUMBD-1) cmterror("MAXNUMBD exceeded");
	--id; 
	if(id<=-1) cmterror("empty structures (x)");
	wd.nx = id; 
	wd.hx = Dvector(id+1);
	for(i=0; i<=id; ++i) wd.hx(i) = th(i);

	wd.n = Dvector(wd.nx+2);
	for(l=0; l<=wd.nx+1; ++l)
	{
			r = wd.layer(l); 
			x = 0.5*(r.x0+r.x1);
			u = wu.eps(x);
			p = wp.eps(x);
			wd.n(l) = u-p; 	
	}

	wd.lambda = wu.lambda;
	wd.special = 1;
	return wd;
}

/* setup coupling matrices */
void CMTmats(ModeArray& umode,     // modes to be coupled
	     Waveguide cpwg,       // the entire coupler structure
	     Dmatrix& cmtS,        // output: power coupling matrix
	     Dmatrix& cmtBK)       // output: coupling coefficients 
{
	int n;
	n = umode.num;
	Waveguide wd;
	Dmatrix s(n, n);
	Dmatrix k(n, n);
	Dmatrix tmp(n, n);
	Dvector p(n);
	Dvector b(n);
	Dmatrix a(n, n);
	int i, j, l;
	
	double wl;
	Polarization pl;
	Mode modei;
	Mode modej;

	Interval r;

	if(n<=1) cmterror("Grrr: n");
	modei = umode(0);
	pl = modei.pol;
	wl = modei.wg.lambda;
	if(cpwg.bdmatch(modei.wg) != 0) cmterror("wg.hx, wg.hy");
	p(0) = modei.power();
	b(0) = modei.beta;
	for(i=1; i<=n-1; ++i)
	{
		modei = umode(i);
		if(modei.pol != pl) cmterror("pol");
		if(modei.wg.lambda != wl) cmterror("lambda");
		if(cpwg.bdmatch(modei.wg) != 0) cmterror("wg.hx");
		p(i) = modei.power(); 
		b(i) = modei.beta; 
	}

	r = Interval(-AWAY, AWAY);
	for(i=0; i<=n-1; ++i)
	{
		modei = umode(i);
		for(j=0; j<=n-1; ++j)
		{
			if(i==j) tmp(i,j) = p(i);
			else     tmp(i,j) = 0.5*
				(modei.integrate(EX, umode(j), HY, r)
				-modei.integrate(EY, umode(j), HX, r));	
		}
	}
	for(i=0; i<=n-1; ++i)
	{
		for(j=0; j<=n-1; ++j)
		{
			s(i,j) = 0.5*(tmp(i,j)+tmp(j,i))/sqrt(p(i)*p(j));
		}
	}
			
	for(i=0; i<=n-1; ++i)
	{
		modei = umode(i);
		wd = permdifference(cpwg, modei.wg);
		for(j=0; j<=n-1; ++j) 
		{
			modej = umode(j);
			tmp(i,j) = 0.0;
			for(l=0; l<=wd.nx+1; ++l)
			{
				if(fabs(wd.n(l)) > 1.0e-10)
				{
					r = wd.layer(l);
					tmp(i,j) += wd.n(l)*(
				modei.integrate(EX, modej, EX, r)
			      + modei.integrate(EY, modej, EY, r)
			      + modei.integrate(EZ, modej, EZ, r));
				}
			}
		}
	}
	for(i=0; i<=n-1; ++i)
	{
		for(j=0; j<=n-1; ++j) 
		{
			k(i,j) = 1.0/val_invomep0(wl)
			         /4.0/sqrt(p(i)*p(j))
				 *0.5*(tmp(i,j)+tmp(j,i));
			k(i,j) += s(i,j)
			          *0.5*(b(i) + b(j));
		}
	}

	cmtS  = s;
	cmtBK = k; 
	return;
}

/* Coupled mode theory:
   setup coupling matrices, calculate supermode propagation constants
   and normalized amplitude vectors */
void CMTsetup(ModeArray& umode,     // modes to be coupled
	      Waveguide cpwg,       // the entire coupler structure
	      Dmatrix& sigma,       // output: power coupling matrix
	      Dvector& smpc,        // output: supermode propagation constants
	      Dmatrix& smav)        // output: supermode amplitude vectors 
{
	int n;
	n = umode.num;
	Dmatrix s(n, n);
	Dmatrix k(n, n);
	Dmatrix a(n, n);
	Dvector b(n);

	fprintf(stderr, "* CMT setup (%d) - ", n);

	CMTmats(umode, cpwg, s, k);

	solvegeneralEVproblem(k, s, b, a);

	sigma = s;	
	smpc = b; 
	smav = a;

	fprintf(stderr, "OK.\n");

	return; 
}


/* coupled mode transfer matrix */
Cmatrix CMTtrafm(double len,     // length of the coupling segment
                                 // as output from CMTsetup:
                 Dmatrix& sigma, // power coupling matrix
                 Dvector& smpc,  // supermode propagation constants
                 Dmatrix& smav)  // supermode amplitude vectors
{
	int n;
	n = sigma.r;

	Dvector pow(n);
        for(int k=0; k<=n-1; ++k)
		pow(k) = scalp(smav.col(k), mult(sigma, smav.col(k)));

	Cmatrix t(n, n);
	Complex efac;
	Dmatrix a, at;
	t.init(CC0);
	for(int s=0; s<=n-1; ++s) 
	{
		a = smav.submatrix(n, 1, 0, s);
		at = a;
		at.transpose();
		efac = expi(-smpc(s)*len);
		t = add(t, mult(mult(a, at), efac/pow(s)));
	}
	t = mult(t, sigma);
	return t;
}
                                   
