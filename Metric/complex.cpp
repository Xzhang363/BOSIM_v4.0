/*
 * METRIC --- Mode expansion modeling in integrated optics / photonics
 * http://metric.computational-photonics.eu/ 
 */

/* 
 * complex.cpp
 * Handling complex numbers 
 */

#include<math.h>
#include<stdio.h>
#include<stdlib.h>
#include"inout.h"
#include"complex.h"

/* error message */
void complexerror(const char *m)
{
	fprintf(stderr, "\ncomplex: %s.\n", m);
	exit(1);
}

/* argument, range [0, 2 PI] */
double Complex::arg() const
{	
	if(im == 0.0)
	{
		if(re >= 0.0) return 0.0;
		return M_PI;
	}
	if(re == 0.0)
	{
		if(im >= 0.0) return M_PI_2;
		return 1.5*M_PI;
	}
	if(im > 0.0 && re > 0.0) return atan(im/re);
	if(im > 0.0 && re < 0.0) return M_PI-atan(fabs(im/re));
	if(im < 0.0 && re < 0.0) return M_PI+atan(fabs(im/re));
	if(im < 0.0 && re > 0.0) return 2.0*M_PI-atan(fabs(im/re));
	return 0.0;
}

/* argument, range [-PI, PI] */
double Complex::args() const
{	
	if(im == 0.0)
	{
		if(re >= 0.0) return 0.0;
		return M_PI;
	}
	if(re == 0.0)
	{
		if(im >= 0.0) return M_PI_2;
		return -M_PI_2;
	}
	if(im > 0.0 && re > 0.0) return atan(im/re);
	if(im > 0.0 && re < 0.0) return M_PI-atan(fabs(im/re));
	if(im < 0.0 && re < 0.0) return -M_PI+atan(fabs(im/re));
	if(im < 0.0 && re > 0.0) return -atan(fabs(im/re));
	return 0.0;
}

/* output to FILE dat */
void Complex::write(FILE *dat) const
{
	if(dat == stderr || dat == stdout)
	{
		fprintf(dat, "%g + i %g\n", re, im);
	}
	else
	{
		fputdouble(re, dat);
		fputdouble(im, dat);
	}
	return;
}

/* input from FILE dat */
void Complex::read(FILE *dat)
{
	if(dat == stderr || dat == stdout)
	{
		complexerror("Complex: read");
	}
	else
	{
		re = fgetdouble(dat);
		im = fgetdouble(dat);
	}
	return;
}

/* ------------------------------------------------------------------------- */

/* squareroot 
   s = 0: sqrt(|c|)*exp(i arg(c)/2),      positive squareroot for real c 
   s = 1: sqrt(|c|)*exp(i arg(c)/2 + pi), negative squareroot for real c */
Complex sqrt(const Complex& c, int s)
{
	Complex z;
	double r, phi = 0.0;
	r = sqrt(c.abs());
	if( s <= 0) phi = c.arg()/2.0; 
	else        phi = c.arg()/2.0+M_PI;
	z = expi(phi)*r;
	return z;
}
Complex sqrt_pos(const Complex& c) 
{ 
	return sqrt(c, 0);
}
Complex sqrt_neg(const Complex& c) 
{ 
	return sqrt(c, 1);
}
