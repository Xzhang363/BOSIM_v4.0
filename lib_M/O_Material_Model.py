#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        O_Material_Model.py 
#*                   
#* File Developer:   Xuanqi Chen (HKUST) 
#*                   
#* Software:         BOSIM Basic Optical Switch Integration Model 
#* Software Version: 4.0 
#* Author:           Xuanqi Chen (HKUST),  Jiang Xu (HKUST(GZ)) 
#*                   
#* Past Members:     Xianqing Zhang (HKUST(GZ)), Yuxiang Fu (HKUST), Yi-Shing Chang (Intel), Jun Feng (HKUST), Jiaxu Zhang (HKUST), Shixi Chen (HKUST)
#*                   
#* Website:          https://personal.hkust-gz.edu.cn/jiangxu/BOSIM.html
#*                   
#* The copyright information of this software can be found in the file COPYRIGHT. 
#*
#**************************************************************************************************/
# encoding: utf-8

# encoding: utf-8

# encoding: utf-8
# 1.55um
# Δn = Δn_e + Δn_h = −[8.8 × 10^-22 × Δn_e + 8.5 × 10^-18 × (Δn_h)^0.8 ]
# Δα = Δα_e + Δα_h = 8.5 × 10^-18 × Δn_e + 6.0 × 10^-18 × Δn_h

# 1.3um
# Δn = Δn_e + Δn_h = −[6.2 × 10^-22 × Δn_e + 6.0 × 10^-18 × (Δn_h)^0.8]
# Δα = Δα_e + Δα_h = 6.0 × 10^-18 × Δn_e + 4.0 × 10^-18 × Δn_h

# Electrooptical effects in silicon; Soref, R. & Bennett, B. Electrooptical effects in silicon. IEEE J. Quant. Electron.

from schematic import plotshow

import numpy as np
# chromatic dispersion
labelftsize=24
tickftsize=22

q = 1.6E-19                 #C
# n0=
# epsilon0=
# mass_e=
# mass_h=

n0=3.45
epsilon0=11.7*8.8542E-14    # permitivity, F/m= C^2/(N*m)/m

m0=9.109E-31            #kg
# mass_er=0.26          #kg, electron effective mass, from paper
# mass_hr=0.39          #kg, hole effective mass,

# mass_er=0.3           #kg, electron effective mass, from paper
# mass_hr=0.4           #kg, hole effective mass,

# mass_er=0.3             #kg, electron effective mass, from paper
mass_er=0.3             #kg, electron effective mass, from paper
# mass_hr=0.74            #kg, hole effective mass,       ?? too big, check later
mass_hr=0.39            #kg, hole effective mass,       ?? too big, check later

mass_e=mass_er*m0
mass_h=mass_hr*m0

c=3.0E14                    #um/s

# mu0=4.0E-9*np.pi          # this is permeability
# mu_e=1450                   # cm^2/Vs, 300K
mu_e=405                     # cm^2/Vs, 300K, @1.5*10^17
mu_h=355                    # cm^2/Vs

# gamma=1.729e15
# gamma=5.729e15
gamma=0

def sigma_func_bck(lam):
    sigma_ne=-q**2/(2.0*n0*epsilon0*mass_e)*1.0E6*1.0/((2.*np.pi*c/lam)**2+ gamma**2);
    sigma_nh=-q**2/(2.0*n0*epsilon0*mass_h)*1.0E6*1.0/((2.*np.pi*c/lam)**2+ gamma**2);

    sigma_ae=q**2/(2.0*n0*epsilon0*mass_e)*1.0E6*(gamma/(2*np.pi*c/lam))/((2.*np.pi*c/lam)**2+ gamma**2);
    sigma_ah=q**2/(2.0*n0*epsilon0*mass_h)*1.0E6*(gamma/(2*np.pi*c/lam))/((2.*np.pi*c/lam)**2+ gamma**2);

    # print("%.4g"%sigma_ne)
    # print("%.4g"%sigma_nh)
    # print("%.4g"%sigma_ae)
    # print("%.4g"%sigma_ah)

    # print("\n")
    return sigma_ne

# free-carrier dispersion
def sigma_func(lam):
    sigma_ne=-(q*lam)**2/(8.0* ((np.pi*c)**2) * n0*epsilon0*mass_e)*1.0E5           # cm^3
    # sigma_nh=-(q*lam)**2/(8.0* ((np.pi*c)**2) * n0*epsilon0*mass_h)*1.0E5
    sigma_nh=-(q*lam)**2/(8.0* ((np.pi*c)**2) * n0*epsilon0*mass_h)*1.252*1.0E9           # 10^-18 * (delta_n_h)^0.2

    # sigma_ae=(q*lam)**2/(4.0* ((np.pi*c)**2) * n0* epsilon0*mass_e)* 1.0E14 * (q/(c*mass_h*mu_e))            # cm^-1
    sigma_ae=(q*lam)**2/(4.0* ((np.pi*c)**2) * n0* epsilon0*mass_e)* 1.0E14 * (q/(c*mass_e*mu_e))            # cm^-1
    sigma_ah=(q*lam)**2/(4.0* ((np.pi*c)**2) * n0* epsilon0*mass_h)* 1.0E14 * (q/(c*mass_h*mu_h))

    # print("%.4g"%(2*q/(c*mass_e*mu_e)))

    # print("%.4g"%sigma_ne)
    # print("%.4g"%sigma_nh)

    # print("%.4g"%sigma_ae)
    # print("%.4g"%sigma_ah)

    # print("\n")
    return sigma_ne, sigma_nh, sigma_ae, sigma_ah


def plotplasma(lamlist):
    sigma_ne=[]
    sigma_nh=[]
    sigma_ae=[]
    sigma_ah=[]
    for ii in range(0,len(lamlist)):
        sigma_ne_t, sigma_nh_t, sigma_ae_t, sigma_ah_t = sigma_func(lamlist[ii])
        sigma_ne.append(sigma_ne_t)
        sigma_nh.append(sigma_nh_t)
        sigma_ae.append(sigma_ae_t)
        sigma_ah.append(sigma_ah_t)

    ## init =======================
    import matplotlib.pyplot as plt

    # fig, (ax1, ax2) = plt.subplots(2,1,sharex=True)
    # fig = plt.figure(figsize=(8, 3), dpi=80)
    # fig = plt.figure(figsize=(8, 4))
    fig, ax = plt.subplots(figsize=(8, 4))

    fig.text(0.03, 0.5, 'Coefficient', ha='center', va='center', rotation='vertical',fontsize=labelftsize, fontweight='bold')
    ax.set_xlabel("Wavelength (nm)",fontsize=labelftsize,fontweight='bold')

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # ax.xaxis.set_visible(False)

    ax.tick_params(labeltop='off',labelsize=tickftsize)  # don't put tick labels at the top
    # ax.tick_params(labelbottom='off',labelsize=tickftsize)  # don't put tick labels at the top

    kwargs={'color':"C2",'linewidth':8.0}
    ax.plot(1E3*lamlist,sigma_ne,label="$\sigma_{ne}$",**kwargs)

    kwargs.update(color="C3")  # switch to the bottom axes
    ax.plot(1E3*lamlist,sigma_nh,label="$\sigma_{nh}$",**kwargs)

    kwargs.update(color="C1")  # switch to the bottom axes
    ax.plot(1E3*lamlist,sigma_ae,label="$\sigma_{ae}$",**kwargs)

    kwargs.update(color="C4")  # switch to the bottom axes
    ax.plot(1E3*lamlist,sigma_ah,label="$\sigma_{ah}$",**kwargs)

    # plt.legend(bbox_to_anchor=(-1.2, 1.2,2.2,.1), loc=0, ncol=3, mode="expand", borderaxespad=0.,fontsize=labelftsize-2, frameon=False)
    # ax.legend(bbox_to_anchor=(-1.0, 1.2,2.2,.1), loc=0, ncol=4, mode="expand", borderaxespad=0.,fontsize=labelftsize-2, frameon=False)
    # ax.set_ylim(-1E-17,1E-17)
    # ax.set_xlim(1100,1610)

    # ax.plot([1500,1500],[-1.0E-17,1.0E-17])

    # ax.legend(ncol=1, fontsize=labelftsize-4, loc="upper left") #mode="expand"
    # ax.legend(ncol=1, fontsize=labelftsize-4, loc="best") #mode="expand"
    ax.legend(ncol=1, fontsize=labelftsize-4, loc="upper right") #mode="expand"

    ax.set_yticks([-1E-17,-0.5E-17,0,0.5E-17,1E-17])
    # ax2.set_yticks([1.43,1.45])
    # ax2.set_ylim(1.42,1.46)

    plt.show()
# chromatic dispersion
def neffsi_func(lam):
    A=[10.67087,-37.10820]
    lami=[0.3045744,611.2222]
    neffs=0             # squre of neff
    for ii in range(0,len(A)):
        neffs=neffs+A[ii]/(1-(lami[ii]/lam)**2)
    return np.sqrt(neffs)


# https://refractiveindex.info/?shelf=main&book=SiO2&page=Malitson
def neffsio2_func(lam):
    A=[0.6961663,0.4079426,0.8974794]
    lami=[0.0684043,0.1162414,9.896161]
    neffs=1
    for ii in range(0,len(A)):
        neffs=neffs+A[ii]/(1-(lami[ii]/lam)**2)
    return np.sqrt(neffs)


def plotchormatic(lamlist):
    neffsi=[]
    neffsio2=[]
    for ii in range(0,len(lamlist)):
        neffsi.append(neffsi_func(lamlist[ii]))
        neffsio2.append(neffsio2_func(lamlist[ii]))

    ## init =======================
    import matplotlib.pyplot as plt
    from matplotlib import gridspec
    # fig, (ax1, ax2) = plt.subplots(2,1,sharex=True)
    # fig = plt.figure(figsize=(8, 3), dpi=80)
    fig = plt.figure(figsize=(8, 4))
    gs = gridspec.GridSpec(2, 1, height_ratios=[2, 1],hspace=0.1)       # width_ratios
    ax1=plt.subplot(gs[0])
    ax2=plt.subplot(gs[1])
    # fig.set_size_inches(12,6)

    # fig.text(0.02, 0.5, 'Refractive index', ha='center', va='center', rotation='vertical',fontsize=labelftsize, fontweight='bold')
    fig.text(0.03, 0.5, 'Refractive index', ha='center', va='center', rotation='vertical',fontsize=labelftsize, fontweight='bold')
    # ax.set_ylabel("refractive index $n$")
    ax2.set_xlabel("Wavelength (nm)",fontsize=labelftsize,fontweight='bold')

    kwargs_si={'color':"C2",'linewidth':8.0}
    lns1=ax1.plot(1E3*lamlist,neffsi,label="$Si$",**kwargs_si)

    kwargs_si={'color':"C1",'linewidth':8.0}
    lns2=ax2.plot(1E3*lamlist,neffsio2,label="$SiO_2$",**kwargs_si)

    lns = lns1 +lns2
    labs = [l.get_label() for l in lns]
    ax1.legend(lns, labs, fontsize=labelftsize-4, loc="upper right")

    # hide the spines between ax and ax2
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.spines['bottom'].set_visible(False)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)

    # ax1.xaxis.tick_top()
    ax1.xaxis.set_visible(False)
    ax1.tick_params(labeltop='off',labelsize=tickftsize)  # don't put tick labels at the top
    ax1.tick_params(labelbottom='off',labelsize=tickftsize)  # don't put tick labels at the top
    ax2.xaxis.tick_bottom()
    ax2.tick_params(labeltop='off',labelsize=tickftsize)  # don't put tick labels at the top

    ax1.set_yticks([1.43,1.45,3.33,3.35,3.37])
    ax2.set_yticks([1.43,1.45])
    ax1.set_ylim(3.32,3.38)
    ax2.set_ylim(1.42,1.46)

    d = .015  # how big to make the diagonal lines in axes coordinates
    # arguments to pass to plot, just so we don't keep repeating them
    kwargs = dict(transform=ax1.transAxes, color='k', clip_on=False,linewidth=3.0)
    ax1.plot((-d, +d), (-d, +d), **kwargs)        # top-left diagonal
    # ax1.plot((1 - d, 1 + d), (-d, +d), **kwargs)  # top-right diagonal

    kwargs.update(transform=ax2.transAxes)  # switch to the bottom axes
    ax2.plot((-d, +d), (1 - d, 1 + d), **kwargs)  # bottom-left diagonal
    # ax2.plot((1 - d, 1 + d), (1 - d, 1 + d), **kwargs)  # bottom-right diagonal

    # plotshow(title="Material")
    plt.show()
    # plt.savefig("temp.pdf",bbox_inches="tight")
    return neffsi,neffsio2

if __name__=="__main__":
    print("1.55um Result")
    sigma_ne=sigma_func(1.55)
    print("1.3um Result")
    sigma_ne=sigma_func(1.3)
    plotplasma(np.linspace(1.2,1.6,100))
    # print("1.55um Result")
    # sigma_ne, sigma_nh, sigma_ae, sigma_ah=sigma_func(1.55)
    # print("1.3um Result")
    # sigma_ne, sigma_nh, sigma_ae, sigma_ah=sigma_func(1.3)


    # neffsi,neffsio2=plotchormatic(np.linspace(1.2,1.6,100))

    # print(neffsi)
    # print(neffsio2)

