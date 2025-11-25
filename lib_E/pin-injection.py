#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        pin-injection.py 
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

'''
===================================
3D wireframe plots in one direction
===================================

Demonstrates that setting rstride or cstride to 0 causes wires to not be
generated in the corresponding direction.
'''
from subprocess import call

from mpl_toolkits.mplot3d import axes3d

import matplotlib.pyplot as plt
from matplotlib import cm
import numpy as np

## ====================================
# Carrier Injection
## ====================================

## ====================================
# Global Variables
## ====================================
# abrupt silicion-PIN
# N_A=3.0*1.0E18
N_A=1.0*1.0E18
N_I=1.0E16      # assume n
N_D=1.0E19

q=1.6E-19
ni=1.0E10

epsilon=11.7*8.854E-14       # check     silicon relative permitivity 11.7
Vt=0.0259       # kT/q

Dp= 9.0        # um^2/us
Dn= 4.0
tau=1.0       # us
Lp= np.sqrt(Dp*tau) #sqrt(Dp taup), um
Ln= np.sqrt(Dn*tau)

d=1     # i area range

Da=2*(Dn*Dp)/(Dn+Dp)
# La=np.sqrt(2 * Lp**2  * Ln**2 / (Lp**2  + Ln**2))
La=np.sqrt(Da*tau)
# print("La is ",La)

V_M=2 * Vt * (d/La)**2
# V_M=2 * 1 * 2**3
# print("V_M is ",V_M)
N_scan = 100        # scan dot number

# ============================
# Function
# ============================
def W_func(V,na,nd):
    phi_bi=Vt*np.log(na*nd/1.0E20)

    phi=phi_bi-V       #0.0259V
    phi=phi.clip(min=0)         # set negtive number to zero

    N=na*nd/(na+nd)
    W=np.sqrt(2*epsilon*phi/(q*N))*1.0E6      # unit: um
    W_Dp=nd* W/(na+nd)
    W_Dn=na* W/(na+nd)
    # print(W,W_Dp,W_Dn)
    return W_Dp, W_Dn

def N_carrier_density(V):       # center at IN interrupt plain, N direction is postive direction
    n0=N_D
    p0=ni**2/n0
    [W_Dp, W_Dn]=W_func(V,N_I,N_D)

    x=np.linspace(0,2,N_scan)

    p=p0 * (np.exp(V/Vt)-1) * np.exp(-(x-W_Dn)/Lp) + p0
    p=p.clip(min=0)         # set negtive number to zero, couldn't have negtive concentration, check later

    n= [n0 if xx>=W_Dn else 0 for xx in x ]
    return p.tolist(),n,x

def P_carrier_density(V):       # center at PI interrupt plain, P direction is postive direction
    p0=N_A                  # Approximation: thermal exitation for all doping atoms
    n0= ni**2/p0
    [W_Dp, W_Dn]=W_func(V,N_A,N_I)

    x=np.linspace(0,2,N_scan)

    n=n0* np.dot( (np.exp(V/Vt)-1) , np.exp(-(x-W_Dp)/Ln) ) + n0

    n=n.clip(min=0)         # set negtive number to zero, couldn't have negtive concentration, check later
    # p= [p0 if x>W_Dp else 0]
    # p= [p0 if xx>W_Dp else 0 for xx in x ]
    p= [p0 if xx>=W_Dp else 0 for xx in x ]

    # print(type(p), type(n.tolist())) return p,n.tolist(),x           # n is numpy.ndarry, convert to list, like p
    return p,n.tolist(),x

def F_func(d,La,V_M,Vt):
    k=d/La
    F=k*np.tanh(k)/np.sqrt(1-0.25* (np.tanh(k)**4)) * np.exp(-V_M/Vt)
    return F

# def J_T_func(d,La,V_M,Vt):
def J_T_func(V):
    J_T = 2*q * Da * ni / d * F_func(d,La,V_M,Vt) * np.exp(V/(2*Vt))
    return J_T

def I_carrier_density(V):
    x=np.linspace(-d/2,d/2,N_scan)
    n= tau * J_T_func(V) / (2*q*La) * ( np.cosh(x/La) / np.sinh(d/(2*La)) - np.sinh(x/La) / (2*np.cosh(d/(2*La))))
    p=n
    return p.tolist(),n.tolist(),x

# ============================
# Plot Function
# ============================

def plot2dlog(p,n,x):
    fig, ax = plt.subplots()
    line1, = ax.semilogy(x, p,  linewidth=2,color="C1", label='hole density')
    line2, = ax.semilogy(x, n, color="C0", label='electron density')
    ax.legend(loc='upper right')
    plt.show()
    return


def plot2d(p,n,x):
    fig, ax = plt.subplots()

    # dashes=[10,5,N_scan,5]
    line1, = ax.plot(x, p,  linewidth=2,color="C1", label='hole density')

    # line1.set_dashes(dashes)
    # dashes=[30, 5, 10, 5],
    line2, = ax.plot(x, n, color="C0", label='electron density')

    ax.legend(loc='upper right')

    plt.show()
    return

def plot3d_minority(x,V,minority):
    # fig, ax = plt.subplots(1, 1, figsize=(8, 6), subplot_kw={'projection': '3d'})
    fig = plt.figure()
    ax = fig.gca(projection='3d')

    # plt.xlabel("",fontsize=14,color='red')
    # plt.ylabel("voltage",fontsize=14,color='red')

    # ax.set_title("Carrier Injection\n")
    ax.set_xlabel('\ndistance ($\mu m$)',linespacing=3.1)
    ax.set_ylabel('\nvoltage ($V$)',linespacing=3.1)
    ax.set_zlabel('\ncarrier density ($cm^{-3}$)', linespacing=3.1)

    # ax.set_zscale('log')
    # ax.zaxis.set_scale('log')
    # x=np.concatenate((-x[::-1], x[::]), axis=0)

    # plot3d_line(x,V,minority,ax,**kwargs)

    minority=np.asarray(minority)

    kwargs={'color':'C0', 'label':"electron"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(-x[0][::-1]-d/2,V,minority[:,0:N_scan],ax,**kwargs)

    kwargs={'color':'C1'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[1][::],V,minority[:,N_scan:2*N_scan],ax,**kwargs)

    kwargs={'color':'C0'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[1][::],V,minority[:,N_scan:2*N_scan],ax,**kwargs)

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[2][::]+d/2,V,minority[:,2*N_scan:3*N_scan],ax,**kwargs)
    # kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)

    ax.view_init(elev=52., azim=-64)
    ax.legend(loc="upper right",bbox_to_anchor=(0.9,0.95))

    # draw dash line
    kwargs={'color':'grey'}           # colormap: <https://matplotlib.org/users/colors.html>
    plot3d_auline(x,V,1.1*minority.max(),ax,**kwargs)

    # ax.set_zlim(0, 1.1*minority.max())

    # plt.show()

    # save and show===========
    plt.savefig('temp.pdf')
    call(["zathura",'temp.pdf'])

    return

def plot3d(x,V,p,n):
    # init===========
    # fig, [ax1, ax2, ax3] = plt.subplots(1, 3, figsize=(24, 6), subplot_kw={'projection': '3d'})
    # fig, ax = plt.subplots(1, 1, figsize=(8, 6), subplot_kw={'projection': '3d'})

    fig = plt.figure()
    ax = fig.gca(projection='3d')

    # plt.xlabel("",fontsize=14,color='red')
    # plt.ylabel("voltage",fontsize=14,color='red')

    # ax.set_title("Carrier Injection\n")
    ax.set_xlabel('\ndistance ($\mu m$)',linespacing=3.1)
    ax.set_ylabel('\nvoltage ($V$)',linespacing=3.1)
    ax.set_zlabel('\ncarrier density ($cm^{-3}$)', linespacing=3.1)

    # ax.set_zscale("symlog")

    # x=np.concatenate((-x[::-1], x[::]), axis=0)

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    p=np.asarray(p)
    plot3d_line(-x[0][::-1]-d/2,V,p[:,0:N_scan],ax,**kwargs)
    plot3d_line(x[1][::],V,p[:,N_scan:2*N_scan],ax,color="C1")
    plot3d_line(x[2][::]+d/2,V,p[:,2*N_scan:3*N_scan],ax,color="C1")

    kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)
    n=np.asarray(n)
    plot3d_line(-x[0][::-1]-d/2,V,n[:,0:N_scan],ax,**kwargs)
    plot3d_line(x[1][::],V,n[:,N_scan:2*N_scan],ax,color="C0")
    plot3d_line(x[2][::]+d/2,V,n[:,2*N_scan:3*N_scan],ax,color="C0")

    # plot3d_line(x,V,n,ax)

    ax.view_init(elev=29., azim=-66)
    ax.legend(loc=0,bbox_to_anchor=(0.4,0.8))

    # draw dash line lines

    kwargs={'color':'grey'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    offset=1.1*p.max() if p.max()>n.max() else 1.1*n.max()
    plot3d_auline(x,V,offset,ax,**kwargs)
    # plot3d_auline(x,V,p,ax)

    # plt.show()

    # save and show===========
    plt.savefig('temp.pdf')
    call(["zathura",'temp.pdf'])

def plot3d_line(x,V,density,ax,**kwargs):
    X= np.ones([len(V),1]) * x.reshape([1,len(x)])
    Y= V.reshape([len(V),1]) * np.ones([1,len(x)])
    Z= density
    print(type(X),type(Y),type(Z))

    # print(Z)
    # for zz in Z:
        # print(zz.count(0))
    #     exit(-1)

    print(X.shape)
    print(Y.shape)
    print(np.asarray(Z).shape)

    ax.plot_wireframe(X,Y,Z, rstride=10, cstride=10,alpha=0.6,**kwargs)
    ax.plot_surface(X, Y, Z, rstride=8, cstride=8, alpha=0.3,color=kwargs["color"])

    if x.max()<=d/2 and x.min()>=-d/2:          # only show I region
        ax.contour(X, Y, Z, zdir='x', offset=x.min()-2, cmap=cm.jet)          # note difference between contour and contourf

    if V.max()>0:
        ax.contour(X, Y, Z, zdir='y', offset=1.01*V.max(), cmap=cm.jet)
    else:
        ax.contour(X, Y, Z, zdir='y', offset=V.max() + 1, cmap=cm.jet)

def plot3d_auline(x,V,length,ax,**kwargs):     # auxiliary line, vertical       , 3 * 2d array => X, Y, Z value
    X=np.ones([len(V),1]) *np.zeros([1,len(x)])         # the 2nd item, loc @ 0
    Y=V.reshape([len(V),1]) * np.ones([1,len(x)])

    dotloc_x=np.linspace(0,length,len(x))
    Z=np.ones([len(V),1]) * dotloc_x.reshape([1,len(x)])

    ax.plot_wireframe(X,Y,Z, rstride=10, cstride=0, linestyle=':',**kwargs)


# ============================
# Main
# ============================

# ======== P | I | N =========

if __name__=="__main__":
    # V=1.2
    # V=0.98

    # V=np.linspace(0.8,1.0,60)
    V=np.linspace(0.8,1.0,60)
    # V=np.linspace(0.95,1.2,60)
    p=[]
    n=[]
    minority=[]
    for ii in range(0,len(V)):
        [p_i,n_i,x_i]=I_carrier_density(V[ii])
        # [p_i,n_i,x_i]=I_carrier_density(0.98)
        # plot2d(p_i,n_i,x_i)
        V_P=Vt * np.log(p_i[0]*N_I/(ni**2))
        V_N=Vt * np.log(n_i[-1]/N_I)
        # print(V_P)
        [p_p,n_p,x_p]=P_carrier_density(V_P)
        # [p_p,n_p,x_p]=P_carrier_density(1.0)        # if V_P is too small, no difference
        [p_n,n_n,x_n]=N_carrier_density(V_N)
        # plot2d(p_p,n_p,x_p)
        # print(type(p_i),type(p_n),type(p_p))

        # x=np.concatenate((-x_p[::-1]-d/2,x_i,x_n[::]+d/2),axis=0)
        # plot2dlog(p_p[::-1]+p_i+p_n,n_p[::-1]+n_i+n_n,x)
        # plot2d(p_p[::-1]+p_i+p_n,n_p[::-1]+n_i+n_n,x)

        p.append(p_p[::-1]+p_i+p_n)
        n.append(n_p[::-1]+n_i+n_n)
        minority.append(n_p[::-1]+ p_i+p_n)

        # plot2d(p_p[::-1]+p_i+p_n,n_p[::-1]+n_i+n_n,x)
        # print("V_P is ", V_P,"V_N is ", V_N)
        # Vall=Vt * np.log(n_i[-1]*n_i[0]/((ni)**2))
        # print(Vall)
        # exit(-1)

    x=[x_p,x_i,x_n]
    plot3d_minority(x,V,minority)
    # plot3d(x,V,p,n)
