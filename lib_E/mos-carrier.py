#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        mos-carrier.py 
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

from subprocess import call
import matplotlib.pyplot as plt
from scipy.optimize import fsolve
from scipy.integrate import odeint
import numpy as np

from matplotlib import cm
from mpl_toolkits.mplot3d import axes3d
# import math

# def f(y,x,params):
#======================================
# Global
#======================================
# global Functions ====================================================
# abrupt silicion

N_A=3.0E18    # cm^-3
# N_D=1.0E19
N_D=1.0E19

# N_A=3.0E15    # cm^-3
# N_D=1.0E17
# N_D=1.0E16

# N_A=3.0E16    # cm^-3
# N_D=1.0E18

q=1.6E-19
ni=1.0E10
# https://en.wikipedia.org/wiki/Relative_permittivity
epsilon0=8.854E-14
epsilon_si=11.68*epsilon0       # silicon relative permitivity 11.68        not diaelectric
epsilon_polysi=11.68*epsilon0       # ?? polysi how much??
epsilon_sio2=3.9*epsilon0

Vt=0.0259         # kT/q
Ci=80             # pF ?? https://people.eecs.berkeley.edu/~hu/Chenming-Hu_ch5.pdf
# d=1E-8            # m,
d=4E-7            # m,

Vt=0.0259
beta=1.0/Vt   #kT/q

N=N_A*N_D/(N_A+N_D)

params_1 = [beta, q, beta, epsilon_polysi, N_A, ni**2/N_A]     # P-poly
params_2 = [beta, q, beta, epsilon_si, ni**2/N_D, N_D]

N_scan=100

#======================================
# Functions
#======================================
def f(y,params):            # surface potential, epsilon_s for p and n,  Qsn/epsilon and Qsp/epsilon
    psi = y
    # beta, var_pp0, var_np0 = params
    beta, q, beta, epsilon, p0, n0= params

    var_A = 2*q/(beta*epsilon)
    var_p0= var_A * p0
    var_n0= var_A * n0

    derivs = np.sqrt((var_p0*(np.exp(-beta*psi)+beta*psi-1) + var_n0*(np.exp(beta*psi)-beta*psi-1)))
    return derivs       # E

def epsilon_fun(y,x,params):
    psi = y
    # beta, var_pp0, var_np0 = params
    beta, q, beta, epsilon, p0, n0= params

    var_A = 2*q/(beta*epsilon)
    var_p0= var_A * p0
    var_n0= var_A * n0

    derivs = -np.sqrt((var_p0*(np.exp(-beta*psi)+beta*psi-1) + var_n0*(np.exp(beta*psi)-beta*psi-1)))
    return derivs       # E

def equations(p,params):
    # f(x1,params_1)=f(x2,params_2)
    # f(x,params_1)-x1+x2=V
    x1, x2= p
    V=params
    # return (f(x1,0,params_1)-f(x2,0,params_2),d*f(x2,0,params_2)-x1+x2-V)
    return (epsilon_polysi*f(x1,params_1)-epsilon_si*f(x2,params_2),d*epsilon_sio2/epsilon_si*f(x2,params_2)-x1+x2-V)

def psi_solver(V):
    psi_p, psi_n =  fsolve(equations, (-1,1),args=(V,))
    # Vi=d*f(psi_p,0,params_1)
    Vi=d*f(psi_p,params_1)
    # print (psi_p,psi_n,Vi)
    return psi_p, psi_n, Vi

def P_carrier_density(psi_ps,x,params):
    psi_p = odeint(epsilon_fun, psi_ps, x, args=(params,))
    p = N_A*np.exp(psi_p/Vt)
    return p.reshape([len(x)]).tolist()

def N_carrier_density(psi_ns,x,params):
    psi_n = odeint(epsilon_fun, psi_ns, x, args=(params,))
    n = N_A*np.exp(psi_n/Vt)
    return n.reshape([len(x)]).tolist()

# ======================
# Figure
# ======================

def plot3d_majority(x,V,majority):
    # init ==================================================
    fig = plt.figure()
    ax = fig.gca(projection='3d')

    ax.set_title("Carrier Accumulation\n")
    ax.set_xlabel('\ndistance ($\mu m$)',linespacing=3.1)
    ax.set_ylabel('\nvoltage ($V$)',linespacing=3.1)
    ax.set_zlabel('\ncarrier density ($cm^{-3}$)', linespacing=3.1)
    # ax.set_zlabel('\nelectrical potential $\psi$ ($V$)', linespacing=3.1)

    # plot ==================================================
    majority=np.asarray(majority)

    kwargs={'color':'C1', 'label':"Poly-hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line((-1*x[::-1]-d/2)*1.0E6,V,majority[:,0:N_scan],ax,**kwargs)

    kwargs={'color':'grey', 'label':"Insulator"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    oxide=np.linspace(-d/2,d/2,N_scan)
    carrierdensity=np.zeros([60,N_scan])
    plot3d_line(oxide*1.0E6,V,carrierdensity,ax,**kwargs)


    kwargs={'color':'C0', 'label':"N-electron"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line((x[::]+d/2)*1.0E6,V,majority[:,N_scan:2*N_scan],ax,**kwargs)

    # kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)

    ax.view_init(elev=52., azim=-64)
    ax.legend(loc="upper right",bbox_to_anchor=(0.9,0.95))

    # draw dash line lines

    kwargs={'color':'grey'}           # colormap: <https://matplotlib.org/users/colors.html>
    plot3d_auline(x,V,1.1*majority.max(),ax,**kwargs)

    ax.set_zlim(0, 1.1*majority.max())

    # plt.tight_layout()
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

    # x=np.concatenate((-x[::-1], x[::]), axis=0)

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    p=np.asarray(p)
    plot3d_line(-x[::-1],V,p[:,0:100],ax,**kwargs)
    plot3d_line(x[::],V,p[:,100:200],ax,color="C1")

    kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)
    n=np.asarray(n)
    plot3d_line(-x[::-1],V,n[:,0:100],ax,**kwargs)
    plot3d_line(x[::],V,n[:,100:200],ax,color="C0")

    # plot3d_line(x,V,n,ax)

    ax.view_init(elev=18., azim=-70)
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

    if x.min()<(-d/2*1.0E6):
        ax.contour(X, Y, Z, zdir='x', offset=1.1*x.min(), cmap=cm.jet)          # note difference between contour and contourf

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

## ===2d=====================
def fig_ode(x,psoln):
    # Plot results
    # fig_ode= plt.figure(1, figsize=(8,8))
    # ax1 = fig_ode.add_subplot(111)
    fig_ode,ax1 = plt.subplots()
    # ax1.plot(x, p_p,"r",x,n_p,"b")
    ax1.plot(x*1.0E6, psoln,"r")
    ax1.set_xlabel('x (um)')
    ax1.set_ylabel(r'$\psi$')

    plt.tight_layout()

    plt.savefig('temp.png')
    call(["feh",'temp.png'])

def fig_E_psi():
    psi=np.linspace(-2,2,1000)
    # E1=f(psi,0,params_1)
    # E2=f(psi,0,params_2)
    E1=f(psi,params_1)
    E2=f(psi,params_2)
    # print(E1)
    # print(E2)
    fig_E, ax = plt.subplots()
    ax.semilogy(psi, E1,'k',psi, E2,'r')
    plt.savefig('testplot.png')
    call(["feh",'testplot.png'])



# ======================
# Plot
# ======================
if __name__ == '__main__':
    # ====================================================================

    # fig_E_psi()
    # psi_p,psi_n,Vi=psi_solver(3)

    # # Initial values
    # # Make time array for solution
    # x = np.arange(0., 2E-6, 1E-10)

    # # Bundle parameters for ODE solver
    # psoln=ode_solver(-psi_p,x,params_1)

    # nsoln=ode_solver(psi_n,x,params_2)
    # # p_p = p_p0*np.exp(psoln*Vt)
    # # n_p = n_p0*np.exp(-psoln*beta)
    # fig_ode(x,psoln)
    # fig_ode(x,nsoln)

    # fig3d,ax= plt.subplots(1, 1, figsize=(8, 6), subplot_kw={'projection': '3d'})

    # V=np.linspace(1.5,2,30)
    V=np.linspace(0.85,1.0,60)

    # x = np.arange(0., 1E-6, N_scan)
    x = np.linspace(0., 1E-6, N_scan)

    # p_p = np.ones([len(V),len(x)])
    # n_n = np.ones([len(V),len(x)])
    # p_p_i = np.ones([len(V),len(x)])
    # # n_p_i = np.ones([len(V),len(x)])
    # psi_sol= np.ones([len(V),2*len(x)])

    p=[]
    n=[]
    majority=[]

    for ii in range(0,len(V)):
        # cal psi of n and p area
        [psi_ps,psi_ns,Vi]=psi_solver(V[ii])
        print(psi_ps,psi_ns,Vi,V[ii])

        p =P_carrier_density(-psi_ps,x,params_1)
        # p_p=p_ptemp.reshape([1,len(x)]).tolist()
        # p_p=p_ptemp.tolist()
        n=N_carrier_density(psi_ns,x,params_2)

        # # psin_sol[ii]=ode_solver(psi_n,x,params_2)
        # n_n[ii]=n_ntemp.reshape([1,len(x)])
        # # n_p_i[ii] = n_p[ii][::-1]
        # p_p_i[ii]=p_p[ii][::-1]
        # psi_sol[ii]=np.append(p_p_i[ii], n_n[ii])
        majority.append(p[::-1] + n)

    plot3d_majority(x,V,majority)

