#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        plot3De.py 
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

from mpl_toolkits.mplot3d import axes3d
from subprocess import call
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm

from measure import plotshow
# from Global_Var import wsweepnum
import Global_Var as g

N_scan = int(getattr(g, 'wsweepnum', 500))

# ======================
# Figure
# ======================

def plot3d_minority(x,V,minority,flag):
    if len(x)<2 or len(V)<2 or len(minority)<2:
        return
    # fig, ax = plt.subplots(1, 1, figsize=(8, 6), subplot_kw={'projection': '3d'})
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    # plt.xlabel("",fontsize=14,color='red')
    # plt.ylabel("voltage",fontsize=14,color='red')

    # ax.set_title("Carrier Injection\n")
    ax.set_xlabel('\ndistance ($\mu m$)',linespacing=3.1)
    if flag=="volt":
        ax.set_ylabel('\nvoltage ($V$)',linespacing=3.1)
    elif flag=="time":
        ax.set_ylabel('\ntime ($ps$)',linespacing=3.1)

    ax.set_zlabel('\ncarrier density ($cm^{-3}$)', linespacing=3.1)

    # x=np.concatenate((-x[::-1], x[::]), axis=0)

    # plot3d_line(x,V,minority,ax,**kwargs)

    minority=np.asarray(minority)
    x_globmin=x[0].min()

    kwargs={'color':'C0', 'label':"electron"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[0][::],V,minority[:,0:N_scan],x_globmin,ax,**kwargs)

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[1][::],V,minority[:,N_scan:2*N_scan],x_globmin,ax,**kwargs)

    # kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)

    ax.view_init(elev=52., azim=-64)
    ax.legend(loc="upper right",bbox_to_anchor=(0.9,0.95))

    # draw dash line lines
    # kwargs={'color':'grey'}           # colormap: <https://matplotlib.org/users/colors.html>
    # plot3d_auline(x,V,1.1*minority.max(),ax,**kwargs)
    # ax.set_zlim(0, 1.1*minority.max())

    plotshow(title="minority_3D",fig=fig)

    # save and show===========
    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])

    return

def plot3d(x,V,p,n,flag):
    if len(x)<2 or len(V)<2 or len(p)<2 or len(n)<2:
        return

    # init===========
    # fig, [ax1, ax2, ax3] = plt.subplots(1, 3, figsize=(24, 6), subplot_kw={'projection': '3d'})
    # fig, ax = plt.subplots(1, 1, figsize=(8, 6), subplot_kw={'projection': '3d'})

    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    # plt.xlabel("",fontsize=14,color='red')
    # plt.ylabel("voltage",fontsize=14,color='red')

    # ax.set_title("Carrier Injection\n")
    ax.set_xlabel('\ndistance ($\mu m$)',linespacing=3.1)
    if flag=="volt":
        ax.set_ylabel('\nvoltage ($V$)',linespacing=3.1)
    elif flag=="time":
        ax.set_ylabel('\ntime ($ps$)',linespacing=3.1)
    ax.set_zlabel('\ncarrier density ($cm^{-3}$)', linespacing=3.1)

    # x=np.concatenate((-x[::-1], x[::]), axis=0)

    x_globmin=x[0].min()

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    p=np.asarray(p)
    plot3d_line(x[0][::],V,p[:,0:N_scan],x_globmin,ax,**kwargs)
    plot3d_line(x[1][::],V,p[:,N_scan:2*N_scan],x_globmin,ax,color="C1")

    kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)
    n=np.asarray(n)
    plot3d_line(x[0][::],V,n[:,0:N_scan],x_globmin,ax,**kwargs)
    plot3d_line(x[1][::],V,n[:,N_scan:2*N_scan],x_globmin,ax,color="C0")

    # plot3d_line(x,V,n,ax)

    # ax.view_init(elev=18., azim=-70)
    ax.view_init(elev=31., azim=-64)
    ax.legend(loc=0,bbox_to_anchor=(0.4,0.8))

    # draw dash line lines

    kwargs={'color':'grey'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    offset=1.1*p.max() if p.max()>n.max() else 1.1*n.max()
    plot3d_auline(x,V,offset,ax,**kwargs)
    # plot3d_auline(x,V,p,ax)
    plotshow(fig=fig)

    # save and show===========
    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])

def plot3d_line(x,V,density,x_globmin,ax,**kwargs):
    X= np.ones([len(V),1]) * x.reshape([1,len(x)])
    Y= V.reshape([len(V),1]) * np.ones([1,len(x)])
    Z= density

    # print(type(X),type(Y),type(Z))

    print("3D figure-X:",X.shape," Y:",Y.shape," Z:",np.asarray(Z).shape)

    ax.plot_wireframe(X,Y,Z, rstride=20, cstride=20,alpha=0.6,**kwargs)
    ax.plot_surface(X, Y, Z, rstride=16, cstride=16, alpha=0.3,color=kwargs["color"])

    # if x.min()<0:
    #     ax.contour(X, Y, Z, zdir='x', offset=1.1*x.min(), cmap=cm.jet)          # note difference between contour and contourf
    ax.contour(X, Y, Z, zdir='x', offset=1.1*x_globmin, cmap=cm.jet)          # note difference between contour and contourf

    if V.max()>0:
        ax.contour(X, Y, Z, zdir='y', offset=1.01*V.max(), cmap=cm.jet)
    else:
        ax.contour(X, Y, Z, zdir='y', offset=V.max() + 0.4, cmap=cm.jet)
        # ax.contour(X, Y, Z, zdir='y', offset=V.max() + 0.1, cmap=cm.jet)

def plot3d_auline(x,V,length,ax,**kwargs):     # auxiliary line, vertical       , 3 * 2d array => X, Y, Z value
    X=np.ones([len(V),1]) *np.zeros([1,len(x)])         # the 2nd item, loc @ 0
    Y=V.reshape([len(V),1]) * np.ones([1,len(x)])

    dotloc_x=np.linspace(0,length,len(x))
    Z=np.ones([len(V),1]) * dotloc_x.reshape([1,len(x)])
    ax.plot_wireframe(X,Y,Z, rstride=20, cstride=0, linestyle=':',**kwargs)


#============PIN ===========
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

def plot3d_minority_pin(x,V,minority,flag):
    if len(x)<2 or len(V)<2 or len(minority)<2:
        return

    # fig, ax = plt.subplots(1, 1, figsize=(8, 6), subplot_kw={'projection': '3d'})
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    # plt.xlabel("",fontsize=14,color='red')
    # plt.ylabel("voltage",fontsize=14,color='red')

    # ax.set_title("Carrier Injection\n")
    ax.set_xlabel('\ndistance ($\mu m$)',linespacing=3.1)
    if flag=="volt":
        ax.set_ylabel('\nvoltage ($V$)',linespacing=3.1)
    elif flag=="time":
        ax.set_ylabel('\ntime ($ps$)',linespacing=3.1)
    ax.set_zlabel('\ncarrier density ($cm^{-3}$)', linespacing=3.1)

    # ax.set_zscale('log')
    # ax.zaxis.set_scale('log')
    # x=np.concatenate((-x[::-1], x[::]), axis=0)

    # plot3d_line(x,V,minority,ax,**kwargs)

    minority=np.asarray(minority)

    x_globmin=(x[0][::]).min()

    kwargs={'color':'C0', 'label':"electron"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[0][::],V,minority[:,0:N_scan],x_globmin,ax,**kwargs)

    kwargs={'color':'C1'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[1][::],V,minority[:,N_scan:2*N_scan],x_globmin,ax,**kwargs)

    kwargs={'color':'C0'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[1][::],V,minority[:,N_scan:2*N_scan],x_globmin,ax,**kwargs)

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x[2][::],V,minority[:,2*N_scan:3*N_scan],x_globmin,ax,**kwargs)
    # kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)

    ax.view_init(elev=52., azim=-64)
    ax.legend(loc="upper right",bbox_to_anchor=(0.9,0.95))

    # draw dash line
    # kwargs={'color':'grey'}           # colormap: <https://matplotlib.org/users/colors.html>
    # plot3d_auline(x,V,1.1*minority.max(),ax,**kwargs)

    # save and show===========
    plotshow(title="minority_3D",fig=fig)

    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])

    return

def plot3d_pin(x,V,p,n):
    if len(x)<2 or len(V)<2 or len(p)<2 or len(n)<2:
        return
    # init===========
    # fig, [ax1, ax2, ax3] = plt.subplots(1, 3, figsize=(24, 6), subplot_kw={'projection': '3d'})
    # fig, ax = plt.subplots(1, 1, figsize=(8, 6), subplot_kw={'projection': '3d'})
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    x_globmin=-x[0][::-1].min()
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
    plot3d_line(-x[0][::-1],V,p[:,0:N_scan],ax,**kwargs)
    plot3d_line(x[1][::],V,p[:,N_scan:2*N_scan],ax,color="C1")
    plot3d_line(x[2][::],V,p[:,2*N_scan:3*N_scan],ax,color="C1")

    kwargs={'color':'C0', 'label':"electron"}
    # plot3d_line(x,V,n,ax,**kwargs)
    n=np.asarray(n)
    plot3d_line(x[0][::],V,n[:,0:N_scan],x_globmin,ax,**kwargs)
    plot3d_line(x[1][::],V,n[:,N_scan:2*N_scan],x_globmin,ax,color="C0")
    plot3d_line(x[2][::],V,n[:,2*N_scan:3*N_scan],x_globmin,ax,color="C0")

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
    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])

