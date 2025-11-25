#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        plot3Do.py 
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

# ======================
# Figure
# ======================

# z=column: len(x), row: len(y)
def plot3d_xyz(x,y,z,label,**kwds):
    if len(x)<2 or len(y)<2 or len(z)<2:
        return
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    # ax.set_xlabel('\nwavelength ($\mu m$)',linespacing=3.1)
    # ax.set_ylabel('\nwidth ($\mu m$)',linespacing=3.1)
    # ax.set_zlabel('$n_{eff}$', linespacing=3.1)

    ax.set_xlabel(label[0],linespacing=3.1)
    ax.set_ylabel(label[1],linespacing=3.1)
    ax.set_zlabel(label[2], linespacing=3.1)

    kwargs={'color':'C1'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x,y,z,ax,**kwargs)

    ax.view_init(elev=52., azim=-64)
    ax.legend(loc="upper right",bbox_to_anchor=(0.9,0.95))

    # save and show===========
    kwds["fig"]=fig
    plotshow(**kwds)
    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])
    return

def plot3d_xyz1z2(x,y,z1,z2,label,**kwds):
    if len(x)<2 or len(y)<2 or len(z1)<2 or len(z2)<2:
        return
    # init===========
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')

    ax.set_xlabel(label[0],linespacing=3.1)
    ax.set_ylabel(label[1],linespacing=3.1)
    ax.set_zlabel(label[2], linespacing=3.1)

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x,y,z1,ax,**kwargs)

    kwargs={'color':'C0', 'label':"electron"}       # green C3,  C9.olive
    plot3d_line(x,y,z2,ax,**kwargs)

    # ax.view_init(elev=18., azim=-70)
    ax.view_init(elev=31., azim=-64)
    ax.legend(loc=0,bbox_to_anchor=(0.4,0.8))

    # save and show===========
    kwds["fig"]=fig
    plotshow(**kwds)
    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])

def plot3d_line(x,y,z,ax,**kwargs):
    X= np.ones([len(y),1]) * x.reshape([1,len(x)])
    Y= y.reshape([len(y),1]) * np.ones([1,len(x)])
    Z= z
    # print(type(X),type(Y),type(Z))
    print("3D figure-X:",X.shape, " Y:",Y.shape, " Z:", np.asarray(Z).shape)

    # ax.plot_wireframe(X,Y,Z, rstride=10, cstride=10,alpha=0.6,**kwargs)
    ax.plot_wireframe(X,Y,Z, rstride=20, cstride=20,alpha=0.6,**kwargs)
    # ax.plot_wireframe(X,Y,Z, rstride=8, cstride=8,alpha=0.6,**kwargs)
    # ax.plot_surface(X, Y, Z, rstride=8, cstride=8, alpha=0.3,color=kwargs["color"])

    ax.contour(X, Y, Z, zdir='x',stride=1000,offset=1.00*x.min(), cmap=cm.jet)          # note difference between contour and contourf
    ax.contour(X, Y, Z, zdir='y',stride=1000,offset=1.00*y.max(), cmap=cm.jet)

def plot3d_auline(x,V,length,ax,**kwargs):     # auxiliary line, vertical       , 3 * 2d array => X, Y, Z value
    X=np.ones([len(V),1]) *np.zeros([1,len(x)])         # the 2nd item, loc @ 0
    Y=V.reshape([len(V),1]) * np.ones([1,len(x)])

    dotloc_x=np.linspace(0,length,len(x))
    Z=np.ones([len(V),1]) * dotloc_x.reshape([1,len(x)])

    ax.plot_wireframe(X,Y,Z, rstride=10, cstride=0, linestyle=':',**kwargs)
