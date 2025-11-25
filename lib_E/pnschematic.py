#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        pnschematic.py 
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

import matplotlib.pyplot as plt
from matplotlib.path import Path
import matplotlib.patches as patches
import numpy as np

#===== Global Parameters ==============
pn_t=0.15
pn_h=0.3
pn_wc=0.4           # waveguide core 0.4um

# pn_wp=0.2
# pn_wn=0.2            # waveguide 400 - 450 nm

pn_ww=0.5            # width between the border of core and PN
pn_tsub=0.2

# pn_active_wp=0.4
# pn_active_wn=0.2

#===== Geometry ======================

# def xqrectangle(ll,hh,offset,matrix):        # offset 0,x; 1,y, matrix of region(0,n;1,y)
    # # check len(ll) = len(martix[0][:])
    # # check len(hh) = len(martix[:][0])
    # dotlist=[]
    # # to right direction
    # for ii in range(0,len(ll)):
        # for jj in range(0,len(hh)):
            # if matrix[ii][jj] == 1 :
                # dotlist.append((ll[ii],hh[jj]))
#     return dotlist


def slabrectangle(ll,hh,offset):        # offset 0,x; 1,y
    dot=[ (0.,0.), (0.,hh[0]),
          (ll[0],hh[0]), (ll[0],sum(hh)),
          (ll[0]+ll[1],sum(hh)), (ll[0]+ll[1],hh[0]),
          (sum(ll),hh[0]), (sum(ll),0.), (0.,0.)]

    dot = [ (dd[0]+offset[0],dd[1]+offset[1]) for dd in dot]
    return dot

def tworectangle(ll,hh,offset,num):        # offset 0,x; 1,y
    dot=[ (0.,0.), (0.,sum(hh)), (sum(ll),sum(hh)), (sum(ll),0.), (0.,0.)]

    repmat=[ [(ll[0],0.),(ll[0],hh[0]),(0.,hh[0])],           # 0
             [(0.,hh[0]),(ll[0],hh[0]),(ll[0],sum(hh))],      # 1
             [(ll[0],sum(hh)),(ll[0],hh[0]),(sum(ll),hh[0])], # 2
             [(sum(ll),hh[0]),(ll[0],hh[0]),(ll[0],0.)],      # 3
            ]

    del(dot[num])
    # dot.insert(,1)
    # dot[num:num]=[(),(),(),]
    dot[num:num]=repmat[num]

    if num==0:
        dot[-1] = repmat[0][0]

    dot = [ (dd[0]+offset[0],dd[1]+offset[1]) for dd in dot]
    return dot

def rectangle(ll,hh,offset):        # offset 0,x; 1,y
    dot=[ (0.,0.), (0.,hh), (ll,hh), (ll,0.), (0.,0.), ]
    dot = [ (dd[0]+offset[0],dd[1]+offset[1]) for dd in dot]
    return dot

def pn_activearea(ax,pn_active_param):
    # if pn_wp<0 or pn_wn<0:
    pn_active_wp,pn_active_wn,pn_wp,pn_wn=pn_active_param
    if pn_wp<0:
        Active_area_P=rectangle(pn_active_wp,pn_t,[pn_ww+pn_wp-pn_active_wp,0.])
        if pn_active_wn > pn_wn:
            Active_area_N=slabrectangle([-pn_wp,pn_wc,pn_active_wn-pn_wn],[pn_t,pn_h],[pn_ww+pn_wp,0.])
        elif pn_active_wn<-pn_wp:
            Active_area_N=rectangle(pn_active_wn,pn_t,[pn_ww+pn_wp,0.])
        else:
            Active_area_N=tworectangle([-pn_wp,pn_active_wn+pn_wp],[pn_t,pn_h],[pn_ww+pn_wp,0.],1)
    elif pn_wn<0:
        Active_area_N=rectangle(pn_active_wn,pn_t,[pn_ww+pn_wp,0.])
        if pn_active_wp > pn_wp:
            Active_area_P=slabrectangle([pn_active_wp-pn_wp,pn_wc,-pn_wn],[pn_t,pn_h],[pn_ww+pn_wp-pn_active_wp,0.])
        elif pn_active_wp<-pn_wn:
            Active_area_P=rectangle(pn_active_wp,pn_t,[pn_ww+pn_wp-pn_active_wp,0.])
        else:
            Active_area_P=tworectangle([pn_active_wp+pn_wn,-pn_wn],[pn_t,pn_h],[pn_ww+pn_wp-pn_active_wp,0.],2)
    else:
        if pn_active_wp>pn_wp:
            Active_area_P=tworectangle([pn_active_wp-pn_wp,pn_wp],[pn_t,pn_h],[pn_ww+pn_wp-pn_active_wp,0.],1)
        else:
            Active_area_P=rectangle(pn_active_wp,pn_t+pn_h,[pn_ww+pn_wp-pn_active_wp,0.])

        if pn_active_wn>pn_wn:
            Active_area_N=tworectangle([pn_wn,pn_active_wn-pn_wn],[pn_t,pn_h],[pn_ww+pn_wp,0.],2)
        else:
            Active_area_N=rectangle(pn_active_wn,pn_t+pn_h,[pn_ww+pn_wp,0.])

    codes_active_P= [Path.MOVETO] + [Path.LINETO] * (len(Active_area_P)-2) + [Path.CLOSEPOLY]

    colors =  plt.cm.Vega20c( (4./3*np.arange(20*3/4)).astype(int) )

    path4 = Path(Active_area_P, codes_active_P)

    # sequential cmp: BuGn + OrRd
    patch4 = patches.PathPatch(path4, facecolor=colors[2], lw=0)
    # patch4 = patches.PathPatch(path4, facecolor=BuGn, lw=0)
    # patch4 = patches.PathPatch(path4, facecolor=plt.get_cmap("BuGn"), lw=0)

    # patch4 = patches.PathPatch(path4, cmap=plt.get_cmap("BuGn"), lw=0)

    codes_active_N= [Path.MOVETO] + [Path.LINETO] * (len(Active_area_N)-2) + [Path.CLOSEPOLY]

    path5 = Path(Active_area_N, codes_active_N)
    patch5 = patches.PathPatch(path5, facecolor=colors[5], lw=0)

    ax.add_patch(patch4)
    ax.add_patch(patch5)
    return

# def pn_geometry():
def pn_geometry(pn_param):
    pn_wp,pn_wn=pn_param
    assert pn_wp+pn_wn==pn_wc
    # P_area=tworectangle([pn_ww,pn_wp],[pn_t,pn_h],[0.,0.],1)

#     P_area=slabrectangle([pn_ww,pn_wp],[pn_t,pn_h],[0.,0.],1)
#     N_area=tworectangle([pn_wn,pn_ww],[pn_t,pn_h],[pn_ww+pn_wp,0.],2)
    if pn_wp>pn_wc:
        P_area=slabrectangle([pn_ww,pn_wc,pn_wp-pn_wc],[pn_t,pn_h],[0.,0.])
    elif pn_wp>=0:
        P_area=tworectangle([pn_ww,pn_wp],[pn_t,pn_h],[0.,0.],1)
    else:
        P_area=rectangle(pn_ww+pn_wp,pn_t,[0.,0.])

    if pn_wn>pn_wc:
        N_area=slabrectangle([pn_wn-pn_wc,pn_wc,pn_ww],[pn_t,pn_h],[pn_wp,0.])
    elif pn_wn>=0:
        N_area=tworectangle([pn_wn,pn_ww],[pn_t,pn_h],[pn_ww+pn_wp,0.],2)
    else:
        N_area=rectangle(pn_ww+pn_wn,pn_t,[pn_ww+pn_wp,0.])

    # N_area=rectangle(pn_ww,pn_t,[pn_ww+pn_wp+pn_wp2,0.])

    Sub_area=rectangle(pn_ww*2+pn_wp+pn_wn,pn_tsub,[0,-pn_tsub])

    codes_P = [Path.MOVETO] + [Path.LINETO] * (len(P_area)-2) + [Path.CLOSEPOLY]
    codes_N = [Path.MOVETO] + [Path.LINETO] * (len(N_area)-2) + [Path.CLOSEPOLY]
    codes_Sub = [Path.MOVETO] + [Path.LINETO] * (len(Sub_area)-2) + [Path.CLOSEPOLY]

    # path = Path(verts, codes)
    path1 = Path(P_area, codes_P)
    path2 = Path(N_area, codes_N)
    path3 = Path(Sub_area, codes_Sub)

    fig = plt.figure()
    ax = fig.add_subplot(111)

    # patch1 = patches.PathPatch(path1, facecolor='blue',lw=0)
    # patch2 = patches.PathPatch(path2, facecolor='orange', lw=0)
    # patch3 = patches.PathPatch(path3, facecolor='green', lw=0)

    patch1 = patches.PathPatch(path1, facecolor='C0',lw=0)
    patch2 = patches.PathPatch(path2, facecolor='C1', lw=0)
    patch3 = patches.PathPatch(path3, facecolor='C2', lw=0)

    ax.add_patch(patch1)
    ax.add_patch(patch2)
    ax.add_patch(patch3)

    ax.set_xlim(0.,pn_ww*2+pn_wp+pn_wn)
    ax.set_ylim(-pn_tsub,pn_t+pn_h)
    plt.axis("equal")

    return fig,ax

def pn_dep_geometry():
    pn_wp=0.5
    pn_wn=-0.1            # waveguide 400 - 450 nm
    pn_param=[pn_wp,pn_wn]
    for ii in range(0,5):
        fig, ax = pn_geometry(pn_param)
        pn_active_param=[0.08+0.14*ii,0.04+0.06*ii,pn_wp,pn_wn]
        pn_activearea(ax,pn_active_param)
        plt.axis('off')
        name="pn_dep" + str(ii) + ".png"
        fig.savefig(name, bbox_inches='tight')
        plt.show()

def pn_inj_geometry():
    pn_wp=0.2
    pn_wn=0.2            # waveguide 400 - 450 nm
    pn_param=[pn_wp,pn_wn]
    for ii in range(0,5):
        fig, ax = pn_geometry(pn_param)
        pn_active_param=[0.08+0.14*ii,0.04+0.06*ii,pn_wp,pn_wn]
        pn_activearea(ax,pn_active_param)
        plt.axis('off')
        name="pn_inj" + str(ii) + ".png"
        fig.savefig(name, bbox_inches='tight')
        plt.show()

if __name__=="__main__":
    # fig, ax = pn_geometry()
    # pn_activearea(ax,0.2,0.1)
    # plt.show()
    pn_dep_geometry()
    # pn_inj_geometry()
