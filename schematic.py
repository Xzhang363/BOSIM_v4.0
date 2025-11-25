#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        schematic.py 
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
import Global_Var as g

from measure import plotshow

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

def rectangle(ll,hh,offset):        # offset 0,x; 1,y , rectangle(1.,1.,[0,0])]
    dot=[ (0.,0.), (0.,hh), (ll,hh), (ll,0.), (0.,0.), ]
    dot = [ (dd[0]+offset[0],dd[1]+offset[1]) for dd in dot]
    return dot

def parallelogram(ll,hh,zz,offset):        # offset 0,x; 1,y
    dot=[ (0.,0.), (0.,hh), (ll,hh+zz), (ll,0.+zz), (0.,0.), ]
    dot = [ (dd[0]+offset[0],dd[1]+offset[1]) for dd in dot]
    return dot

def MMI(ax,inout,xy):       # inout, [in,out]
    patch0 = patches.PathPatch(Path(rectangle(0.15,0.1,[0.02+xy[0],0.45+xy[1]])), lw=0)
    ax.add_patch(patch0)

    print(inout)
    if inout[0] == 1:
        patch1 = patches.PathPatch(Path(rectangle(0.02,0.02,[0.00+xy[0],0.49+xy[1]])), lw=0)
        ax.add_patch(patch1)
    elif inout[0] == 2:
        patch1 = patches.PathPatch(Path(rectangle(0.02,0.02,[0.00+xy[0],0.47+xy[1]])), lw=0)
        ax.add_patch(patch1)
        patch2 = patches.PathPatch(Path(rectangle(0.02,0.02,[0.00+xy[0],0.51+xy[1]])), lw=0)
        ax.add_patch(patch2)

    if inout[1] == 1:
        patch1 = patches.PathPatch(Path(rectangle(0.02,0.02,[0.17+xy[0],0.49+xy[1]])), lw=0)
        ax.add_patch(patch1)
    elif inout[1] == 2:
        patch1 = patches.PathPatch(Path(rectangle(0.02,0.02,[0.17+xy[0],0.47+xy[1]])), lw=0)
        ax.add_patch(patch1)
        patch2 = patches.PathPatch(Path(rectangle(0.02,0.02,[0.17+xy[0],0.51+xy[1]])), lw=0)
        ax.add_patch(patch2)

def Coupler(ax, xy):
    """Draw a simple directional coupler: two parallel waveguides with a gap."""
    # main coupling region: two parallel stripes
    # align y with MZI upper/lower arms used elsewhere (0.47 and 0.51)
    ax.add_patch(patches.PathPatch(Path(rectangle(0.15,0.02,[0.02+xy[0],0.47+xy[1]])), lw=0))
    ax.add_patch(patches.PathPatch(Path(rectangle(0.15,0.02,[0.02+xy[0],0.51+xy[1]])), lw=0))
    # indicate coupling gap (visual hint)
    # a thin transparent line or colored thin rectangle can be used; keep minimal now
    # connectors on left and right (optional for visual symmetry)
    ax.add_patch(patches.PathPatch(Path(rectangle(0.02,0.02,[0.00+xy[0],0.47+xy[1]])), lw=0))
    ax.add_patch(patches.PathPatch(Path(rectangle(0.02,0.02,[0.00+xy[0],0.51+xy[1]])), lw=0))
    ax.add_patch(patches.PathPatch(Path(rectangle(0.02,0.02,[0.17+xy[0],0.47+xy[1]])), lw=0))
    ax.add_patch(patches.PathPatch(Path(rectangle(0.02,0.02,[0.17+xy[0],0.51+xy[1]])), lw=0))

def MZI():        # offset 0,x; 1,y
    print("MZI")
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.set_aspect(1)
    # 根据耦合器类型选择绘制与参数显示：Coupler 与 MMI 走不同分支
    coupler_type = str(getattr(g, 'couplertype', 'MMI')).lower()
    # 安全读取 MMI 类型，避免未定义变量导致空图
    type1 = getattr(g, 'type1_MMI', None)
    type2 = getattr(g, 'type2_MMI', None)
    if coupler_type != 'coupler':
        try:
            if type1 == "1x2":
                MMI(ax,[1,2],[0.0,0.0])
            elif type1 == "2x2":
                MMI(ax,[2,2],[0.0,0.0])
            elif type1 == "2x1":
                MMI(ax,[2,1],[0.0,0.0])

            if type2 == "1x2":
                MMI(ax,[1,2],[0.81,0.0])
            elif type2 == "2x2":
                MMI(ax,[2,2],[0.81,0.0])
            elif type2 == "2x1":
                MMI(ax,[2,1],[0.81,0.0])
        except Exception as e:
            # 未配置 MMI 或绘制异常，至少继续绘制其余结构，避免空图
            print(f"Warning @ schematic.py: MZI MMI 绘制失败或缺失: {e}")
    else:
        # 使用 Coupler 绘制，左右各画一个耦合器以匹配原 MMI 布局位置
        Coupler(ax, [0.0, 0.0])
        Coupler(ax, [0.81, 0.0])

    # Waveguide & Phaseshifter
    patch1 = patches.PathPatch(Path(rectangle(0.4,0.02,[0.3,0.6])), lw=0, facecolor="C1")
    ax.add_patch(patch1)
    patch2 = patches.PathPatch(Path(rectangle(0.4,0.02,[0.3,0.38])), lw=0, facecolor="C0")
    ax.add_patch(patch2)

    # connection
    patch0 = patches.PathPatch(Path(parallelogram(0.11,0.02,0.09,[0.19,0.51])), lw=0, facecolor="C2")
    ax.add_patch(patch0)
    patch0 = patches.PathPatch(Path(parallelogram(0.11,0.02,-0.09,[0.19,0.47])), lw=0, facecolor="C2")
    ax.add_patch(patch0)
    patch0 = patches.PathPatch(Path(parallelogram(0.11,0.02,-0.09,[0.7,0.6])), lw=0, facecolor="C2")
    ax.add_patch(patch0)
    patch0 = patches.PathPatch(Path(parallelogram(0.11,0.02,0.09,[0.7,0.38])), lw=0, facecolor="C2")
    ax.add_patch(patch0)

    plt.axis("off")

    # Info Text
    if coupler_type == 'coupler':
        # 显示 Coupler 参数并避免访问不存在的 MMI 变量
        width_cp = getattr(g, 'width_cp', None)
        gap_cp = getattr(g, 'gap_cp', None)
        len_cp = getattr(g, 'len_cp', None)
        width_txt = str(width_cp) + "$\mu m$" if isinstance(width_cp, (int, float)) else "??"
        len_txt = str(len_cp) + "$\mu m$" if isinstance(len_cp, (int, float)) else "??"
        gap_txt = str(gap_cp) + "$\mu m$" if isinstance(gap_cp, (int, float)) else None

        ax.text(0.0,0.4,'$W_{cp}$\n'+width_txt)
        ax.text(0.02,0.57,'$L_{cp}$='+len_txt)
        if gap_txt:
            ax.text(0.25,0.91,'$W_{gap}$='+gap_txt)
    else:
        # 保持原有 MMI 信息，但对缺失变量作兜底
        width_MMI_cp = getattr(g, 'width_MMI_cp', None)
        width_mmi_txt = str(width_MMI_cp) + "$\mu m$" if isinstance(width_MMI_cp, (int, float)) else "??"
        ax.text(0.0,0.4,'$W_{MMI}$\n'+width_mmi_txt)
        # L_MMI 显示：优先使用配置中的 len_MMI，否则尝试自动计算
        try:
            from lib_O.MMI_Model import MMIClass
        except Exception:
            MMIClass = None

        L_mmi_val = getattr(g, 'len_MMI', None)
        L_mmi_txt = None
        if isinstance(L_mmi_val, (int, float)) and L_mmi_val > 0:
            L_mmi_txt = f"{L_mmi_val}"
        elif MMIClass is not None:
            try:
                # 需要 g.lam0 等参数；MMIClass 会在缺失数据时自行计算并缓存
                mmi = MMIClass()
                L_mmi_txt = f"{mmi.length:.3f}"
            except Exception as e:
                print(f"Warning @ schematic.py: 自动计算 L_MMI 失败: {e}")
                L_mmi_txt = "??"
        else:
            L_mmi_txt = "??"

        ax.text(0.02,0.57,'$L_{MMI}$='+str(L_mmi_txt)+"$\mu m$")
    ax.text(0.45,0.57,'$L_{ps}$='+str(g.len_ps)+"$\mu m$")
    ax.text(0.45,0.34,'$L_{wg}$='+str(g.len_ps+g.len_arm_diff)+"$\mu m$")
    # ax.text(0.25,0.91,'$W_{wg}$='+str(g.width_cp)+"$\mu m$")

    # ax.text(0.3,0.7,'$W_{gap}$='+str(g.gap_cp)+"$\mu m$")
    # ax.text(0.57,0.51,'R='+str(Rmr)+"$\mu m$")
    # ax.text(0.7,0.4,'$W_{ps}$='+str(g.rib_width_ps)+"$\mu m$")

    # # assume NRZ by default
    ax.text(0.9,0.7,'$V_{pp}$='+str(g.vpp)+"V\n" \
            +"$V_{bias}$="+str(g.dc_bias)+"V\n" \
            +"$V_{init}$="+str(g.vinit)+"V\n" \
            +"$R_s$="+str(g.Rs)+"$\Omega$\n" \
            +"BR="+str(1000./g.t_cycle)+"Gbps\n" \
            +"$\lambda_0$=~{:.1f}".format(g.lam0 * 1E3 + +g.lam_shift)+"$nm$")

    plotshow(title="structure-MZ",fig=fig)

def MR():        # offset 0,x; 1,y
    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.set_aspect(1)

    circle1=patches.Circle((0.5,0.5),.2,color='r')
    circle2=patches.Circle((0.5,0.5),.18,color='w')
    ax.add_artist(circle1)
    ax.add_artist(circle2)

    # wg=rectangle(1,1,2)
    # ax.add_patch(wg)
    
    patch5 = patches.PathPatch(Path(rectangle(0.02,0.8,[0.27,0.1])), lw=0, color='g')
    ax.add_patch(patch5)
    ax.arrow(0.5,0.5,0.17,0,head_width=0.02, head_length=0.02,fc='k',ec='k')

    # Info Text
    ax.text(0.25,0.91,'$W_{wg}$='+str(g.width_cp)+"$\mu m$")
    ax.text(0.3,0.7,'$W_{gap}$='+str(g.gap_cp)+"$\mu m$")
    ax.text(0.57,0.51,'R='+str(g.Rmr)+"$\mu m$")
    ax.text(0.7,0.4,'$W_{ps}$='+str(g.rib_width_ps)+"$\mu m$")

    # assume NRZ by default
    ax.text(1.2,0.4,'$V_{pp}$='+str(g.vpp)+"V\n" \
            +"$V_{bias}$="+str(g.dc_bias)+"V\n" \
            +"$V_{init}$="+str(g.vinit)+"V\n" \
            +"$R_s$="+str(g.Rs)+"$\Omega$\n" \
            +"BR="+str(1000./g.t_cycle)+"Gbps\n" \
            +"$\lambda_0$=~{:.1f}".format(g.lam0 * 1E3 + +g.lam_shift)+"$nm$")
    
    # Set proper axis limits to prevent text clipping
    ax.set_xlim(0, 1.65)
    ax.set_ylim(0, 1.0)
    plt.axis("off")
    plotshow(title="structure-MR",fig=fig)

def PN_Lshape():        # offset 0,x; 1,y
    #TODO: should finish Lshape
    fig = plt.figure()
    ax = fig.add_subplot(111)

    Clad_area=rectangle(g.x_p+g.x_n,g.h_clad_ps/2.,[0,g.h_film_ps-g.d_etch_ps])
    P_area=rectangle(g.x_p+g.offset_pn_ps,g.h_film_ps-g.d_etch_ps,[0,0])
    P_area2=rectangle(g.rib_width_ps/2.+g.offset_pn_ps,g.d_etch_ps,[g.x_p-g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps])
    N_area=rectangle(g.x_n-g.offset_pn_ps,g.h_film_ps-g.d_etch_ps,[g.x_p+g.offset_pn_ps,0])
    N_area2=rectangle(g.rib_width_ps/2.-g.offset_pn_ps,g.d_etch_ps,[g.x_p+g.offset_pn_ps,g.h_film_ps-g.d_etch_ps])

    Sub_area=rectangle(g.x_p+g.x_n,0.5,[0,-0.5])

    area_lists=[Clad_area,P_area,P_area2,N_area,N_area2,Sub_area]
    fc_lists=["C3","C0","C0","C1","C1","C2"]
    for areaii,fcii in zip(area_lists,fc_lists):
        codes_temp=[Path.MOVETO] + [Path.LINETO] * (len(areaii)-2) + [Path.CLOSEPOLY]
        path_temp = Path(areaii, codes_temp)
        patch_temp = patches.PathPatch(path_temp, facecolor=fcii,lw=0)
        ax.add_patch(patch_temp)

    ax.set_xlim(0.,g.x_p+g.x_n)
    ax.set_ylim(-0.5,g.h_film_ps+g.h_clad_ps/2)

    ax.text(g.x_p/4.,g.h_film_ps/5.,'$N_{A}$ '+str("%.1E"%g.N_A)+"$cm^{-3}$")
    ax.text(g.x_p+g.x_n/4.,g.h_film_ps/5.,'$N_{D}$ '+str("%.1E"%g.N_D)+"$cm^{-3}$")

    ax.text(g.x_p+g.x_n,g.h_film_ps+g.d_etch_ps,str("%.3f"%g.h_clad_ps)+"$\mu m$")
    ax.text(g.x_p,g.h_film_ps,str("%.3f"%g.rib_width_ps)+"$\mu m$")
    ax.text(g.x_p,-0.1,str("offset:%.3f"%g.offset_pn_ps)+"$\mu m$")
    ax.text(g.x_p+g.x_n,g.h_film_ps/2.,str("%.3f"%g.h_film_ps)+"$\mu m$")
    ax.text(g.x_p+g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps/2.,str("%.3f"%g.d_etch_ps)+"$\mu m$")

    ax.text(0,-0.25,'$n_{sub}$\n'+str("%.2f"%g.n_sub))
    ax.text(0,(g.h_film_ps-g.d_etch_ps)*0.3,'$n_{film}$\n'+str("%.2f"%g.n_ps))
    ax.text(0,g.h_film_ps,'$n_{clad}$\n'+str("%.2f"%g.n_clad))

    ax.text(0,g.h_film_ps-g.d_etch_ps+g.h_clad_ps/2,'$n_{air}$\n'+str("%.2f"%g.n_air))
    plotshow(title="structure-PN-horz",fig=fig)

def PN_horz():        # offset 0,x; 1,y
    fig = plt.figure()
    ax = fig.add_subplot(111)

    Clad_area=rectangle(g.x_p+g.x_n,g.h_clad_ps/2.,[0,g.h_film_ps-g.d_etch_ps])
    P_area=rectangle(g.x_p+g.offset_pn_ps,g.h_film_ps-g.d_etch_ps,[0,0])
    P_area2=rectangle(g.rib_width_ps/2.+g.offset_pn_ps,g.d_etch_ps,[g.x_p-g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps])
    N_area=rectangle(g.x_n-g.offset_pn_ps,g.h_film_ps-g.d_etch_ps,[g.x_p+g.offset_pn_ps,0])
    N_area2=rectangle(g.rib_width_ps/2.-g.offset_pn_ps,g.d_etch_ps,[g.x_p+g.offset_pn_ps,g.h_film_ps-g.d_etch_ps])

    Sub_area=rectangle(g.x_p+g.x_n,0.5,[0,-0.5])

    area_lists=[Clad_area,P_area,P_area2,N_area,N_area2,Sub_area]
    fc_lists=["C3","C0","C0","C1","C1","C2"]
    for areaii,fcii in zip(area_lists,fc_lists):
        codes_temp=[Path.MOVETO] + [Path.LINETO] * (len(areaii)-2) + [Path.CLOSEPOLY]
        path_temp = Path(areaii, codes_temp)
        patch_temp = patches.PathPatch(path_temp, facecolor=fcii,lw=0)
        ax.add_patch(patch_temp)

    ax.set_xlim(0.,g.x_p+g.x_n)
    ax.set_ylim(-0.5,g.h_film_ps+g.h_clad_ps/2)

    ax.text(g.x_p/4.,g.h_film_ps/5.,'$N_{A}$ '+str("%.1E"%g.N_A)+"$cm^{-3}$")
    ax.text(g.x_p+g.x_n/4.,g.h_film_ps/5.,'$N_{D}$ '+str("%.1E"%g.N_D)+"$cm^{-3}$")

    ax.text(g.x_p+g.x_n,g.h_film_ps+g.d_etch_ps,str("%.3f"%g.h_clad_ps)+"$\mu m$")
    ax.text(g.x_p,g.h_film_ps,str("%.3f"%g.rib_width_ps)+"$\mu m$")
    ax.text(g.x_p,-0.1,str("offset:%.3f"%g.offset_pn_ps)+"$\mu m$")
    ax.text(g.x_p+g.x_n,g.h_film_ps/2.,str("%.3f"%g.h_film_ps)+"$\mu m$")
    ax.text(g.x_p+g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps/2.,str("%.3f"%g.d_etch_ps)+"$\mu m$")

    ax.text(0,-0.25,'$n_{sub}$\n'+str("%.2f"%g.n_sub))
    ax.text(0,(g.h_film_ps-g.d_etch_ps)*0.3,'$n_{film}$\n'+str("%.2f"%g.n_ps))
    ax.text(0,g.h_film_ps,'$n_{clad}$\n'+str("%.2f"%g.n_clad))

    ax.text(0,g.h_film_ps-g.d_etch_ps+g.h_clad_ps/2,'$n_{air}$\n'+str("%.2f"%g.n_air))
    plotshow(title="structure-PN-horz",fig=fig)

def PN_vert():        # offset 0,x; 1,y
    # Ensure local PN type for vertical rendering to avoid NameError
    pntype = getattr(g, 'pntype', None)
    if pntype not in ("Vertical-P", "Vertical-N"):
        print("Warning @ schematic.py: PN_vert called without valid PNType; defaulting to 'Vertical-P'.")
        pntype = "Vertical-P"
    fig = plt.figure()
    ax = fig.add_subplot(111)

    Clad_area=rectangle(g.x_p+g.x_n,g.h_clad_ps/2.,[0,g.h_film_ps-g.d_etch_ps])
    up_area=rectangle(g.rib_width_ps,g.d_etch_ps/2-g.offset_pn_ps,[g.x_p-g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps/2.+g.offset_pn_ps])
    bot_area1=rectangle(g.rib_width_ps,g.d_etch_ps/2+g.offset_pn_ps,[g.x_p-g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps])
    bot_area2=rectangle(g.x_p+g.x_n,g.h_film_ps-g.d_etch_ps,[0,0])

    Sub_area=rectangle(g.x_p+g.x_n,0.5,[0,-0.5])
    area_lists=[Clad_area,up_area,bot_area1,bot_area2,Sub_area]
    if pntype=="Vertical-N":
        fc_lists=["C3","C1","C0","C0","C2"]
    elif pntype=="Vertical-P":
        fc_lists=["C3","C0","C1","C1","C2"]
    for areaii,fcii in zip(area_lists,fc_lists):
        codes_temp=[Path.MOVETO] + [Path.LINETO] * (len(areaii)-2) + [Path.CLOSEPOLY]
        path_temp = Path(areaii, codes_temp)
        patch_temp = patches.PathPatch(path_temp, facecolor=fcii,lw=0)
        ax.add_patch(patch_temp)

    ax.set_xlim(0.,g.x_p+g.x_n)
    ax.set_ylim(-0.5,g.h_film_ps+g.h_clad_ps/2)

    if pntype=="Vertical-N":
        uptext='$N_{D}$ '+str("%.1E"%g.N_D)+"$cm^{-3}$"
        bottext='$N_{A}$ '+str("%.1E"%g.N_A)+"$cm^{-3}$"
    elif pntype=="Vertical-P":
        uptext='$N_{A}$ '+str("%.1E"%g.N_A)+"$cm^{-3}$"
        bottext='$N_{D}$ '+str("%.1E"%g.N_D)+"$cm^{-3}$"

    ax.text(g.x_p-g.rib_width_ps/2,g.h_film_ps-g.d_etch_ps/2.-g.offset_pn_ps,uptext)
    ax.text(g.x_p-g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps,bottext)
    ax.text(0,g.h_film_ps-g.d_etch_ps/2.+g.offset_pn_ps,str("pn-offset:%.2f"%g.offset_pn_ps)+"$\mu m$")

    ax.text(g.x_p+g.x_n,g.h_film_ps+g.d_etch_ps,str("%.3f"%g.h_clad_ps)+"$\mu m$")
    ax.text(g.x_p,g.h_film_ps,str("%.3f"%g.rib_width_ps)+"$\mu m$")
    ax.text(g.x_p+g.x_n,g.h_film_ps/2.,str("%.3f"%g.h_film_ps)+"$\mu m$")
    ax.text(g.x_p+g.rib_width_ps/2.,g.h_film_ps-g.d_etch_ps/2.,str("%.3f"%g.d_etch_ps)+"$\mu m$")

    ax.text(0,-0.25,'$n_{sub}$\n'+str("%.2f"%g.n_sub))
    ax.text(0,(g.h_film_ps-g.d_etch_ps)*0.3,'$n_{film}$\n'+str("%.2f"%g.n_ps))
    ax.text(0,g.h_film_ps,'$n_{clad}$\n'+str("%.2f"%g.n_clad))

    ax.text(0,g.h_film_ps-g.d_etch_ps+g.h_clad_ps/2,'$n_{air}$\n'+str("%.2f"%g.n_air))
    plotshow(title="structure-PN-vert",fig=fig)

def PIN():        # offset 0,x; 1,y
    # P_area=slabrectangle([pn_ww,pn_wc,pn_wp-pn_wc],[pn_t,pn_h],[0.,0.])
    Clad_area=rectangle(g.x_p+g.x_i+g.x_n,g.h_clad_ps/2.,[0,g.h_film_ps-g.d_etch_ps])
    P_area=rectangle(g.x_p,g.h_film_ps-g.d_etch_ps,[0,0])
    I_area=rectangle(g.x_i,g.h_film_ps,[g.x_p,0])
    N_area=rectangle(g.x_n,g.h_film_ps-g.d_etch_ps,[g.x_p+g.x_i,0])
    Sub_area=rectangle(g.x_p+g.x_i+g.x_n,0.5,[0,-0.5])

    # Clad_area=rectangle(g.x_p+g.x_i+g.x_n,0.5,[0,-0.5])

    # for areaii in [P_area,I_area,N_area,Sub_area]:
    codes_Clad = [Path.MOVETO] + [Path.LINETO] * (len(P_area)-2) + [Path.CLOSEPOLY]
    codes_P = [Path.MOVETO] + [Path.LINETO] * (len(P_area)-2) + [Path.CLOSEPOLY]
    codes_I = [Path.MOVETO] + [Path.LINETO] * (len(I_area)-2) + [Path.CLOSEPOLY]
    codes_N = [Path.MOVETO] + [Path.LINETO] * (len(N_area)-2) + [Path.CLOSEPOLY]
    codes_Sub = [Path.MOVETO] + [Path.LINETO] * (len(Sub_area)-2) + [Path.CLOSEPOLY]

    # path = Path(verts, codes)
    path0 = Path(Clad_area, codes_Clad)
    path1 = Path(P_area, codes_P)
    path2 = Path(N_area, codes_N)
    path3 = Path(Sub_area, codes_Sub)
    path4 = Path(I_area, codes_I)

    fig = plt.figure()
    ax = fig.add_subplot(111)

    patch0 = patches.PathPatch(path0, facecolor='C3',lw=0)
    patch1 = patches.PathPatch(path1, facecolor='C0',lw=0)
    patch2 = patches.PathPatch(path2, facecolor='C1', lw=0)
    patch3 = patches.PathPatch(path3, facecolor='C2', lw=0)
    patch4 = patches.PathPatch(path4, facecolor='grey', lw=0)

    ax.add_patch(patch0)
    ax.add_patch(patch1)
    ax.add_patch(patch2)
    ax.add_patch(patch3)
    ax.add_patch(patch4)

    ax.set_xlim(0.,g.x_p+g.x_i+g.x_n)
    ax.set_ylim(-0.5,g.d_etch_ps+g.h_film_ps+g.h_clad_ps)
    plt.axis("equal")
    plt.axis("off")

    ax.text(g.x_p/4.,g.h_film_ps/5.,'$N_{A}$ '+str("%.1E"%g.N_A)+"$cm^{-3}$")
    ax.text(g.x_p+g.x_i/4.,g.h_film_ps/5.,'$N_{I}$\n'+str("%.1E"%g.N_I)+"$cm^{-3}$")
    ax.text(g.x_p+g.x_i+g.x_n/4.,g.h_film_ps/5.,'$N_{D}$ '+str("%.1E"%g.N_D)+"$cm^{-3}$")

    ax.text(g.x_p+g.x_i+g.x_n,g.h_film_ps,str("%.3f"%g.h_clad_ps)+"$\mu m$")
    ax.text(g.x_p+g.x_i/5.,g.h_film_ps,str("%.3f"%g.rib_width_ps)+"$\mu m$")
    ax.text(g.x_p+g.x_i+g.x_n,g.h_film_ps/2.,str("%.3f"%g.h_film_ps)+"$\mu m$")
    ax.text(g.x_p+g.x_i,g.h_film_ps-g.d_etch_ps/2.,str("%.3f"%g.d_etch_ps)+"$\mu m$")

    ax.text(0,-0.25,'$n_{sub}$\n'+str("%.2f"%g.n_sub))
    ax.text(0,(g.h_film_ps-g.d_etch_ps)*0.3,'$n_{film}$\n'+str("%.2f"%g.n_ps))
    ax.text(0,g.h_film_ps,'$n_{clad}$\n'+str("%.2f"%g.n_clad))

    ax.text(0,g.h_film_ps-g.d_etch_ps+g.h_clad_ps/2,'$n_{air}$\n'+str("%.2f"%g.n_air))
    # ax.text(0.7,0.4,'$N_{D}$ '+str(g.N_D)+"$cm^{-3}$")
    # ax.text(0.7,0.4,'$N_{I}$ '+str(g.N_I)+"$cm^{-3}$")
    plotshow(title="structure-PIN",fig=fig)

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
        #

def BOSIM_schematic():
    if g.odevtype =="MR":
        MR()
    elif g.odevtype =="MZI":
        MZI()

    if g.edevtype =="PIN":
        PIN()
    elif g.edevtype =="PN":
        # Guard against missing PNType in the electrical config
        pntype = getattr(g, 'pntype', None)
        if pntype is None:
            print("Warning @ schematic.py: PNType missing in config; defaulting to 'Horizontal'.")
            pntype = 'Horizontal'
            try:
                setattr(g, 'pntype', pntype)
            except Exception:
                pass

        # Dispatch based on PNType, only report error when truly unknown
        if pntype == "Horizontal":
            PN_horz()
        elif pntype in ("Vertical-P", "Vertical-N"):
            PN_vert()
        elif pntype and pntype.lower().startswith("wrapped"):
            print("L-shaped PN Junction, TODO")
            PN_Lshape()
        else:
            print("Error @ schematic.py: PNType 必须是 Horizontal / Vertical-P / Vertical-N / Wrapped-*")

if __name__=="__main__":
    # fig, ax = pn_geometry()
    # pn_activearea(ax,0.2,0.1)
    g.init()
    BOSIM_schematic()

    # pn_dep_geometry()
    # pn_inj_geometry()
