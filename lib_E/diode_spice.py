#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        diode_spice.py 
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
import numpy as np
from scipy.integrate import odeint
from subprocess import call
# from matplotlib import cm
from mpl_toolkits.axes_grid1 import host_subplot
import mpl_toolkits.axisartist as AA

from matplotlib.offsetbox import (TextArea, DrawingArea, OffsetImage, AnnotationBbox)
# from matplotlib.cbook import get_sample_data

from scipy.optimize import fsolve

from lib_E.pnschematic import pn_geometry, pn_activearea

from measure import thresholdpoint,plotshow, plot_risefall, average, pointfind, prbs23, prbs7

# from Global_Var import *
import Global_Var as g
## g.init()

## ====================================
# Global Var
## ====================================

# g.I_S = 1.0E-8    # uA
# g.n_pn = 1           # emission coefficient
# V0 = 1.0
# # Cj0 = 2         # pF
# Cj0 = 10         # pF
# g.Vt= 0.0259

# g.Rs=10           # ohm
# q=1.6E-19
# g.IBV = 1000      # uA
# g.BV=40.0         # reverse breakdown voltage
# # tau=0.1         # ns
# tau=1         # ns
# g.q_elec = 1.6E-19          # C

q=g.q_elec

gD=(-g.I_S*(np.exp(5)-1)+g.IBV)/(-5*g.n_pn*g.Vt + g.BV)           # uS
# I_hj is computed lazily inside I_D_func_PIN to avoid NameError when V_hj is absent

## ====================================
# Function
## ====================================
def current(V):
    return

def I_trans(V,volt):        # gD:uS, I_D:A, transient current
    I_D=(V-volt)/g.Rs
    return abs(I_D)

def I_D_func_PIN(V):        # gD:uS, I_S:uA, I_D:uA
    # Use threshold V_hj if available; compute I_hj locally to avoid global dependency
    v_hj = getattr(g, 'V_hj', None)
    if v_hj is not None and V > v_hj:
        I_hj = g.I_S*(np.exp(v_hj/(g.n_pn*g.Vt))-1)
        I_D = g.I_S*(np.exp((V - v_hj)/(2*g.n_pn*g.Vt))-1) + I_hj + V*gD
    else:
        I_D = g.I_S*(np.exp(V/(g.n_pn*g.Vt))-1) + V*gD
    # return abs(I_D)
    return I_D          # TODO

def I_D_func(V):        # gD:uS, I_S:uA, I_D:uA
    I_D=g.I_S*(np.exp(V/(g.n_pn*g.Vt))-1) + V*gD
    return I_D          # TODO

def I_semi_func(V):
    I_D=g.I_S*(np.exp(V/(g.n_pn*g.Vt))-1)
    return I_D

def Power_func(V):            # power, uW
    P_s=V*I_D_func(V)
    return abs(P_s)

def Cj_func(V):            # pF
    if V<g.V0:
        Cj=g.Cj0/np.sqrt(1-V/g.V0)
    else:
        Cj=0
    # Cj=[]
    # for vv in V:
        # if vv<V0:
            # Cj.append(Cj0/np.sqrt(1-V/V0))
        # else:
    #         Cj.append(0)
    return Cj

def C_D_func(V):            # uA*ns/V = 1.0E-3 pF
    # if V>=0:
        # C_D=I_D_func(V) * tau /(g.n_pn*Vt) * 1.0E-3            # C_D determined by I_semi or I_D_func
    # else:
    #     C_D=0
    # C_D=I_D_func(V) * tau /(g.n_pn*Vt) * 1.0E-3            # C_D determined by I_semi or I_D_func
    C_D=I_semi_func(V) * g.tau /(g.n_pn*g.Vt) * 1.0E-3            # C_D determined by I_semi or I_D_func, pF
    C_D=abs(C_D)
    # C_D=I_semi_func(V) * tau /(g.n_pn*Vt) * 1.0E-3
    return C_D

def C_func(V):          # Capcitance, pF; ==> t ps
    C_D=C_D_func(V)
    Cj=Cj_func(V)
    C=C_D+Cj
    # if Cj==0:
        # C=C_D
    # else:
    #     C= C_D*Cj/(C_D+Cj)
    return C

def f(y,t,params):
    volt = y
    V,=params

    # V=(C_func(volt)*dV/dt+I_D_func(volt))*g.Rs + volt

    # print((g.I_S*(np.exp(volt/(g.n_pn*Vt))-1)+volt*gD)*tau/Vt*1.0E-3)
    # print((g.I_S*(np.exp(volt/(g.n_pn*Vt)))+volt*gD)*tau/Vt*1.0E-3)

    # print(C_func(volt),Cj_func(volt),C_D_func(volt),volt)     # the major print line

    # derivs = ((V-volt)/g.Rs - 1.0E-6*I_D_func(volt))/ ((g.I_S*(np.exp(volt/(g.n_pn*Vt)-1))+volt*gD)*tau/Vt*1.0E-3)
    # derivs = ((V-volt)/g.Rs )/ ((g.I_S*(np.exp(volt/(g.n_pn*Vt)-1))+volt*gD)*tau/Vt*1.0E-3)


    # derivs = ((V-volt)/g.Rs - 1.0E-6*I_D_func(volt) )/ C_func(volt)           # A/pF, volt(t), t in ps, right one

    derivs = ((V-volt)/g.Rs*1.E6 - I_D_func(volt) )/ C_func(volt)           # A/pF, volt(t), t in ps
    # derivs = ((V-volt)/g.Rs- 1.0E6*(g.I_S*(np.exp(volt/(g.n_pn*Vt)-1))+volt*gD))/ 100
    # derivs = ((V-volt)/g.Rs)/ 100
    return derivs * 1.E-6

def V_t_func(V,volt0,t):          # Capcitance
    params=[V]
    volt = odeint(f, volt0, t, args=(params,))

    # V_d=(C_func(V)*dV/dt+I_D_func(V))*g.Rs + V
    # V_d=(C_func(V)*dV/dt+I_D_func(V))*g.Rs + V
    return volt

def Caps(V):
    Cj=[]
    C_D=[]
    C=[]
    I_D=[]
    for ii in range(0,len(V)):
        # print(P_s_func(V[ii]))
        C_D.append(C_D_func(V[ii]))
        Cj.append(Cj_func(V[ii]))
        C.append(C_func(V[ii]))
        # I_D.append(I_D_func(V[ii])*1.0E-3)
        I_D.append(I_D_func(V[ii]))         #uA
        # try:
            # print(C_D_func(V[ii]),Cj_func(V[ii]),C_func(V[ii]))
        # except:
            # import pdb
            # pdb.set_trace()
    return Cj, C_D, C, I_D

def steadyequation(p, params):      # get the value of volt
    volt=p
    V = params
    return I_D_func(volt) * 1.E-6 * g.Rs  + volt-V

def steadyequation_PIN(p, params):      # get the value of volt
    volt=p
    V = params
    return I_D_func_PIN(volt) * 1.E-6 * g.Rs  + volt-V

def SteadyState(vdrive):      # volt is driving voltage
    volt=[]
    cur=[]
    power=[]
    for vdd in vdrive:
        volt_temp=fsolve(steadyequation,vdd,args=(vdd,))
        volt=np.concatenate((volt,volt_temp),axis=0)
        cur_temp = I_D_func(volt_temp)
        cur=np.concatenate((cur,cur_temp),axis=0)
        power=np.concatenate((power,cur_temp*vdd),axis=0) # total power
    return volt,cur,power

def SteadyStatePIN(vdrive):      # volt is driving voltage
    volt=[]
    cur=[]
    power=[]
    for vdd in vdrive:
        volt_temp=fsolve(steadyequation_PIN,vdd,args=(vdd,))
        volt=np.concatenate((volt,volt_temp),axis=0)
        cur_temp = I_D_func(volt_temp)
        cur=np.concatenate((cur,cur_temp),axis=0)
        power=np.concatenate((power,cur_temp*vdd),axis=0) # total power
    return volt,cur,power

def TransientState():
    # print("gD=",gD)
    V1 = [g.dc_bias-g.vpp/2.]
    V2 = [g.dc_bias+g.vpp/2.]

    # T=t_cycle/2 # T:ps
    T=g.t_cycle # T:ps, assume NRZ signal
    # T=500./freq          # T:ps

    # Data========
    t1=np.linspace(0,T,g.tsweepnum)         # t: ps
    t2=np.linspace(T,2*T,g.tsweepnum)       # t: ps
    t=np.concatenate((t1,t2),axis=0)

    # t3=np.linspace(2*T,3*T,tsweepnum)     # t: ps
    # t=np.concatenate((t1,t2,t3),axis=0)

    # t=[]
    tt = np.linspace(0,T,g.tsweepnum)

    volt_drive=[]
    t_drive=[]

    for ii in range(0,len(V1)):
        # illtext="when $V_D$ = "+str(V1[ii])+"V"
        # volt0_1 = V_t_func(V1[ii],V2[ii],t1)
        # volt0_2 = V_t_func(V2[ii],volt0_1[-1],t2)

        vdrive=[V1[ii],V2[ii]]
        volt_temp=[g.dc_bias]
        # volt_temp=[V2[ii]]
        # volt_temp=[V2[ii]]
        voltvar=[]
        tvar=[]

        sig_arr = prbs7(int(g.num_cycle))
        # sig_arr = prbs23(int(g.num_cycle))            # for pbrs
        # sig_arr =np.arange(int(g.num_cycle))%2        # for periodic signal

        for jj,sig_temp in zip(range(0,int(g.num_cycle)),sig_arr):
            # volt========
            # volt_temp = V_t_func(vdrive[jj%2],volt_temp[-1],tt)
            tt = np.linspace(jj*T,(jj+1)*T,g.tsweepnum)
            # volt_temp = V_t_func(vdrive[jj%2],volt_temp[-1],tt)
            if sig_temp==0:
                volt_temp = V_t_func(V1[ii],volt_temp[-1],tt)       # V1 0
            else:
                volt_temp = V_t_func(V2[ii],volt_temp[-1],tt)       # V2 1

            # volt2 = V_t_func(V2[ii],volt1[-1],tt)
            # volt.append(np.concatenate((volt_temp),axis=0))
            tvar.append(tt)
            voltvar.append(volt_temp)

            t_drive=t_drive+[jj*T,jj*T]
            volt_drive= volt_drive+ [vdrive[jj%2],vdrive[(jj+1)%2]]

        voltvar=np.concatenate((voltvar),axis=0)
        tvar=np.concatenate((tvar),axis=0)

        volt=voltvar            # prbs signal
        t=tvar
        # volt=voltvar[-int(g.tsweepnum*2):-1]      # for periodic signal
        # t=tvar[-int(g.tsweepnum*2):-1]
        if g.middlefigflag=="yes":
            plot_risefall(tvar,voltvar,min(voltvar),max(voltvar),title="PN-Volt")
            # plt.plot(tvar,volt_drive,title="PN-Volt_drive")
            fig,ax=plt.subplots(1)
            ax.plot(t_drive,volt_drive)
            plotshow(title="PN-Volt-drive",fig=fig)
            plot_risefall(t,volt,min(volt),max(volt),title="PN-Volt-finalcycle")

        # np.asarray(volt)
        # newvolt=np.concatenate((np.asarray(volt)),axis=0)

        # plt.plot(tvar[-500*3:-500*6],voltvar[-500*3:-500*6])
        # plt.show()

        # plt.plot(t,volt)

        # cur========
        cur = I_D_func(volt)
        curvar = I_D_func(voltvar)

        # power========
        power= Power_func(volt)
        powervar= Power_func(voltvar)

        # caps========
        [Cj, C_D, C_all, I_D] = Caps(volt)      # I_D A, cur uA.
        # plot_risefall(t,volt,V1[ii],V2[ii])

        # plot_Caps(t,volt,[Cj,C_D,C_all],I_D)            # ???
        # plot_voltcurpower(t,volt,cur,power,title="PN-VIP-finalcycle")

        # plot_voltcurpower(tvar,voltvar,curvar,powervar,title="PN-VIP")
        # plot_risefall(t,cur,min(cur),max(cur))
        # plot_risefall(t,power,min(power),max(power))
    return [t,np.concatenate(volt,axis=0)]

# ======================
# Figure
# ======================

# V=np.linspace(-2,0.65,1000)
# # plt.plot(V,C)
# [Cj, C_D, C, I_D] = Caps(V)

def plot_Caps(t,V,C,I_D):       # Cj,C_D,C
    [Cj, C_D, C_all]=C
    if g.middlefigflag=="yes":
        fig,ax=plt.subplots(1)
        ax.plot(t,V,label='$V (V)$')
        ax.plot(t,Cj,label='$C_j (pF)$')
        ax.plot(t,C_D,label='$C_D (pF)$')
        ax.plot(t,I_D,label='$I_D (mA)$')
        plotshow(title="PN_Caps",fig=fig)

# def plot_Caps(V,C,I_D):       # Cj,C_D,C
    # [Cj, C_D, C_all]=C
    # plt.plot(V,Cj,label='$C_j (pF)$')
    # plt.plot(V,C_D,label='$C_D (pF)$')
    # plt.plot(V,I_D,label='$I_D (mA)$')
    # plotshow(title="PN_Caps")

def plot_positive():
    t=np.linspace(0,500,100000)        # t: ps
    # volt = V_t_func(0.8,0,t)
    # volt = V_t_func(3,0,t)
    volt = V_t_func(1.0,0.1,t)
    plt.plot(t,volt,label="Low Voltage")

    volt = V_t_func(2.0,0.1,t)
    plt.plot(t,volt,label="High Voltage")

    plotshow(title="PN_positive")
    return

def plot_negtive():
    t=np.linspace(0,1000,100000)        # t: ps
    # volt = V_t_func(0.5,0.1,t)
    # volt = V_t_func(0.1,0.7,t)
    # volt = V_t_func(0,0.7,t)
    volt = V_t_func(-10,0,t)

    plt.plot(t,volt,label="Low Voltage")
    plotshow()
    return

def plot_cycle(V_params):
    # V1=1.0
#     V1=0.6
#     V2=0.0
    V1,V2=V_params

    ## init =======================
    fig, ax1 = plt.subplots()
    ax1.set_xlabel("Time (ps)")
    ax1.set_ylabel("Voltage (V)",color="C0")
    ax1.tick_params("y", colors="C0")            # Blue

    ax2 = ax1.twinx()
    ax2.set_ylabel("Capcitance (pF)", color="C2")
    ax2.tick_params("y", colors="C2")            # color only set tick, colors also set axis tag

    ## plot =======================
    # Volt========
    # t=np.linspace(0,1000,100000)        # t: ps
    t1=np.linspace(0,1000,100)        # t: ps
    volt1 = V_t_func(V1,V2,t1)

    kwargs={'color':"C0",'linewidth':3.0}
    # plt.plot(t,volt,color="r",linewidth=2.0,label="Low Voltage")
    lns1=ax1.plot(t1,volt1,label="$V_j$",**kwargs)

    t2=np.linspace(1000,2000,100)        # t: ps
    volt2 = V_t_func(V2,volt1[-1],t2)

    ax1.plot(t2,volt2,**kwargs)

    # Caps========
    [Cj, C_D, C, I_D] = Caps(volt1)

    kwargs_CD={'color':"C2",'linewidth':2.0}
    lns2=ax2.plot(t1,C_D,label="$C_D$",**kwargs_CD)

    kwargs_Cj={'color':"C1",'linewidth':2.0}
    lns3=ax2.plot(t1,Cj,label="$C_j$",**kwargs_Cj)

    [Cj, C_D, C, I_D] = Caps(volt2)
    ax2.plot(t2,Cj,**kwargs_Cj)
    ax2.plot(t2,C_D,**kwargs_CD)

    # plt.plot(t1,C,label="$C_D$ pF")

    # added these three lines
    lns = lns1+lns2+lns3
    labs = [l.get_label() for l in lns]
    # ax1.legend(lns, labs, loc=0)
    ax1.legend(lns, labs, loc="center right")

    plt.tight_layout()
    plt.savefig('voltcycle.pdf')

def plot_voltcur():
    # V1 = [0.4,0.7,1.0]
    V1 = [-1.0,-0.7,-0.4]
    V2 = [0,0,0]

    colorlist=["C0","C3","C2","C1","C4","C5"]     # blue-red, green-orange

    T=1000
    ## init =======================
    fig, ax1 = plt.subplots()
    ax1.set_xlabel("Time (ps)")
    ax1.set_ylabel("Voltage (V)",color="C0")
    ax1.tick_params("y", colors="C0")            # Blue

    ax2 = ax1.twinx()
    ax2.set_ylabel("Current ($\mu A$)", color="C3")
    ax2.tick_params("y", colors="C3")            # color only set tick, colors also set axis tag

    # Volt========
    t1=np.linspace(0,T,100)        # t: ps
    t2=np.linspace(T,2*T,100)        # t: ps
    t= np.concatenate((t1,t2),axis=0)

    lins=[]
    for ii in range(0,len(V1)):
        volt1 = V_t_func(V1[ii],V2[ii],t1)
        volt2 = V_t_func(V2[ii],volt1[-1],t2)
        volt= np.concatenate((volt1,volt2),axis=0)

        kwargs={'color':colorlist[2*ii],'linewidth':len(V1)-ii}
        lins= lins + ax1.plot(t,volt,label="$V_j$ when $V_D$ = "+str(V1[ii])+"V",**kwargs) # +V1[ii]
        # cur========
        cur = I_D_func(volt)
        kwargs={'color':colorlist[2*ii+1],'linewidth':len(V1)-ii}
        lins = lins + ax2.plot(t,cur,label="$I_j$ when $V_D$ = "+str(V1[ii])+"V",**kwargs)

    plt.yscale('log')
    plt.xscale('linear')

    # lns = lns1+lns2+lns3+lns4
    labs = [l.get_label() for l in lins]

    ax2.set_ylim([-1,1E6])

    ax1.legend(lins, labs, loc=0)
    # ax1.set_bbox_to_anchor((0.4,0.8))
    ax1.legend(lins, labs, loc="center right",bbox_to_anchor=(1.0,0.6))
    # ax1.legend(loc=0,bbox_to_anchor=(0.7,0,8))

    # plt.legend()
    ## Plot ======================
    plt.tight_layout()
    plt.savefig('curvolt.pdf')
    return

def unitadjust(x):
    try:
        if min(x)==0:
            return x,0
        mag=np.log10(max(x)-min(x))
    except:
        if x>0:
            mag=np.log10(x)
        else:
            return x,0
    try:
        unitmag=int(mag/3)
    except:
        import pdb
        pdb.set_trace()

    x=np.asarray(x)
    x=x* 10**(-unitmag*3)
    return x,unitmag

def plot_voltcurpower(t,volt,cur,power,**kwds):
    # V1 = [0.4,0.7,1.0]
    # V1 = [-1.0]

    # V1 = [0.5]
    # V2 = [0]
    # T=1000
    unit_t=["ps","ns","$\mu s$","ms","s"]
    unit_i=["pA","nA","$\mu A$","mA","A"]     # init 2
    unit_p=["pW","nW","$\mu W$","mW","W"]     # init 2
    unit_e=["fJ/bit","pJ/bit","nJ/bit","$\mu J/bit$","mJ/bit"]

    [t,tmag]=unitadjust(t)
    [cur,imag]=unitadjust(cur)
    [power,pmag]=unitadjust(power)

    colorlist=["C0","C3","C1"]     # blue-red, green-orange T=1000

    ## init =======================
    host = host_subplot(111, axes_class=AA.Axes)
    plt.subplots_adjust(right=0.75)

    par1 = host.twinx()
    par2 = host.twinx()

    offset = 60
    new_fixed_axis = par2.get_grid_helper().new_fixed_axis

    par2.axis["right"] = new_fixed_axis(loc="right", axes=par2, offset=(offset, 0))
    par2.axis["right"].toggle(all=True)

    host.set_xlabel("Time ("+unit_t[tmag]+")")
    host.set_ylabel("Voltage (V)")
    par1.set_ylabel("Current ("+unit_i[2+imag]+")")
    par2.set_ylabel("Power ("+unit_p[2+pmag]+")")

    host.axis["left"].label.set_color("C0")
    host.axis["left"].major_ticklabels.set_color("C0")
    # host.axis["left"].minor_ticklabels.set_color("C0")
    par1.axis["right"].label.set_color("C3")
    par1.axis["right"].major_ticklabels.set_color("C3")
    par2.axis["right"].label.set_color("C1")
    par2.axis["right"].major_ticklabels.set_color("C1")

    kwargs={'color':colorlist[0],'linewidth':3}
    host.plot(t,volt,label="$V_j$",**kwargs) # +V1[ii]
    kwargs={'color':colorlist[1],'linewidth':3}
    par1.plot(t,cur,label="$I_j$",**kwargs)
    kwargs={'color':colorlist[2],'linewidth':3}
    par2.plot(t,power,label="$P_j$",**kwargs)

    # host.legend(loc="center right",bbox_to_anchor=(0.98,0.2),title="P_avr="+str(average(power)))

    handles, labels = host.get_legend_handles_labels()

    # if average(power)[0] > 1.E3:
        # datastr="$P_{avr}$=" + str("%.2f"%(average(power)[0]*1.0E-3)) + "$mW$\n" \
                # + "$P_{DC}$= " + str("%.2f"%(Power_func(dc_bias)*1.0E-3)) + "$mW$\n" \
                # + "$E_{baud}$=" + str("%.2f"%(average(power)[0]*t_cycle*1.E-6)) + "pJ/bit"
    # else:
    [powerdc,powerdcmag]=unitadjust(Power_func(g.dc_bias))

    datastr="$P_{avr}$=" + str("%.2f"%average(power)[0]) + unit_p[2+pmag] \
            + "\n $P_{DC}$= " + str("%.2f"%powerdc) + unit_p[2+powerdcmag] \
            + "\n $E_{baud}$=" + str("%.2f"%(average(power)[0]*g.t_cycle*1.E-3)) + unit_e[pmag]

    # handles.append(mpatches.Patch(color='none', label=datastr))
    host.text(max(t),min(volt),datastr,size=12,
              horizontalalignment='right', verticalalignment='bottom',
              bbox={'facecolor':'red', 'alpha':0.5, 'pad':2})

    # host.legend(loc="center right",bbox_to_anchor=(0.98,0.2))

    plt.tight_layout()
    # plt.draw()
    # plt.show()
    # kwds["fig"]=host
    # plotshow(**kwds)
    plt.show()

    ## Plot ======================
    return host

def plotpng():
    host=plot_voltcurpower()

    ab=[]

    xybox_cus=[(-20., -30.),(33., -30.),(40., -40.),(33,30),(-10., 30.)]
    xy = [[1988, -0.],[1145, -0.187],[1082, -0.46], [165.01,-0.8166],[750, -1.0]]

    for ii in range(0,5):
        fn = "lib_E/img/pn_dep"+str(ii)+".png"
        arr_img = plt.imread(fn, format='png')
        imagebox = OffsetImage(arr_img, zoom=0.15)
        imagebox.image.axes = host.axis
        if ii >= 0:
            ab.append( AnnotationBbox(imagebox, xy[ii],
            # ab.append( AnnotationBbox(imagebox, xy,
                                # xybox=(120., -80.),
                                # xybox=(100., 170.-80.0*ii),
                                xybox=xybox_cus[ii],
                                xycoords='data',
                                boxcoords="offset points",
                                pad=-0.1,
                                arrowprops=dict(arrowstyle="->", )
                                    # connectionstyle="arc3, rad=0.3")# ,angleA=0,angleB=90,rad=3")
                                ))
        else:
            ab.append( AnnotationBbox(imagebox, xy[ii],
            # ab.append( AnnotationBbox(imagebox, xy,
                                xybox=xybox_cus[ii],
                                xycoords='data',
                                boxcoords="offset points",
                                pad=-0.1,
                                ))

    for abeach in ab:
        host.add_artist(abeach)

    plt.savefig('plotpng.pdf')
    # Fix the display limits to see everything
    # host.axis.set_xlim(0, 1)
    # host.axis.set_ylim(0, 1)
    # pltshow()

if __name__=="__main__":
    from PN_Model import WD_func
    # t=np.linspace(0,2000,10000)        # t: ps

    # plot_Caps() exit(-1) plot_postive() plot_negtive() plot_cycle([1.0,0])
    # plot_cycle([-1.0,0])

    # plot_voltcur()
    # plot_voltcurpower()
    # plotpng()
    # plot_positive()

    # SteadyState(np.linspace(0,1,100))
    #================================
    # intel temp, schematic
    #================================
    print("gD is "+"%.2f"%gD+" uS")

    TransientState()

    # volt,cur=SteadyState(np.asarray(vmm))
    # volt,cur=SteadyState(np.linspace(0,1,100))
    volt,cur=SteadyState(np.linspace(-1,10,1E3))

    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.xaxis.set_tick_params(labelsize=12)
    ax.yaxis.set_tick_params(labelsize=12)

    # ax.set_xlim(-0.9,0.9)
    ax.set_xlim(-0.9,1.8)
    ax.set_ylim(0,2.5E16)

    # ax.plot(volt,20*np.log10(cur),label="PIN Diode",linewidth=3,color="k")
    # # ax.plot(volt,20*np.log10(cur),label="PIN Diode",linewidth=3,color="k")
    # # ax.plot(volt,20*np.log10(1E2*np.sqrt(volt)),label="PN Diode",linewidth=3,color="C0")
    # ax.plot(volt,20*np.log10(1.5E17*WD_func(-volt)),label="PN Diode",linewidth=3,color="C0")
    # ax.plot(volt,20*np.log10(1E-6*abs(volt)/q_elec),label="MIS Capacitor",linewidth=3,color="C1")

    ax.plot(volt,cur,label="PIN Diode",linewidth=3,color="k")
    ax.plot(volt,1.5E17*WD_func(volt),label="PN Diode",linewidth=3,color="C0")
    ax.plot(volt,2.3E-3*volt/g.q_elec,label="MIS Capacitor",linewidth=3,color="C2")

    ax.set_xlabel('Voltage', fontsize=12, fontweight='bold')
    ax.set_ylabel('Charge Density', fontsize=12, fontweight='bold')

    # ax.axhspan(0.5, 0.55, alpha=0.3, color='red')
    Q_max=1.8E16
    Q_min=1.6E16

    ax.axhspan(Q_min, Q_max, alpha=0.3, color='red')
    ax.set_yticks([Q_min, (Q_min+Q_max)/2, Q_max])
    ax.set_yticklabels(["","$\Delta Q$",""],fontsize=12, fontweight='bold')

    [x_1pn]=volt[pointfind(1.5E17*WD_func(volt),Q_min)]
    [x_2pn]=volt[pointfind(1.5E17*WD_func(volt),Q_max)]
    ax.plot([x_1pn,x_2pn],[Q_min,Q_max],"o",color="C0")
    ax.axvspan(x_1pn,x_2pn, alpha=0.3, color='C0')

    [x_1mis]=volt[pointfind(2.3E-3*volt/g.q_elec,Q_min)]
    [x_2mis]=volt[pointfind(2.3E-3*volt/g.q_elec,Q_max)]
    ax.plot([x_1mis,x_2mis],[Q_min,Q_max],"o",color="C2")
    ax.axvspan(x_1mis,x_2mis, alpha=0.3, color='C2')

    x_1pin=volt[pointfind(cur,Q_min)]
    x_2pin=volt[pointfind(cur,Q_max)]
    ax.plot([x_1pin,x_2pin],[Q_min,Q_max],"o",color="k")
    ax.axvspan(x_1pin,x_2pin, alpha=0.3, color='k')

    ax.set_xticks([x_1pn,(x_1pn+x_2pn)/2,x_2pn,0,x_1mis,(x_1mis+x_2mis)/2,x_2mis,x_1pin,(x_1pin+x_2pin)/2,x_2pin])
    ax.set_xticklabels(["","$\Delta V_{PN}$","","0","","$\Delta V_{MIS}$","","","$\Delta V_{PIN}$",""],fontsize=12, fontweight='bold')

    ax.text(-0.3,1.0E16,"$\propto \sqrt{\psi-V}$",fontsize=13,fontweight='bold')
    ax.text(0.50,1.0E16,"$\propto V$",fontsize=13,fontweight='bold')
    ax.text(1.45,1.0E16,"$\propto e^V$",fontsize=13,fontweight='bold')

    plt.legend(loc="upper left")
    plt.show()

