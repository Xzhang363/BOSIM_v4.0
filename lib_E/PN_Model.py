#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        PN_Model.py 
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

# from mpl_toolkits.axes_grid1.inset_locator import mark_inset

import numpy as np
import Global_Var as g
# g.init()
from lib_E.plot3De import *
from lib_E.diode_spice import TransientState , SteadyState
import matplotlib.pyplot as plt
from measure import plotshow
# import numpy as np

labelftsize=18

## ====================================
# Carrier Injection
## ====================================

# abrupt silicion
# N_A=3.0*1.0E18
# N_D=1.0E19
# q=1.6E-19
# ni=1.0E10
# epsilon=11.7*8.854E-14       # check     silicon relative permitivity 11.7

epsilon=g.epsilonrsi*g.epsilon0

q = g.q_elec
# Vt=g.k_sem*g.tempr/q       # kT/q

# print("kt/q:",Vt)

# Lp= 10 #sqrt(Dp taup), um
# Ln= 5

class PNClass():
#     def __init__(self,Vlist):
#         [self.p, self.n, self.minority, self.x]=self.SweepVolt(Vlist)
    def __init__(self):       # state = steady or transient state
        if g.analysisstate == "steady":
            self.volt = g.vmm
            if g.vinit not in g.vmm:
                self.volt = self.volt + [g.vinit]
                self.t= np.asarray(list(range(len(g.vmm)+1)))
            else:
                self.t= np.asarray(list(range(len(g.vmm))))
            self.volt=np.asarray(self.volt)
            self.volt,self.cur,mypow = SteadyState(self.volt)
            # print("Power(uW):",mypow)
        else:
            [self.t,self.volt]=TransientState()

        [self.p, self.n, self.minority, self.x]=self.SweepVolt(self.volt)
        [self.W_Dp, self.W_Dn]=self.W_func(self.volt)

        if g.middlefigflag=="yes":
            print("Fig: $W_{Dp}$")
            fig,ax=plt.subplots(1)
            ax.plot(self.t,self.W_Dp,label="W_Dp")
            ax.plot(self.t,self.W_Dn,label="W_Dn")
            ax.set_xlabel('time / index', fontsize=labelftsize, fontweight='bold')
            ax.set_ylabel('Depeletion Width (um)', fontsize=labelftsize, fontweight='bold')
            plotshow(title="W_DpDn",fig=fig)

            print("Fig: transient minority")
            plot3d_minority(self.x,self.t,self.minority,"time")
            plot3d(self.x,self.t,self.p,self.n,"time")
        return

    def W_func(self,V):
        phi_bi=g.Vt*np.log(g.N_A*g.N_D/(g.ni**2)) #Vt 0.0259V

        phi=phi_bi-V
        phi=phi.clip(min=0)         # set negtive number to zero

        N=g.N_A*g.N_D/(g.N_A+g.N_D)
        W=g.alpha_wd * np.sqrt(2*epsilon*phi/(q*N))*1.0E4      # unit: um, cm -> um
        W_Dp=g.N_D * W/(g.N_A+g.N_D)
        W_Dn=g.N_A * W/(g.N_A+g.N_D)
        return  W_Dp, W_Dn

    # x=np.linspace(0,20,wsweepnum)
    def P_carrier_density(self,V):       # center at PN interrupt plain, P direction is postive direction
        p0=g.N_A                  # Approximation: thermal exitation for all doping atoms
        n0= g.ni**2/p0
        [W_Dp, W_Dn]=self.W_func(V)

        x=np.linspace(0,g.x_p,int(g.wsweepnum))

        n=n0* np.dot( (np.exp(V/g.Vt)-1) , np.exp(-(x-W_Dp)/g.Ln) ) + n0            # first item of dot should be number

        n=n.clip(min=0)         # set negtive number to zero, couldn't have negtive concentration, check later
        # p= [p0 if x>W_Dp else 0]
        # p= [p0 if xx>W_Dp else 0 for xx in x ]
        p= [p0 if xx>=W_Dp else 0 for xx in x ]

        # print(type(p), type(n.tolist()))
        return p,n.tolist(),x           # n is numpy.ndarry, convert to list, like p

    def N_carrier_density(self, V):       # center at PN interrupt plain, N direction is postive direction
        n0=g.N_D
        p0=g.ni**2/n0
        [W_Dp, W_Dn]=self.W_func(V)

        x=np.linspace(0,g.x_n,int(g.wsweepnum))

        p=p0 * (np.exp(V/g.Vt)-1) * np.exp(-(x-W_Dn)/g.Lp) + p0
        p=p.clip(min=0)         # set negtive number to zero, couldn't have negtive concentration, check later

        n= [n0 if xx>=W_Dn else 0 for xx in x ]

        return p.tolist(),n,x

    def SweepVolt(self,Vlist):
        p=[]
        n=[]
        minority=[]
        for ii in range(0,len(Vlist)):
            [p_p,n_p,x_p]=self.P_carrier_density(Vlist[ii])
            [p_n,n_n,x_n]=self.N_carrier_density(Vlist[ii])

            p.append(p_p[::-1] + p_n)
            n.append(n_p[::-1]+ n_n)
            minority.append(n_p[::-1]+ p_n)
            # print(max(n_p),max(p_n))

        x=np.asarray([-x_p[::-1],x_n])
        return [p, n, minority, x]

def WD_func(V):
    phi_bi=g.Vt*np.log(g.N_A*g.N_D/(g.ni**2)) #Vt 0.0259V

    phi=phi_bi-V
    phi=phi.clip(min=0)         # set negtive number to zero

    N=g.N_A*g.N_D/(g.N_A+g.N_D)
    W=g.alpha_wd * np.sqrt(2*epsilon*phi/(q*N))*1.0E4      # unit: um, cm -> um
    return W

if __name__=="__main__":
    PN=PNClass()
    # PN=PNClass("steady")
    # PN=PNClass("transient")

