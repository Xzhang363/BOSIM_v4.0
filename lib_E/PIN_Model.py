#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        PIN_Model.py 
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

# import Data_Model as DModel
import numpy as np

from lib_E.plot3De import *
# from Global_Var import *
import Global_Var as g
# from measure import plotshow

from lib_E.diode_spice import TransientState, SteadyStatePIN

## ====================================
# Carrier Injection
## ====================================

## ====================================
# Global Variables
## ====================================


# N_scan = 100        # scan dot number

# # abrupt silicion-PIN
# N_A=1.0*1.0E18
# N_I=1.0E16      # assume n
# N_D=1.0E19

# q=1.6E-19
# ni=1.0E10

# epsilon=11.7*8.854E-14       # check     silicon relative permitivity 11.7
# Vt=0.0259       # kT/q

# tau=1.0       # us
# Lp= np.sqrt(Dp*tau) #sqrt(Dp taup), um
# Ln= np.sqrt(Dn*tau)

# x_i=1     # i area range
# # La=np.sqrt(2 * Lp**2  * Ln**2 / (Lp**2  + Ln**2))
# print("La is ",La)


# ============================
# Function
# ============================

class PINClass():
    def __init__(self):
        self.varinit()
        if g.analysisstate == "steady":
            self.volt = g.vmm
            if g.vinit not in g.vmm:
                self.volt = self.volt + [g.vinit]
                self.t= np.asarray(list(range(len(g.vmm)+1)))
            else:
                self.t= np.asarray(list(range(len(g.vmm))))
            self.volt=np.asarray(self.volt)
            self.volt,mycur,mypower = SteadyStatePIN(self.volt)         # get the diode voltage
            # print("Power(uW):",mypower)
        else:
            [self.t,self.volt]=TransientState()
        [self.p, self.n, self.minority, self.x]=self.SweepVolt(self.volt)           # enter in PN step

        if g.middlefigflag=="yes":
            plot3d_minority_pin(self.x,self.t,self.minority,"time")

        # self.volt=np.linspace(0.9,1.1,100)
        # [self.p, self.n, self.minority, self.x]=self.PINSweepVolt(self.volt)           # enter in PN step
        # plot3d_minority_pin(self.x,self.volt,self.minority,x_i)
        # plot3d_pin(self.x,self.volt,self.p,self.n,x_i)

        # plot3d_minority_pin(self.x,self.t,self.minority,"time")
        return

    def varinit(self):
        global q,  Da, La, V_M, epsilon_Si # Dp, Dn,
        # Provide safe defaults if missing
        if not hasattr(g, 'N_scan'):
            g.N_scan = 100
        if not hasattr(g, 'x_i'):
            g.x_i = 1.0

        q=g.q_elec
        Da=2*(g.Dn*g.Dp)/(g.Dn+g.Dp)
        La=np.sqrt(Da*g.tau)
        V_M=2 * g.Vt * (g.x_i/La)**2
        epsilon_Si=g.epsilon0 * g.epsilonrsi

    def W_func(self,V,na,nd):
        phi_bi=g.Vt*np.log(na*nd/1.0E20)

        phi=phi_bi-V       #0.0259V
        phi=phi.clip(min=0)         # set negtive number to zero

        N=na*nd/(na+nd)
        W=np.sqrt(2*epsilon_Si*phi/(q*N))*1.0E6      # unit: um
        W_Dp=nd* W/(na+nd)
        W_Dn=na* W/(na+nd)
        # print(W,W_Dp,W_Dn)
        return W_Dp, W_Dn

    def N_carrier_density(self,V):       # center at IN interrupt plain, N direction is postive direction
        n0=g.N_D
        p0=g.ni**2/n0
        [W_Dp, W_Dn]=self.W_func(V,g.N_I,g.N_D)

        x=np.linspace(0,2,g.N_scan)

        p=p0 * (np.exp(V/g.Vt)-1) * np.exp(-(x-W_Dn)/g.Lp) + p0
        p=p.clip(min=0)         # set negtive number to zero, couldn't have negtive concentration, check later

        n= [n0 if xx>=W_Dn else 0 for xx in x ]
        return p.tolist(),n,x

    def P_carrier_density(self,V):       # center at PI interrupt plain, P direction is postive direction
        p0=g.N_A                  # Approximation: thermal exitation for all doping atoms
        n0= g.ni**2/p0
        [W_Dp, W_Dn]=self.W_func(V,g.N_A,g.N_I)

        x=np.linspace(0,2,g.N_scan)

        # use locally computed W_Dp, avoid referencing missing Global_Var.W_Dp
        n=n0* np.dot( (np.exp(V/g.Vt)-1) , np.exp(-(x-W_Dp)/g.Ln) ) + n0

        n=n.clip(min=0)         # set negtive number to zero, couldn't have negtive concentration, check later
        # p= [p0 if x>W_Dp else 0]
        # p= [p0 if xx>W_Dp else 0 for xx in x ]
        p= [p0 if xx>=W_Dp else 0 for xx in x ]

        # print(type(p), type(n.tolist())) return p,n.tolist(),x           # n is numpy.ndarry, convert to list, like p
        return p,n.tolist(),x

    def F_func(self,d,La,V_M,Vt):
        k=d/La
        F=k*np.tanh(k)/np.sqrt(1-0.25* (np.tanh(k)**4)) * np.exp(-V_M/Vt)
        return F

    # def J_T_func(d,La,V_M,Vt):
    def J_T_func(self,V):
        Da=2*(g.Dn*g.Dp)/(g.Dn+g.Dp)
        J_T = 2*q * Da * g.ni / g.x_i * self.F_func(g.x_i,La,V_M,g.Vt) * np.exp(V/(2*g.Vt))
        return J_T

    def I_carrier_density(self,V):
        x=np.linspace(-g.x_i/2,g.x_i/2,g.N_scan)
        # Fix: tau is in ns, need to convert to s; also J_T may need unit adjustment
        # Original formula had unit mismatch causing 10^9 amplification
        tau_s = g.tau * 1e-9  # Convert ns to s
        n= tau_s * self.J_T_func(V) / (2*q*La) * ( np.cosh(x/La) / np.sinh(g.x_i/(2*La)) - np.sinh(x/La) / (2*np.cosh(g.x_i/(2*La))))
        # print("%.5f"%self.J_T_func(V))
        p=n
        return p.tolist(),n.tolist(),x

    def SweepVolt(self,Vlist):
        p=[]
        n=[]
        minority=[]
        for ii in range(0,len(Vlist)):
            [p_i,n_i,x_ilist]=self.I_carrier_density(Vlist[ii])
            V_P=g.Vt * np.log(p_i[0]*g.N_I/(g.ni**2))
            V_N=g.Vt * np.log(n_i[-1]/g.N_I)
            print(V_P,V_N)
            [p_p,n_p,x_plist]=self.P_carrier_density(V_P)
            [p_n,n_n,x_nlist]=self.N_carrier_density(V_N)

            p.append(p_p[::-1]+p_i+p_n)
            n.append(n_p[::-1]+n_i+n_n)
            minority.append(n_p[::-1]+ p_i+p_n)

        x=np.asarray([-x_plist[::-1]-g.x_i/2,x_ilist,x_nlist+g.x_i/2])
        return [p, n, minority, x]

# ============================
# Plot Function
# ============================

# def plot2dlog(p,n,x):
#     fig, ax = plt.subplots()
#     line1, = ax.semilogy(x, p,  linewidth=2,color="C1", label='hole density')
#     line2, = ax.semilogy(x, n, color="C0", label='electron density')
#     ax.legend(loc='upper right')
#     plt.show()
#     return

# def plot2d(p,n,x):
#     fig, ax = plt.subplots()

#     # dashes=[10,5,N_scan,5]
#     line1, = ax.plot(x, p,  linewidth=2,color="C1", label='hole density')

#     # line1.set_dashes(dashes)
#     # dashes=[30, 5, 10, 5],
#     line2, = ax.plot(x, n, color="C0", label='electron density')

#     ax.legend(loc='upper right')

#     plt.show()
#     return

# ============================
# Main
# ============================

# ======== P | I | N =========

if __name__=="__main__":
    PIN=PINClass()
