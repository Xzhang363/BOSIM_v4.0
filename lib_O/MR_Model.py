#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        MR_Model.py 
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

import Global_Var as g
if __name__=="__main__":
    g.init()
import numpy as np
import matplotlib.pyplot as plt

from lib_O.PhaseShifter_Model import PhaseShifterClass
from lib_O.Waveguide_Model import WaveguideClass
from lib_O.Coupler_Model import CouplerClass
from lib_O.plot3Do import *

from measure import thresholdpoint,risefalltime,plot_risefall,plot_ER, find_nearest, plot_eyediagram,plot_eyediagram_std

import matplotlib as mpl
if "xuanqi-seaborn" in mpl.style.available:
    mpl.style.use('xuanqi-seaborn')
else:
    print("matplotlib: use default style")

cmap=['C0','C1','C2','C3','C4','C5','C6','C7','C8','C9']

try:        # g.xylim_spec_fig may not exist
    color_spec_fig = g.color_spec_fig
except:
    color_spec_fig = cmap[0:len(g.vmm)]

class MRClass(CouplerClass,PhaseShifterClass):
    def __init__(self):    # 2 port, 1 coupler + ring
        PhaseShifterClass.__init__(self)
        CouplerClass.__init__(self)
        self.WG = WaveguideClass()

    def switch(self):       # 4 port, 2 coupler + ring
        Rmr_ratio = getattr(g, 'Rmr_ratio', 1.0)
        p_mr=np.exp(np.multiply(Rmr_ratio * np.pi*g.Rmr,self.k_ps) + np.multiply((1-Rmr_ratio) * np.pi*g.Rmr,self.WG.k_wg))

        E_drop = (self.k_cp**2) * p_mr / (1-(self.t_cp**2) * (p_mr**2)) * g.E_in
        E_pass = self.t_cp*(1+(self.k_cp**2-self.t_cp**2) * (p_mr**2)) / (1-(self.t_cp**2) * (p_mr**2)) * g.E_in
        self.I_drop = abs(E_drop)**2
        self.I_pass = abs(E_pass)**2
        self.I_pass_dB =10*np.log10(self.I_pass)
        self.I_drop_dB =10*np.log10(self.I_drop)

        self.eimlam = np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)+g.lam_shift * 1.E-3

    def switch_drop_max(self):
        # note: analytical equation to get the max drop power
        I_drop_max_ls = []
        radius_list = np.linspace(32, 33, int(1E3))
        # kab_cp_list = np.linspace(2,5,1E2)
        kab_cp_list = np.linspace(3.02,3.02,1)
        # len_cp_list = np.linspace(0.05,0.13,1E2)
        # for len_cp in len_cp_list:

        # to increase I_drop: you can try to increase the real k_ps and Rmr
        for kab_cp in kab_cp_list:
            g.kab_cp = kab_cp
            for Rmr in radius_list:
                g.Rmr = Rmr
                beta_cp = 2*np.pi*g.nref_cp/g.lam

                k_cp = 1j*np.sin(g.kab_cp*g.len_cp) * np.exp(1j*g.len_cp*beta_cp)
                t_cp = np.cos(g.kab_cp*g.len_cp) * np.exp(1j*g.len_cp*beta_cp)

                p_mr = np.exp( np.multiply(np.pi*g.Rmr,self.k_ps) )
                E_drop = (k_cp**2) * p_mr / (1-(t_cp**2) * (p_mr**2)) * g.E_in
                E_pass = self.t_cp*(1+(self.k_cp**2-self.t_cp**2) * (p_mr**2)) / (1-(self.t_cp**2) * (p_mr**2)) * g.E_in
                self.I_drop = abs(E_drop)**2
                self.I_pass = abs(E_pass)**2
                # eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)+g.lam_shift * 1.E-3
                self.I_pass_dB = 10*np.log10(self.I_pass)
                self.I_drop_dB = 10*np.log10(self.I_drop)
                I_drop_max_ls.append(np.max(self.I_drop))
            # print(np.max( I_drop_max_ls))

        ind = I_drop_max_ls.index(max(I_drop_max_ls))
        print("radius ",radius_list[ind])

        fig,ax = plt.subplots(1)
        ax.plot(radius_list, I_drop_max_ls)
        plt.show()

    def modulator(self):    # 2 port, 1 coupler + ring
        Rmr_ratio = getattr(g, 'Rmr_ratio', 1.0)
        p_mr = np.exp(np.multiply(Rmr_ratio*2*np.pi*g.Rmr,self.k_ps)+ np.multiply((1-Rmr_ratio) * 2* np.pi*g.Rmr,self.WG.k_wg))
        # E_2 = self.k_cp*E_in/(1-p_mr*self.t_cp)
        E_pass = (self.t_cp + p_mr*(self.k_cp**2-self.t_cp**2)) / (1-p_mr*self.t_cp) * g.E_in
        self.I_pass = abs(E_pass)**2
        self.I_pass_dB = 20*np.log10(abs(E_pass))          # dB

        self.eimlam = np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)+g.lam_shift * 1.E-3

        # # ===================3D===========================================
        # if g.middlefigflag=="yes":
            # label=['wavelength ($\mu m$)','time ($ps$)','$P_{out}$']
            # plot3d_xyz(self.eimlam,self.t,self.I_pass,label,title="MR-mod-3d")

        self.PLmax=[]
        self.PLmin=[]
        Imin_index=np.where(self.I_pass==self.I_pass.min())
        self.lam0ii = Imin_index[1][0]       # automatically choose wavelength

        for ii,vii in enumerate(g.vmm):
            if g.analysisstate=="transient":
                [vii_id,vii_approach]=find_nearest(self.volt,vii)
                self.PLmax.append(-min(self.I_pass[:,self.lam0ii]))
                self.PLmin.append(-max(self.I_pass[:,self.lam0ii]))
            elif g.analysisstate=="steady":
                vii_id=ii
                self.PLmax.append(-min(self.I_pass[vii_id]))
                self.PLmin.append(-max(self.I_pass[vii_id]))

    def temperaturespectrum(self):    # 2 port, 1 coupler + ring
        g.analysisstate="steady"
        # recommandation: reduce the wavelength sweepnum
        # only simulation the wavelength of g.lam0
        lam_min, lam_max, lam_num = g.lam_min, g.lam_max, g.lam_num     # record
        g.lam_min, g.lam_max, g.lam_num = g.lam0, g.lam0, 1
        g.lam = np.linspace(g.lam0, g.lam0, 1)

        tempr_list = np.linspace(283,333,int(3E2))           # 0 - 60 degree celsius
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        Pthru=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution
        Pdrop=np.empty([0,g.lam_num,len(g.vmm)+1])       # tempr X wavelength_resolution X voltage_resolution

        for ii,tempr_temp in enumerate(tempr_list):
            g.tempr=tempr_temp
            call(["rm","./data/temp/EIM/"+namestr])
            self.__init__()
            # self.switch()
            self.modulator()
            Pthru=np.concatenate((Pthru, np.asarray([self.I_pass.T])),axis=0)      # temp X wavelength_resolution X voltage_resolution
            # Pdrop=np.concatenate((Pdrop, np.asarray([self.I_drop.T])),axis=0)      # temp X wavelength_resolution X voltage_resolution

        fig = plt.figure(num=None, figsize=(14, 3), dpi=80, facecolor='w', edgecolor='k')
        ax = fig.add_subplot(111)

        for ii in range(0,len(Pthru[0,:,0])):
            try:
                # ax.plot(tempr_list - 273, Pdrop[:,ii,0],label="%d nm - %d V"%(1E3*g.lam0, g.vmm[0]),linewidth=3, color=cmap[2*ii])
                # ax.plot(tempr_list - 273, Pdrop[:,ii,-1],label="%d nm- %d V"%(1E3*g.lam0, g.vmm[-1]), linewidth=3, color=cmap[2*ii+1])
                ax.plot(tempr_list - 273, Pthru[:,ii,0],label="%d nm - %d V"%(1E3*g.lam0, g.vmm[0]),linewidth=3, color=cmap[2*ii])
                ax.plot(tempr_list - 273, Pthru[:,ii,-1],label="%d nm- %d V"%(1E3*g.lam0, g.vmm[-1]), linewidth=3, color=cmap[2*ii+1])
            except:
                print("limit the wavelength")

        ax.set_xlabel(r'Temperature ($^{\circ}$C)')
        ax.set_ylabel(r'$P_{drop}$ / $P_{in}$')
        plt.legend(loc="upper left",frameon=False)
        plt.show()
        # plotshow(fig=fig, title="s_tempr")

        g.analysisstate="transient"
        g.lam_min, g.lam_max, g.lam_num = lam_min, lam_max, lam_num # restore
        g.lam = np.linspace(g.lam_min, g.lam_max, lam_num)


    def spectrum(self):    # 2 port, 1 coupler + ring
        # ===================Spectrum====================================
        # Ensure data is prepared even if spectrum() is called directly
        try:
            _ = self.I_pass_dB
            _ = self.eimlam
        except AttributeError:
            # Compute modulation transfer first
            self.modulator()

        fig = plt.figure()
        ax = fig.add_subplot(111)

        try:        # g.xylim_spec_fig may not exist
            if g.xylim_spec_fig[0] == g.xylim_spec_fig[0]: # check not NaN
                ax.set_xlim(g.xylim_spec_fig[0],g.xylim_spec_fig[1])
            if g.xylim_spec_fig[2] == g.xylim_spec_fig[2]: # check not NaN
                ax.set_ylim(g.xylim_spec_fig[2],g.xylim_spec_fig[3])
        except:
            pass

        for ii,vii in enumerate(g.vmm):
            if g.analysisstate=="transient":
                [vii_id,vii_approach]=find_nearest(self.volt,vii)
            elif g.analysisstate=="steady":
                vii_id=ii
            if ii < len(color_spec_fig):
                # # ax.plot(1E3*eimlam,10*np.log10(I_pass[vii_id]),label=str(vii)+"V",linewidth=3,color=color_spec_fig[ii])
                ax.plot(1E3*self.eimlam,self.I_pass_dB[vii_id],label="$V_{bias}=$ %d V"%vii,linewidth=3,color=color_spec_fig[ii])
            else:
                ax.plot(1E3*self.eimlam,self.I_pass_dB[vii_id],label="$V_{bias}=$ %d V"%vii,linewidth=3)

            ax.set_xlabel('Wavelength (nm)')
            ax.set_ylabel('Normalized Transmission (dB)')
            ax.grid(color='gray', linestyle='--', linewidth=1)

        plt.legend(loc="center left")
        plotshow(title="MR-Transmission",fig=fig)

        # For Debug =====
        # minii=np.argmax(np.bincount(self.I_pass.argmin(axis=1)))
        # print("suggested lam0 is near "+"%.5f"%eimlam[minii])
        # print("SL_max is "+"%.5f"%min(self.I_pass[-1]))
        # ===============

    def eyediagram(self):    # 2 port, 1 coupler + ring
        # ===================Transient====================================
        # eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)
        # [lam0ii,lam0_app]=find_nearest(eimlam,g.lam0) # wavelength
        if g.analysisstate=="transient":
            plot_eyediagram_std(self.I_pass[:,self.lam0ii], title="MR-eye")
            # plot_eyediagram(self.t,self.I_pass[:,lam0ii],**kwargs)
        else:
            print("eyediagram only works in transient state simulation")

    def waveform(self):    # 2 port, 1 coupler + ring
        fig, ax = plt.subplots(1,1, figsize=(24, 2))
        kwargs={"title":"MR-risefall", "fig":fig}
        self.rstime, self.fltime = plot_risefall(self.t, self.I_pass[:,self.lam0ii], \
                    min(self.I_pass[:,self.lam0ii]), max(self.I_pass[:,self.lam0ii]), \
                        **kwargs)  # I_pass, time, specturm

    def checkER(self):
        # print(np.exp(np.multiply(2*np.pi*Rmr,self.k_ps[0])))
        # leftval=abs(np.exp(-1.j*self.k_ps*2*np.pi*Rmr))
        # print(leftval)
        rightval=np.cos(g.kab_cp*g.len_cp)*np.exp(-1.j*self.k_cp*g.len_cp)
        # print(rightval,np.abs(rightval),np.angle(rightval))
        # print(-np.log(np.abs(rightval))/(2*np.pi*Rmr))
        # print(np.angle(rightval)/(2*np.pi*Rmr))
        # print(np.log(-np.abs(leftval))/(2*np.pi))
        pass

    def PhaseEfficiency(self):
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.xaxis.set_tick_params(labelsize=12)
        ax.yaxis.set_tick_params(labelsize=12)
        ax.set_ylim(0,1)

        # lenlist=[6000,4000,2000]

        eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)+g.lam_shift*1.E-3
        [lam0ii,lam0_app]=find_nearest(eimlam,g.lam0)

        # @ vpp 3.5V
        pilen=[np.pi/(np.imag(self.k_ps[ii][lam0ii])-np.imag(self.k_ps[0][lam0ii])) for ii in range(0,len(self.volt)-1)]        # energy efficiency, not the same with MZI

        # pilen=[0.6*np.pi/np.imag(self.k_ps[ii][lam0ii]) for ii in range(0,len(self.volt)-1)]  # ?? phase efficiency ??
        phase_eff = [abs(pilen[ii] * self.volt[ii]/1E4)  for ii in range(0,len(self.volt)-1)]        # Vcm
        # ax.plot(abs(self.volt[:-1]),np.asarray(phase_eff),"o-",color="C0",label=)
        ax.plot(abs(self.volt[:-1]),np.asarray(phase_eff),"o-",color="C0")

        ax.set_xlabel('Reversed Bias (V)')
        ax.set_ylabel('Phase Efficiency (V$\cdot$cm)')

        plotshow(fig=fig,title="shiftphase")

    def ShiftPhase(self):
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax.xaxis.set_tick_params(labelsize=12)
        ax.yaxis.set_tick_params(labelsize=12)
        # ax.set_ylim(-0.1,1.2)

        lenlist=[6000,4000,2000]

        eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)+g.lam_shift*1.E-3
        [lam0ii,lam0_app]=find_nearest(eimlam,g.lam0)
        cmaplist=["C2","C3","black"]
        for lenii,cmapii in zip(lenlist,cmaplist):
            phaseshift=[(np.imag(self.k_ps[ii][lam0ii])-np.imag(self.k_ps[0][lam0ii])) * lenii/np.pi for ii in range(0,len(self.volt)-1)]
            ax.plot(abs(self.volt[:-1]),np.asarray(phaseshift),"o-",color=cmapii,label="%dmm"%(lenii/1000))
            # plt.plot(abs(self.volt),np.asarray(phaseshift)*0.75,"o-",color=cmapii,label="%dmm"%(lenii/1000))

        ax.set_xlabel('Applied Voltage (V)')
        ax.set_ylabel('Phase Shift ($\pi$)')

        plotshow(fig=fig,title="shiftphase")


def switchtest(I_dB_p,I_dB_d,eimlam,lam0_ii,vii):
    print("V=%d================="%(vii))
    Imin_ii=np.where(I_dB_p == I_dB_p.min())
    # Imin_ii=np.where(I_dB[vii_id] == I_dB[vii_id].min())
    # Imin_last_ii=np.where(I_dB[3] == I_dB[3].min())

    print("lam0=%.2fum"%(1E3*eimlam[Imin_ii]))
    SL=I_dB_p[Imin_ii]
    IL=I_dB_d[Imin_ii]

    PL=I_dB_p[lam0_ii]            # to the lam0
    # IL=I_dB_d[lam0_ii]            # to the lam0
    print("SL=%.2fdB"%(SL))
    print("IL=%.2fdB"%(IL))
    print("PL=%.2fdB"%(PL))
    # print("maximum:",10*np.log10(I_pass[0]).max())
    print("maximum:",I_dB_p.max())
    # print("ER=%.2fdB"%(IL))


def modtest(vii,vii_id):
    print("V=%d================="%(vii))
    Imin_ii=np.where(I_pass[vii_id] == I_pass[vii_id].min())
    Imin_last_ii=np.where(I_pass[3] == I_pass[3].min())

    print("lam0=%.2fum"%(1E3*eimlam[Imin_ii]))
    IL=10*np.log10(I_pass[vii_id]).max()
    IL_4V=10*np.log10(I_pass[vii_id][Imin_last_ii])
    SL=10*np.log10(I_pass[vii_id]).min()
    ER=SL-IL
    print("IL=%.2fdB"%(IL))
    print("IL-4V=%.2fdB"%(IL_4V))
    print("ER=%.2fdB"%(ER))

if __name__=="__main__":
    MR=MRClass()
    MR.modulator()
    MR.eyediagram()
    # MR.spectrum()
    # MR.switch()
    # MR.switch_drop_max()
    # MR.checkER()

