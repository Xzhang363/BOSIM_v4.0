#/***************************************************************************************************
#* File Name:        MZI_Model.py 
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

import numpy as np

import matplotlib.pyplot as plt
import os
import time
import Global_Var as g
# g.init()

from lib_O.PhaseShifter_Model import PhaseShifterClass
from lib_O.Waveguide_Model import WaveguideClass
from lib_O.Coupler_Model import CouplerClass
from lib_O.MMI_Model import MMIClass

from lib_O.plot3Do import *

from measure import plot_risefall,plot_ER,find_nearest, plot_eyediagram, plot_eyediagram_std

import h5py

cmap=['C0','C1','C2','C3','C4','C5','C6','C7','C8','C9','b','y']

if 'g.color_spec_fig' not in globals():
    color_spec_fig = cmap[0:len(g.vmm)]

# class MZIClass(MMIClass,PhaseShifterClass):
class MZIClass(MMIClass,CouplerClass,PhaseShifterClass):
    def __init__(self):
        # MMIClass.__init__(self)
        # PhaseShifterClass.__init__(self)
        if g.couplertype=="Coupler":
            self.CP=CouplerClass()
        else:
            self.MMI=MMIClass()

        self.PS=PhaseShifterClass()
        # self.WG=WaveguideClass()
        if g.middlefigflag=="yes":
            self.CalLength()
            self.ShiftPhase()
            self.SpectrumLenth()            # specific analysis to Bell

    def CalLength(self):
        self.length = abs( g.lam0 / 2 / (max(np.asarray(self.PS.neff)[:,11])-min(np.asarray(self.PS.neff)[:,11])))
        # print("Recommended Phaseshifter Length: %.5f um"%self.length)
        self.length = g.len_ps
        # print("Phaseshifter Length: %.5f um"%self.length)

    def switch(self):
        # MMIMatrix = np.zeros((lam_num,2,2),dtype=complex)
        # self.TransferMatrix = np.zeros((2*tsweepnum-1,lam_num,2,2),dtype=complex)
        self.TransferMatrix = np.zeros((len(self.PS.t),g.lam_num,2,2),dtype=complex)
        eimlam=np.linspace(self.PS.eimlam_min,self.PS.eimlam_max,self.PS.eimlam_num)+g.lam_shift*1.E-3

        for ii in range(0,g.lam_num):
            if g.couplertype=="MMI":
                MMIMatrix = np.matrix([[self.MMI.MMIOutput1[ii], self.MMI.MMIOutput2[ii]], [self.MMI.MMIOutput2[ii], self.MMI.MMIOutput1[ii]]])      # 3D-Matrix, MMIMatrix according to lambda
            # p_wg0 = np.exp((self.WG.k_wg[ii]) * (self.length+len_arm_diff))
            p_wg0 = np.exp((self.PS.k_ps[0][ii]+g.alpha_wg0-g.alpha_ps0) * (self.length+g.len_arm_diff))          # 0.00003 is arm difference, which will influence the ER
            # print(self.PS.k_ps[0][ii])
            for jj in range(0,len(self.PS.t)):
                p_ps = np.exp(self.PS.k_ps[jj][ii] * self.length)
                ArmMatrix=np.matrix([[p_ps, 0], [0, p_wg0]])
                if g.couplertype=="Coupler":
                    self.TransferMatrix[jj][ii] = (self.CP.CouplerMatrix[ii]).dot(ArmMatrix).dot((self.CP.CouplerMatrix[ii]))
                else:
                    self.TransferMatrix[jj][ii] = MMIMatrix.dot(ArmMatrix).dot(MMIMatrix)

        self.MZIout = np.square(abs(self.TransferMatrix))

        ''' Plot ---- 2 Port '''
        # type1_MMI=="2x2"
        fig = plt.figure()
        ax = fig.add_subplot(111)
        # if 'g.xylim_spec_fig' in globals():
        try:
            if g.xylim_spec_fig[0] == g.xylim_spec_fig[0]: # check not NaN
                ax.set_xlim(g.xylim_spec_fig[0],g.xylim_spec_fig[1])
            if g.xylim_spec_fig[2] == g.xylim_spec_fig[2]: # check not NaN
                ax.set_ylim(g.xylim_spec_fig[2],g.xylim_spec_fig[3])
        except:
            print("no xy lim")

        absOutput1=self.MZIout[:,:,0,0]
        absOutput2=self.MZIout[:,:,0,1]

        if g.middlefigflag == "yes":
            for ii,vii in enumerate(g.vmm):
                ax.plot(g.lam*1E3,10*np.log10(absOutput1[ii]),label="Bar",linewidth=2,color=color_spec_fig[ii])        #"C3")
                ax.plot(g.lam*1E3,10*np.log10(absOutput2[ii]),label="Cross",linewidth=2,color=color_spec_fig[ii])#"C0")
            ax.set_xlabel('Wavelength (nm)')
            ax.set_ylabel('Normalized Transmission (dB)')

            plotshow(fig=fig,title="MZI-spectrum-2port")

            [lam0ii,lam0_app]=find_nearest(eimlam,g.lam0)
            plot_risefall(self.PS.t,absOutput1[:,lam0ii],min(absOutput1[:,lam0ii]),max(absOutput1[:,lam0ii]))  # I_pass,  time, specturm

            minii=np.argmax(np.bincount(absOutput1.argmin(axis=1)))
            # plot_risefall(self.PS.t,absOutput1[:,minii],min(absOutput1[:,minii]),max(absOutput1[:,minii]),title="MZ_Transmission_t")  # I_pass,  time, specturm
            print("suggested lam0 is near "+"%.5f"%eimlam[minii])

        # ===================Spectrum====================================
        if g.middlefigflag == "yes":
            fig = plt.figure()
            ax = fig.add_subplot(111)

            # if 'g.xylim_spec_fig' in globals():     # check g.global or g.xylim     !!!
            try:
                if g.xylim_spec_fig[0] == g.xylim_spec_fig[0]: # check not NaN
                    ax.set_xlim(g.xylim_spec_fig[0],g.xylim_spec_fig[1])
                if g.xylim_spec_fig[2] == g.xylim_spec_fig[2]: # check not NaN
                    ax.set_ylim(g.xylim_spec_fig[2],g.xylim_spec_fig[3])
            except:
                print("no xy lim")


            for ii,vii in enumerate(g.vmm):
                [vii_id,vii_approach]=find_nearest(self.PS.volt,vii)
                ax.plot(1E3*eimlam,10*np.log10(absOutput1[vii_id]),label="%.1f"%(vii)+"V",linewidth=3,color=color_spec_fig[ii])

                ax.set_xlabel('Wavelength (nm)')
                ax.set_ylabel('Normalized Transmission (dB)')

                # print("Volt-%d========="%(vii_id))
                # print("Maximum %.3f dB"%(10*np.log10(absOutput1[vii_id]).max()))
                # print("Cross-Maximum %.3f dB"%(10*np.log10(absOutput2[vii_id]).max()))


            plotshow(fig=fig,title="MZ-Transmission")

        # =======================
        # Save Spectrum Data
        # =======================

        h5f=h5py.File('./data/temp/spectrum.h5','w')
        h5f.create_dataset('lam',data=g.lam)
        h5f.create_dataset('eimlam',data=eimlam)
        h5f.create_dataset('volt',data=self.PS.volt)
        h5f.create_dataset('time',data=self.PS.t)
        h5f.create_dataset('absOutput1',data=absOutput1)
        h5f.create_dataset('absOutput2',data=absOutput2)

        h5f.close()

        return

    def switch2d(self):
        self.TransferMatrix = np.zeros((g.lam_num,2,2),dtype=complex)

        phase=np.linspace(0,np.pi,20)
        self.p = 1
        p_ps = np.exp(-1j*phase)

        p_ps = [np.exp(-1j*0),np.exp(-1j*np.pi/2.),np.exp(-1j*np.pi)]

        for jj in range(0,len(p_ps)):
            absOutput0=[]
            # absOutput=[]
            for ii in range(0,g.lam_num):
                MMIMatrix = np.matrix([[self.MMI.MMIOutput1[ii], self.MMI.MMIOutput2[ii]], [self.MMI.MMIOutput2[ii], self.MMI.MMIOutput1[ii]]])      # 3D-Matrix, MMIMatrix according to lambda
                # ArmMatrix=np.matrix([[p_ps[jj], 1], [1, p_ps[jj]]])
                ArmMatrix=np.matrix([[p_ps[jj], 0], [0, 1]])
                # ArmMatrix=np.matrix([[self.PS.k_ps[jj][ii], 0], [0, self.PS.k_ps[jj][ii]]])
                self.TransferMatrix[ii] = MMIMatrix.dot(ArmMatrix).dot(MMIMatrix)

                absOutput0.append(abs(self.TransferMatrix[ii][0,0]) ** 2)
                # absOutput.append(abs(self.TransferMatrix[ii][1,0]) ** 2)

            plt.plot(g.lam,absOutput0)
            # plt.plot(lam,absOutput)

        plt.show()

    def modulator(self):
        self.TransferMatrix = np.zeros((len(self.PS.t),g.lam_num,2,2),dtype=complex)
        eimlam=np.linspace(self.PS.eimlam_min,self.PS.eimlam_max,self.PS.eimlam_num)+g.lam_shift*1.E-3
        # Ensure a usable wavelength index for plotting titles even in steady-state
        # Default to the grid point nearest to g.lam0; transient branch may override
        try:
            [lam0ii, _] = find_nearest(eimlam, g.lam0)
        except Exception:
            lam0ii = 0
        for ii in range(0,g.lam_num):
            if g.couplertype=="MMI":
                MMIMatrix = np.matrix([[self.MMI.MMIOutput1[ii], self.MMI.MMIOutput2[ii]], [self.MMI.MMIOutput2[ii], self.MMI.MMIOutput1[ii]]])      # 3D-Matrix, MMIMatrix according to lambda
            # p_wg0 = np.exp((self.WG.k_wg[ii]) * (g.len_ps+len_arm_diff))
            p_wg0 = np.exp((self.PS.k_ps[-1][ii]+g.alpha_wg0-g.alpha_ps0) * (g.len_ps+g.len_arm_diff))          # k_ps[1] initial voltage

            for jj in range(0,len(self.PS.t)):
                p_ps = np.exp(self.PS.k_ps[jj][ii] * g.len_ps)
                ArmMatrix=np.matrix([[p_ps, 0], [0, p_wg0]])
                # ArmMatrix=np.matrix([[p_ps, 0], [0, 1]])
                if g.couplertype=="Coupler":
                    self.TransferMatrix[jj][ii] = (self.CP.CouplerMatrix[ii]).dot(ArmMatrix).dot((self.CP.CouplerMatrix[ii]))
                else:
                    self.TransferMatrix[jj][ii] = MMIMatrix.dot(ArmMatrix).dot(MMIMatrix)

        self.MZIout = np.square(abs(self.TransferMatrix))
        absOutput1=self.MZIout[:,:,0,0]         # power
        absOutput2=self.MZIout[:,:,0,1]

        self.I_pass = 10*np.log10(abs(absOutput1))      # power in dB
        self.I_pass_2 = 10*np.log10(abs(absOutput2))

        self.PLmax = []
        self.PLmin = []
        for ii,vii in enumerate(g.vmm):
            if g.analysisstate=="transient":
                [vii_id,vii_approach]=find_nearest(self.PS.volt,vii)
            elif g.analysisstate=="steady":
                vii_id=ii
                self.PLmax.append(-min(self.I_pass[vii_id]))
                self.PLmin.append(-max(self.I_pass[vii_id]))

        if g.analysisstate=="transient":
            Imin_index=np.where(self.I_pass==self.I_pass.min())
            lam0ii = Imin_index[1][0]       # automatically choose wavelength, not use g.lam0
            self.PLmax_t=-min(self.I_pass[:,lam0ii])
            self.PLmin_t=-max(self.I_pass[:,lam0ii])

            # Normalize the power trace before plotting the eye diagram so that it
            # spans the available vertical range (0 -> off, 1 -> on).
            power_trace = absOutput1[:,lam0ii]
            self.P_on = float(np.max(power_trace))
            self.P_off = float(np.min(power_trace))
            dyn_range = self.P_on - self.P_off
            if dyn_range <= 0:
                eye_trace = np.zeros_like(power_trace)
            else:
                eye_trace = (power_trace - self.P_off) / dyn_range

            # Temporarily adjust the eye axis so the normalized waveform fully
            # occupies the vertical range regardless of the user's config.
            try:
                old_axis = list(g.eyeyaxisprofile)
            except AttributeError:
                old_axis = [-0.2, 1.0, 8.0]
                g.eyeyaxisprofile = old_axis[:]

            new_axis = [0.0, 1.0, old_axis[2] if len(old_axis) > 2 else 8.0]
            g.eyeyaxisprofile = new_axis
            try:
                plot_eyediagram_std(eye_trace,title="MZ-eye")
            finally:
                g.eyeyaxisprofile = old_axis
            # plot_eyediagram(self.PS.t,abs(absOutput1[:,lam0ii]),title="MZ-eye")
            self.rstime,self.fltime=plot_risefall(self.PS.t,absOutput1[:,lam0ii],min(absOutput1[:,lam0ii]),max(absOutput1[:,lam0ii]))  # I_pass,  time, specturm
            # self.rstime,self.fltime=plot_risefall(self.PS.t,self.I_pass[:,lam0ii],min(self.I_pass[:,lam0ii]),max(self.I_pass[:,lam0ii]))  # I_pass,  time, specturm

        # =======================
        # plot
        # =======================
        ''' Plot ---- 3D '''
        if g.middlefigflag == "yes":
            label=['wavelength ($\mu m$)','\n time ($ps$)','$P_{out}$']
            plot3d_xyz(g.lam,self.PS.t,absOutput1,label,title="S00_MZ_t")

        # plot_ER(lam,absOutput[tsweepnum],title="MZ_spectrum_1")
        # plot_ER(lam,absOutput[0],title="MZ_spectrum_0")

        # ii=0
        # while ii < tsweepnum+1:
        #     plt.plot(lam,10*np.log10(absOutput1[ii]),label="MZ_spectrum_Port1-"+"%.2f"%(self.PS.t[ii])+"ps")
        #     ii=ii+100
        # plotshow(title="MZI-spectrum-volt")

        ''' Plot ---- 2 Port '''
        if g.middlefigflag == "yes":
            fig = plt.figure()
            ax = fig.add_subplot(111)
            # if 'g.xylim_spec_fig' in globals():
            try:
                if g.xylim_spec_fig[0] == g.xylim_spec_fig[0]: # check not NaN
                    ax.set_xlim(g.xylim_spec_fig[0],g.xylim_spec_fig[1])
                if g.xylim_spec_fig[2] == g.xylim_spec_fig[2]: # check not NaN
                    ax.set_ylim(g.xylim_spec_fig[2],g.xylim_spec_fig[3])
            except:
                print("no xy lim")

            ax.plot(g.lam*1E3,10*np.log10(absOutput1[0]),label="Bar",linewidth=2,color="C3")
            ax.plot(g.lam*1E3,10*np.log10(absOutput2[0]),label="Cross",linewidth=2,color="C0")
            ax.set_xlabel('Wavelength (nm)')
            ax.set_ylabel('Normalized Transmission (dB)')

            plotshow(fig=fig,title="MZI-spectrum-2port")
            # plot_ER(lam,absOutput[tsweepnum],title="MZ_spectrum_1")

            # absOutput=self.MZIout[:,:,0,1]
            # plot3d_xyz(lam,self.PS.t,absOutput,label,title="S01_MZ_t")

            # absOutput=self.MZIout[:,:,1,0]
            # plot3d_xyz(lam,self.PS.t,absOutput,label,title="S10_MZ_t")

            # absOutput=self.MZIout[:,:,1,1]
            # plot3d_xyz(lam,self.PS.t,absOutput,label,title="S11_MZ_t")

            # kwargs=[{'color':"C0",'label':"Port 1"},{'color':"C1",'label':"Port 2"},{'title':"MMI"}]

            # [lam0ii,lam0_app]=find_nearest(eimlam,g.lam0)

            minii=np.argmax(np.bincount(absOutput1.argmin(axis=1)))
            # plot_risefall(self.PS.t,absOutput1[:,minii],min(absOutput1[:,minii]),max(absOutput1[:,minii]),title="MZ_Transmission_t")  # I_pass,  time, specturm
            print("suggested lam0 is near "+"%.5f"%eimlam[minii])

            # plt.plot(self.PS.t,absOutput[:,minii]) # ,min(absOutput[:,minii]),max(absOutput[:,minii]),title="MZ_Transmission_t")  # I_pass,  time, specturm
            # plt.show()

        # ===================Spectrum====================================
        fig = plt.figure()
        ax = fig.add_subplot(111)

        # if 'g.xylim_spec_fig' in globals():
        try:
            if g.xylim_spec_fig[0] == g.xylim_spec_fig[0]: # check not NaN
                ax.set_xlim(g.xylim_spec_fig[0],g.xylim_spec_fig[1])
            if g.xylim_spec_fig[2] == g.xylim_spec_fig[2]: # check not NaN
                ax.set_ylim(g.xylim_spec_fig[2],g.xylim_spec_fig[3])
        except:
            print("no xy lim")

        for ii,vii in enumerate(g.vmm):
            [vii_id,vii_approach]=find_nearest(self.PS.volt,vii)
            ax.plot(1E3*eimlam,10*np.log10(absOutput1[vii_id]),label="%.1f"%(vii)+"V",linewidth=3,color=color_spec_fig[ii])

            # print("Volt-%d\n"%(vii_id))
            # print("Maximum %.3f dB\n"%(10*np.log10(absOutput1[vii_id]).max()))
            # print("Cross-Maximum %.3f dB\n"%(10*np.log10(absOutput2[vii_id]).max()))
        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel('Normalized Transmission (dB)')
        # lam0ii is defined above; safe for steady or transient
        ax.set_title("Modulation Channel %.1f"%(1E3*eimlam[lam0ii]))
        ax.legend()  # 添加图例显示
        plotshow(fig=fig,title="MZ-Transmission")
        # =======================
        # Save Spectrum Data
        # =======================

        h5f=h5py.File('./data/temp/spectrum.h5','w')
        h5f.create_dataset('lam',data=g.lam)
        h5f.create_dataset('eimlam',data=eimlam)
        h5f.create_dataset('volt',data=self.PS.volt)
        h5f.create_dataset('time',data=self.PS.t)
        h5f.create_dataset('absOutput1',data=absOutput1)
        h5f.create_dataset('absOutput2',data=absOutput2)
        h5f.close()
        return

    def SpectrumLenth(self):
        fig = plt.figure()
        ax = fig.add_subplot(111)
        # ax.set_ylim(-0.1,1.2)

        # if 'g.xylim_spec_fig' in globals():
        # if 'xylim_spec_fig' in globals():
        try:
            if g.xylim_spec_fig[0] == g.xylim_spec_fig[0]: # check not NaN
                ax.set_xlim(g.xylim_spec_fig[0],g.xylim_spec_fig[1])
            if g.xylim_spec_fig[2] == g.xylim_spec_fig[2]: # check not NaN
                ax.set_ylim(g.xylim_spec_fig[2],g.xylim_spec_fig[3])
        except:
            print("no xy lim")

        lenlist=[2000,4000,6000]
        waveshiftlist=[2,-3,-4]        # thermal
        len_armdiff_list=[40,40,40]
        cmaplist=["C0","C2","C3"]

        self.TransferMatrix = np.zeros((len(self.PS.t),g.lam_num,2,2),dtype=complex)
        eimlam=np.linspace(self.PS.eimlam_min,self.PS.eimlam_max,self.PS.eimlam_num)+g.lam_shift*1.E-3

        for lenii,len_armdiff_ii,waveshift_ii,cmapii in zip(lenlist,len_armdiff_list,waveshiftlist,cmaplist):
            for ii in range(0,g.lam_num):
                if g.couplertype=="MMI":
                    MMIMatrix = np.matrix([[self.MMI.MMIOutput1[ii], self.MMI.MMIOutput2[ii]], [self.MMI.MMIOutput2[ii], self.MMI.MMIOutput1[ii]]])      # 3D-Matrix, MMIMatrix according to lambda
                p_wg0 = np.exp((self.PS.k_ps[0][ii]+g.alpha_wg0-g.alpha_ps0) * (lenii+len_armdiff_ii))          # 0.00003 is arm difference, which will influence the ER
                for jj in range(0,len(self.PS.t)):
                    p_ps = np.exp(self.PS.k_ps[jj][ii] * lenii)
                    ArmMatrix=np.matrix([[p_ps, 0], [0, p_wg0]])
                    if g.couplertype=="Coupler":
                        self.TransferMatrix[jj][ii] = (self.CP.CouplerMatrix[ii]).dot(ArmMatrix).dot(self.CP.CouplerMatrix[ii])
                    else:
                        self.TransferMatrix[jj][ii] = MMIMatrix.dot(ArmMatrix).dot(MMIMatrix)

            self.MZIout = np.square(abs(self.TransferMatrix))

            absOutput1=self.MZIout[:,:,0,0]
            absOutput2=self.MZIout[:,:,0,1]

            for ii,vii in enumerate(g.vmm):
                [vii_id,vii_approach]=find_nearest(self.PS.volt,vii)
                ax.plot(1E3*eimlam + waveshift_ii,10*np.log10(absOutput1[vii_id]),label="%d"%(lenii/1E3)+"mm",linewidth=3,color=cmapii)

        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel('Normalized Transmission (dB)')
        plotshow(fig=fig,title="specturm-len")
        # plt.show()

    def ShiftPhase(self):
        fig = plt.figure()
        ax = fig.add_subplot(111)

        lenlist=[6000,4000,2000]

        eimlam=np.linspace(self.PS.eimlam_min,self.PS.eimlam_max,self.PS.eimlam_num)+g.lam_shift*1.E-3
        [lam0ii,lam0_app]=find_nearest(eimlam,g.lam0)
        cmaplist=["C2","C3","black"]
        for lenii,cmapii in zip(lenlist,cmaplist):
            phaseshift=[(np.imag(self.PS.k_ps[ii][lam0ii])-np.imag(self.PS.k_ps[0][lam0ii])) * lenii/np.pi for ii in range(0,len(self.PS.volt)-1)]
            ax.plot(abs(self.PS.volt[:-1]),np.asarray(phaseshift),"o-",color=cmapii,label="%dmm"%(lenii/1000))
            # plt.plot(abs(self.PS.volt),np.asarray(phaseshift)*0.75,"o-",color=cmapii,label="%dmm"%(lenii/1000))

        ax.set_xlabel('Applied Voltage (V)')
        ax.set_ylabel('Phase Shift ($\pi$)')

        plotshow(fig=fig,title="shiftphase")

# test-bench
if __name__ == '__main__':
    ''' Basic Parameters '''
    start_time=time.time()
    # lam0 = 1.55     # Design ceter wavelength

    # width0 = 0.45   # data/output waveguide width, width_MMI_wg
    # width = 3       # MMI coupler width, width_MMI
    # thickness = 0.22    # data/output waveguide thickness, t_wg_MMI
    # offset = width / 4  # the distance between the center of MMI and the center of data/output waveguide, d_MMI
    # propagation_loss = 2  # propagation loss, dB/cm

    # set switching method and related parameters
    # arg = {'switching_method': 'carrier-injection', 'delta_Ne': 4e17, 'delta_Nh': 4e17}
    # arg = {'switching_method': 'thermal', 'delta_T': 50}
    # DModel.DaulStateSpectrum(lam,lam_range,Loss_on,Loss,Xtalk1,Xtalk2)

    MZI = MZIClass()
    # MZI.switch2d()
    # MZI.switch()
    MZI.modulator()

    print("--- %s seconds ---" % (time.time() - start_time))
    print('\n************************ Simulation End ***********************\n')
