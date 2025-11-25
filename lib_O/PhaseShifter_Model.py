#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        PhaseShifter_Model.py 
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

import numpy as np
import Global_Var as g
# g.init()
from lib_O.plot3Do import *
from BEE_Model import BEEClass

from subprocess import call
from bisect import bisect
from measure import mshow, find_nearest
import matplotlib.pyplot as plt

import os

labelftsize=18

class PhaseShifterClass(BEEClass):
    def __init__(self):
        BEEClass.__init__(self)
        self.ThermalOptical()
        self.PlasmaDispersion()

        self.EIMdata_exec()
        self.EIMdata_load()

        self.alpha_ps = g.alpha_ps0+self.delta_alpha            # error: smaller than 0.01, now delta_n is very small

        self.k_ps=[]
        eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)
        if g.edevtype=="PN":
            self.PNEIM(self.W_Dp,self.W_Dn,g.offset_pn_ps)        # PN Interface location
            [wii_l,wiival_l]=find_nearest(np.concatenate((self.x),axis=0),-g.offset_pn_ps-g.rib_width_ps/2.)    # leftbound width
            [wii_r,wiival_r]=find_nearest(np.concatenate((self.x),axis=0),g.rib_width_ps/2.-g.offset_pn_ps)    # rightbound width
            self.alpha_ps_avr=[]
            for tii in range(0,len(self.t)):
                try:
                    beta_ps = np.multiply(2.0*np.pi,self.neff_t[tii]/eimlam) # wavenumber, alpha, attenuation/absourption coefficient
                except:
                    __import__('pdb').set_trace()
                alpha_ps_temp=sum(self.alpha_ps[tii][wii_l:wii_r+1])/(wii_r+1.-wii_l)
                self.alpha_ps_avr.append(alpha_ps_temp*g.alpha_wd*g.alpha_absorp)          # alpha_ps_avr for MZI
                self.k_ps.append(np.subtract(1.0j*beta_ps, alpha_ps_temp*g.alpha_absorp))     #propagation constant k, book /2, intensity I ~ e^(-alpha z)

        elif g.edevtype=="PIN":
            self.PINEIM(g.n_ps+self.delta_nref[:,int(1.5*g.wsweepnum)])         # change 150
            alpha_ps_avr=[]
            for tii in range(0,len(self.t)):
                beta_ps = np.multiply(2.0*np.pi,self.neff_t[tii]/eimlam) # wavenumber, alpha, attenuation/absourption coefficient
                alpha_ps_temp=self.alpha_ps[tii][int(1.5*g.wsweepnum)]      # TODO, figure out the factor, 1.5
                # Fix: Apply absorption scaling factor like PN case to prevent excessive attenuation
                self.k_ps.append(np.subtract(1.0j*beta_ps, alpha_ps_temp*g.alpha_absorp))     #propagation constant k, book /2, intensity I ~ e^(-alpha z)
        return

    def PlasmaDispersion(self):        # Refractive Index + Absroption
        # Nature-Photonics Silicon-optical-modulators
        # 1.55um
        # Δn = Δn_e + Δn_h = −[8.8 × 10^-22 × Δn_e + 8.5 × 10^-18 × (Δn_h)^0.8]
        # Δα = Δα_e + Δα_h = 8.5 × 10^-18 × Δn_e + 6.0 × 10^-18 × Δn_h          # unit :cm^-1
        # 1.3um
        # Δn = Δn_e + Δn_h = −[6.2 × 10^-22 × Δn_e + 6.0 × 10^-18 × (Δn_h)^0.8]
        # Δα = Δα_e + Δα_h = 6.0 × 10^-18 × Δn_e + 4.0 × 10^-18 × Δn_h

        sigma_ne=-8.8E-22
        sigma_nh=-8.5E-18

        sigma_ae=8.5E-18
        sigma_ah=6.0E-18

        self.n_ps_NA = g.n_ps + sigma_nh * (g.N_A ** 0.8)       # P-area
        self.n_ps_ND = g.n_ps + sigma_ne * g.N_D                # N-area
        self.alpha_ps_NA = g.alpha_ps0 + sigma_ah * g.N_A
        self.alpha_ps_ND= g.alpha_ps0 + sigma_ae * g.N_D

        delta_p= [np.subtract(x,0) for x in self.p[:]]
        delta_n= [np.subtract(x,0) for x in self.n[:]]

        self.delta_nref_e= np.multiply(delta_n,sigma_ne)
        self.delta_nref_h= np.multiply(np.sign(delta_p),np.multiply(np.power(np.abs(delta_p),0.8), sigma_nh ))          # x^0.8, x>0

        self.delta_alpha_e=np.multiply(delta_n,sigma_ae)
        self.delta_alpha_h=np.multiply(delta_p,sigma_ah)

        self.delta_nref=np.add(self.delta_nref_e , self.delta_nref_h)
        self.delta_alpha=np.add(self.delta_alpha_e , self.delta_alpha_h)*1.0e-4         # cm^-1 to um

        # --- Figure ----
        if getattr(g, 'middlefigflag', 'no')=="yes":
            label=[r'width ($\mu m$)',r'time ($ps$)',r'$\Delta p$']
            plot3d_xyz(mshow(np.concatenate((self.x),axis=0),[100,0,0]),self.t,mshow(np.asarray(delta_p),[100,1,0]),label,title="delta_np")
            label=[r'width ($\mu m$)',r'time ($ps$)',r'$\Delta n$']
            plot3d_xyz1z2(mshow(np.concatenate((self.x),axis=0),[100,0,0]),self.t,mshow(np.asarray(self.delta_nref_h),[100,1,0]),mshow(np.asarray(self.delta_nref_e),[100,1,0]),label,title="delta_np")
            label=[r'width ($\mu m$)',r'time ($ps$)',r'\n $\Delta alpha (\mu m^{-1})$']
            # Ensure x, y, z are 2D-compatible for 3D plotting
            x_flat = mshow(np.concatenate((self.x),axis=0), [100,0,0])
            alpha_2d = np.asarray(self.delta_alpha) + g.alpha_ps0
            z_alpha = mshow(alpha_2d, [100,1,0])
            plot3d_xyz(x_flat, self.t, z_alpha, label, title="absorption_PS_t_3D")

    def ThermalOptical(self):
        # alpha_T_Si=1.86E-4      # Guha-athermal, SiN 2E-5, SiO2 1E-5, TiO2 -1E-4, SrTiO3 -1E-5, thermo-optical
        alpha_T_Si=9.48E-5+3.47E-7*g.tempr-1.49E-10*(g.tempr**2)      # Guha-athermal, SiN 2E-5, SiO2 1E-5, TiO2 -1E-4, SrTiO3 -1E-5, thermo-optical
        # http://sci-soft.com/product/filmtek-4000/
        # SiO2 1.5E-5: amatya_2007
        alpha_T_SiO2=7.88E-6
        self.delta_nref_t_Si=alpha_T_Si*(g.tempr-300)
        self.delta_nref_t_SiO2=alpha_T_SiO2*(g.tempr-300)

        g.n_ps=g.n_ps0+self.delta_nref_t_Si
        g.n_clad=g.n_clad0+self.delta_nref_t_SiO2
        g.n_sub=g.n_sub0+self.delta_nref_t_SiO2

        self.alpha_T_Si = alpha_T_Si

    def PNEIM(self,wp,wn,loc):        # Effective Index method
        eimwidth=np.linspace(self.eimwidth_min,self.eimwidth_max,self.eimwidth_num)
        self.neff_t = []
        wiiindex=[]

        for wpii in wp:
            if wpii>self.eimwidth_max:
                self.neff_t.append(self.neff[-1])
                wiiindex.append(self.eimwidth_num-1)
            elif wpii<self.eimwidth_min:
                self.neff_t.append(self.neff[0])
                wiiindex.append(0)
            else:
                [wii_approch,width_app]=find_nearest(eimwidth,wpii)
                self.neff_t.append(self.neff[wii_approch])
                wiiindex.append(wii_approch)

        if getattr(g, 'middlefigflag', 'no')=="yes":
            eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)
            label=[r'wavelength ($\mu m$)',r'\n time ($ps$)',r'$n_{eff}$']
            self.neff_t=np.asarray(self.neff_t)     # neff_t to np.array

            plot3d_xyz(eimlam,self.t,self.neff_t,label,title="neff_PS_t_3D")   # z=column: len(x), row: len(y)

            fig,ax=plt.subplots(1)
            ax.plot(self.t,eimwidth[wiiindex],".")   # z=column: len(x), row: len(y)
            ax.set_xlabel('time/index', fontsize=labelftsize, fontweight='bold')
            ax.set_ylabel('EIM width', fontsize=labelftsize, fontweight='bold')
            plotshow(title="PS_eimwidth",fig=fig)

            fig,ax=plt.subplots(1)
            ax.plot(self.t,self.neff_t[:,int(g.lam_num/2)])   # z=column: len(x), row: len(y)
            ax.set_xlabel('voltage / index', fontsize=labelftsize, fontweight='bold')
            ax.set_ylabel('$n_{eff}$', fontsize=labelftsize, fontweight='bold')
            plotshow(title="PhaseShifter-lam0",fig=fig)

    def PINEIM(self,na):        # Effective Index method
        eimna=np.linspace(self.eimna_min,self.eimna_max,self.eimna_num)
        self.neff_t = []
        for naii in na:
            if naii>self.eimna_max:
                self.neff_t.append(self.neff[-1])
            elif naii<self.eimna_min:
                self.neff_t.append(self.neff[0])
            else:
                [na_approach,na_app]=find_nearest(eimna,naii)
                self.neff_t.append(self.neff[na_approach])

        if getattr(g, 'middlefigflag', 'no')=="yes":
            eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)
            label=[r'wavelength ($\mu m$)',r'\n time ($ps$)',r'$n_{eff}$']
            plot3d_xyz(eimlam,self.t,self.neff_t,label,title="neff_PS_t_3D")   # z=column: len(x), row: len(y)

    def EIMdata_exec(self):        # Effective Index method
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        if os.path.isfile("./data/temp/EIM/"+namestr):
            return

        f_psprofile=open("EIM/psprofile_temp.txt",'w')

        if g.edevtype=="PN":
            f_psprofile.write("ns\t"+str(g.n_sub)+"\n")
            f_psprofile.write("nf\t"+str(self.n_ps_NA)+"\n")        # Error Here
            f_psprofile.write("nc\t"+str(g.n_clad)+"\n")
            f_psprofile.write("w\t"+str(g.rib_width_ps)+"\n")
            f_psprofile.write("h\t"+str(g.h_film_ps)+"\n")
            f_psprofile.write("d\t"+str(g.d_etch_ps)+"\n")
            f_psprofile.write("hc\t"+str(g.h_clad_ps)+"\n")

            f_psprofile.write("lambda_min\t"+str(g.lam_min)+" // min wavelength\n")
            f_psprofile.write("lambda_max\t"+str(g.lam_max)+" // max wavelength\n")
            f_psprofile.write("lambda_SweepNum\t"+str(g.lam_num)+" // number\n")
            f_psprofile.write("devtype "+g.pntype.lower()+"\n")

            f_psprofile.write("npratio\t"+str(g.N_A/g.N_D)+" // offset\n")      # TODO, assert(offset=width/2)
            f_psprofile.write("pdwidth_min\t"+str(1.E-6)+" // min wavelength\n")
            # f_psprofile.write("pdwidth_max\t"+str(rib_width_ps/2.)+" // max wavelength\n")
            f_psprofile.write("pdwidth_max\t"+str(max(self.W_Dp))+" // max depletion width\n")

            f_psprofile.write("pdwidth_SweepNum\t"+str(int(g.pdwidth_num))+" // number\n")

            na=g.n_ps+self.delta_nref.max()   # NEW, TODO, use different na, PN, is different [int(tsweepnum)]
            f_psprofile.write("na\t"+str(na)+" // min wavelength\n")
            f_psprofile.write("nab\t"+str(na)+" // min wavelength\n")
            if g.pntype[:-1].lower()=="wrapped-":
                f_psprofile.write("hori_offset\t"+str(g.offset_pn_hori_ps)+" // offset\n")      # TODO, assert(offset=width/2)
                f_psprofile.write("vert_offset\t"+str(g.offset_pn_vert_ps)+" // offset\n")      # TODO, assert(offset=width/2)
            else:
                f_psprofile.write("offset\t"+str(g.offset_pn_ps)+" // offset\n")      # TODO, assert(offset=width/2)
            f_psprofile.close()
            if g.pntype[:-1].lower()=="wrapped-":
                call(["./EIM/wpneim-p.exe",'-i','./EIM/psprofile_temp.txt','>/dev/null'])
            else:
                call(["./EIM/pneim-p.exe",'-i','./EIM/psprofile_temp.txt','>/dev/null'])

            # eimstr="""
# ns   1.45   // substrate refractive index
# nf   3.45   // guiding film, refractive index
# nc   1.0    // cover: air

# w    0.4    // rib width
# h    0.30   // film height
# d    0.250  // etching depth
# hc   1.0    // cladding height

# devtype horizontal
# offset 0.2              // x or y offset to center, PN interface
# pdwidth_min -0.000          // min wavelength
# pdwidth_max -0.4         // max wavelength
# pdwidth_SweepNum 500    // number

# //lambda_min 1.555  // min wavelength
# //lambda_max 1.565 // max wavelength
# //lambda_SweepNum 100    // number

# na   3.455   // active region, refractive index
# nab  3.455   // active region2, refractive index
# """
            # f_psprofile.write(eimstr)

        elif g.edevtype=="PIN":
            f_psprofile.write("ns\t"+str(g.n_sub)+"\n")
            f_psprofile.write("nf\t"+str(g.n_ps)+"\n")
            f_psprofile.write("nc\t"+str(g.n_clad)+"\n")

            f_psprofile.write("w\t"+str(g.rib_width_ps)+"\n")
            f_psprofile.write("h\t"+str(g.h_film_ps)+"\n")
            f_psprofile.write("d\t"+str(g.d_etch_ps)+"\n")
            f_psprofile.write("hc\t"+str(g.h_clad_ps)+"\n")

            f_psprofile.write("lambda_min "+str(g.lam_min)+" // min wavelength\n")
            f_psprofile.write("lambda_max "+str(g.lam_max)+" // max wavelength\n")
            f_psprofile.write("lambda_SweepNum "+str(g.lam_num)+" // number\n")

            f_psprofile.write("na_min "+str(min(g.n_ps+self.delta_nref[:,int(1.5*g.wsweepnum)]))+" // min wavelength\n")
            f_psprofile.write("na_max "+str(max(g.n_ps+self.delta_nref[:,int(1.5*g.wsweepnum)]))+" // max wavelength\n")
            f_psprofile.write("na_SweepNum "+str(g.nasweepnum)+" // number\n")

            # eimstr="""
# ns  1.45
# nf  3.45
# nc  1.45
# w   0.45
# h   0.3
# d   0.25
# hc  1.0
# lambda_min 1.55         // min wavelength
# lambda_max 1.55         // max wavelength
# lambda_SweepNum 1       // number
# na_min 3.44986404665    // min wavelength
# na_max 3.45             // max wavelength
# na_SweepNum 100.0       // number
# """

            # f_psprofile.write(eimstr)

            f_psprofile.close()
            call(["./EIM/pineim.exe",'-i','./EIM/psprofile_temp.txt','>/dev/null'])
        call(["mv",'output.txt','./data/temp/EIM/'+namestr])

    def EIMdata_load(self):        # Effective Index method
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        print(f"output: {namestr}")
        with open("./data/temp/EIM/"+namestr,"r") as eimfile:
            lines=eimfile.readlines()

        # sanitize lines and split robustly
        text_lines=[ln.strip() for ln in lines if ln.strip()!=""]

        self.neff=[]

        # wavelength header (second line)
        readdata=text_lines[1].split()
        self.eimlam_min=float(readdata[0])
        self.eimlam_max=float(readdata[1])
        self.eimlam_num=int(float(readdata[2]))
        eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)

        # dimension header (first line)
        readdata=text_lines[0].split()
        if g.edevtype == "PN":
            self.eimwidth_min=float(readdata[0])
            self.eimwidth_max=float(readdata[1])
            self.eimwidth_num=int(float(readdata[2]))

            # gather all remaining numeric tokens after the two header lines
            tokens=[]
            for ln in text_lines[2:]:
                tokens.extend(ln.split())

            # convert to floats safely
            try:
                data=[float(x) for x in tokens]
            except ValueError:
                data=[float(x) for x in tokens if x!=""]

            total_expected=self.eimwidth_num*self.eimlam_num
            rows_actual=min(self.eimwidth_num, len(data)//self.eimlam_num)
            if rows_actual<self.eimwidth_num:
                print(f"[WARN] EIM PN data rows {rows_actual} < expected {self.eimwidth_num}; reshaping available data.")

            data=data[:rows_actual*self.eimlam_num]
            for i in range(rows_actual):
                row=data[i*self.eimlam_num:(i+1)*self.eimlam_num]
                self.neff.append(row)

            # rebuild width axis to match actual rows parsed
            self.eimwidth=np.linspace(self.eimwidth_min,self.eimwidth_max,rows_actual)
            # synchronize count for downstream consumers (PNEIM)
            self.eimwidth_num = rows_actual
            if self.eimwidth_num <= 0:
                raise ValueError("EIMdata_load: no PN EIM rows parsed; check EIM output or config.")

            if getattr(g, 'middlefigflag', 'no')=="yes":
                label=[r'wavelength ($\mu m$)',r'\n deplation width ($\mu m$)',r'$n_{eff}$']
                plot3d_xyz(eimlam,self.eimwidth,np.asarray(self.neff),label,title='neff_PS_w_3D')   # z=column: len(x), row: len(y)

        elif g.edevtype == "PIN":
            self.eimna_min=float(readdata[0])
            self.eimna_max=float(readdata[1])
            self.eimna_num=int(float(readdata[2]))

            tokens=[]
            for ln in text_lines[2:]:
                tokens.extend(ln.split())
            try:
                data=[float(x) for x in tokens]
            except ValueError:
                data=[float(x) for x in tokens if x!=""]

            rows_actual=min(self.eimna_num, len(data)//self.eimlam_num)
            if rows_actual<self.eimna_num:
                print(f"[WARN] EIM PIN data rows {rows_actual} < expected {self.eimna_num}; reshaping available data.")

            data=data[:rows_actual*self.eimlam_num]
            for i in range(rows_actual):
                row=data[i*self.eimlam_num:(i+1)*self.eimlam_num]
                self.neff.append(row)

            # synchronize count for downstream consumers (PINEIM)
            self.eimna_num = rows_actual
            if self.eimna_num <= 0:
                raise ValueError("EIMdata_load: no PIN EIM rows parsed; check EIM output or config.")

            if getattr(g, 'middlefigflag', 'no')=="yes":
                eimna=np.linspace(self.eimna_max,self.eimna_min,rows_actual)
                label=[r'wavelength ($\mu m$)',r'\n $n_I$',r'$n_{eff}$']
                plot3d_xyz(eimlam,eimna,np.asarray(self.neff),label,title='neff_PS_w_3D')   # z=column: len(x), row: len(y)

    def PhaseEfficiency(self):
        # vpp=3.5
        # vpp=2.4
        # vpp=3.5
        vpp=1.0
        # v_bias= np.linspace(0,-3.5,8)
        # v_bias= np.linspace(-3,-3.5,2)
        # v_bias= np.linspace(-2,-3,3)
        v_bias= np.linspace(0,-3.5,8)
        # v_bias= [-2]

        # hori_offset_list= np.linspace(-0.2,0.2,5)

        # vert_offset_list= np.linspace(-0.1,0.1,3)
        # vert_offset_list= np.linspace(-0.15,0.15,4)
        # vert_offset_list= np.linspace(-0.17,0.17,3)
        # vert_offset_list= np.linspace(-0.15,0.15,9)
        vert_offset_list= np.linspace(-0.15,0.15,31)
        # hori_offset_list= np.linspace(-0.2,0.2,4)
        hori_offset_list= np.linspace(-0.18,0.18,5)

        eimlam=np.linspace(self.eimlam_min,self.eimlam_max,self.eimlam_num)+g.lam_shift*1.E-3
        [lam0ii,lam0_app]=find_nearest(eimlam,g.lam0)

        # @ vpp 3.5V
        # for hori_offset_ii in hori_offset_list:

        for vv_ii, vert_offset_ii in enumerate(vert_offset_list):
            g.offset_pn_vert_ps=vert_offset_ii

            # fig = plt.figure(figsize=(10.40,19.80),facecolor='w')
            # fig = plt.figure(figsize=(10.40,15.80),facecolor='w')
            fig = plt.figure(figsize=(20,6),facecolor='w')
            # fig = plt.figure()
            ax=[]
            for ii in range(0,3):
                # ax.append(fig.add_subplot(211+ii))
                ax.append(fig.add_subplot(131+ii))
                ax[ii].xaxis.offsetText.set_fontsize(labelftsize)
                ax[ii].tick_params(labelsize=12)
                ax[ii].spines['top'].set_visible(False)
                ax[ii].spines['right'].set_visible(False)

            ax[0].set_ylim(0,2)
            ax[1].set_ylim(0,7E-4)
            # ax[2].set_ylim(0,1)
            for offset_ii in hori_offset_list:
                # g.vert_offset
                # g.offset_pn_vert_ps=vert_offset_ii
                g.offset_pn_hori_ps=offset_ii
                phase_eff =[]
                deltaneff_list=[]
                n1_list=[]

                for ii, vii in enumerate(v_bias):
                    # namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
                    # call(["rm","./data/temp/EIM/"+namestr])
                    call("rm ./data/temp/EIM/*",shell=True)
                    # g.vmm = [vii-vpp/2., vii+vpp/2.]
                    g.vmm = [vii-vpp/2., vii, vii+vpp/2.]
                    g.lam_min = g.lam0
                    g.lam_max = g.lam0
                    g.lam_num = 1
                    self.__init__()
                    # pilen=[np.pi/(np.imag(self.k_ps[ii][lam0ii])-np.imag(self.k_ps[0][lam0ii])) for ii in range(0,len(self.volt)-1)]        # energy efficiency, not the same with MZI
                    # pilen=np.pi/(np.imag(self.k_ps[1][lam0ii])-np.imag(self.k_ps[0][lam0ii]))  # energy efficiency, not the same with MZI
                    # print(np.imag(self.k_ps[1][0]))
                    pilen=np.pi/(np.imag(self.k_ps[2][0])-np.imag(self.k_ps[0][0]))  # energy efficiency, not the same with MZI
                    phase_eff.append(abs(pilen * vpp/1E4))   # Vcm
                    deltaneff_list.append(self.neff[-1][0]-self.neff[0][0])
                    n1_list.append(self.neff[1][0])     # middle
                # ax.plot(abs(self.volt[:-1]),np.asarray(phase_eff),"o-",color="C0",label=)
                # ax.plot(abs(self.volt[:-1]),np.asarray(phase_eff),"o-",color="C0")
                # ax.plot(abs(v_bias),np.asarray(phase_eff),"o-",color="C0")
                # ax.plot(-v_bias,np.asarray(phase_eff),"o-",color=cmapls[ii])
                ax[0].plot(-v_bias,np.asarray(phase_eff),"o-",label="%.2f um"%offset_ii)
                ax[1].plot(-v_bias,np.asarray(deltaneff_list),"o-",label="%.2f um"%offset_ii)
                ax[2].plot(-v_bias,np.asarray(n1_list),"o-",label="%.2f um"%offset_ii)

            plt.suptitle("Vertical Offset: %.2f um"%vert_offset_ii, fontsize=20)

            ax[0].set_xlabel('Reversed Bias (V)', fontsize=18)
            ax[0].set_ylabel(r'Phase Efficiency (V$\cdot$cm)', fontsize=18)

            ax[1].set_xlabel('Reversed Bias (V)', fontsize=18)
            ax[1].set_ylabel(r'$\Delta n_{eff}$', fontsize=18)

            ax[2].set_xlabel('Reversed Bias (V)', fontsize=18)
            ax[2].set_ylabel('$n_{eff}$', fontsize=18)

            ax[0].legend(loc="upper left", fontsize=labelftsize-3)
            ax[1].legend(loc="upper left", fontsize=labelftsize-3)
            ax[2].legend(loc="upper left", fontsize=labelftsize-3)
            # plt.show()
            # plotshow(fig=fig,title="shiftphase")

            # plt.subplots_adjust(left=0.2, wspace=0, bottom=0.1, top=0.92)
            plt.subplots_adjust(left=0.06, wspace=0.3, right=0.96,  bottom=0.1, top=0.92)
            # plt.show()
            plt.savefig('data/temp/output/shiftphase_%03d.png'%vv_ii)

if __name__=="__main__":
    PS=PhaseShifterClass()
    PS.PhaseEfficiency()

    # PS_Study()
    # print(PS.nref_ps)
    # print(PS.alpha_ps)
    # print(PS.k_ps)
