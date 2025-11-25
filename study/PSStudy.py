#!/usr/bin/env python
# encoding: utf-8

import matplotlib.pyplot as plt
import numpy as np

import os
from subprocess import call
from measure import find_nearest,plotshow
import Global_Var as g
g.init()

import matplotlib as mpl
if "xuanqi-seaborn" in mpl.style.available:
    mpl.style.use('xuanqi-seaborn')
else:
    print("matplotlib: use default style")

from lib_O.PhaseShifter_Model import PhaseShifterClass

def xymap(x1,y1,x2,y2):         # map x2,y2 to the same x1 coordinator, used for fill plot
    y3=[]
    for xx in x1:
        [x_id,x_app]=find_nearest(x2,xx)
        y3.append(y2[x_id])
    return y3

def PN_V(plt,ax,Q,Nscan):
    W_max=max(Q)/(0.5*1E-4*1.5E17)/2.*1E4     # um, half part
    offset=np.linspace(-0.025,0.1,5)
    # offset=np.linspace(0.1,0.1,1)
    for offsetii in offset:
        eimstr="""
ns  1.45
nf  3.45
nc  1.45
w   0.5
h   0.25
d   0.2
hc  1.0
lambda_min  1.55 // min wavelength
lambda_max  1.55 // max wavelength
lambda_SweepNum 1 // number
devtype vertical-n
//offset  -0.04 // offset
npratio 1.0 // offset
pdwidth_min 1e-6 // min wavelength
//pdwidth_max 0.128985685926 // max wavelength
//pdwidth_SweepNum    100 // number
na 3.450335 // min wavelength       1.5E17
nab 3.450335 // min wavelength
"""
        # W_max=max(Q)/1.5E17/2.*1.0E4     # um, half part
        f_psprofile=open("EIM/psprofile_s.txt",'w')
        f_psprofile.write(eimstr)
        f_psprofile.write("offset\t"+str(offsetii)+" //offset \n")
        f_psprofile.write("pdwidth_max\t"+str(W_max)+" // max wavelength\n")
        f_psprofile.write("pdwidth_SweepNum\t"+str(Nscan)+" //number \n")
        f_psprofile.close()

        call(["./EIM/pneim.exe",'-i','./EIM/psprofile_s.txt'])

        # namestr="outputPN1.55"+"-"+"1.55"+"-"+"1"+".txt"
        namestr="output.txt"
        eimfile=open(namestr,"r")
        lines=eimfile.readlines()
        neff=[]
        readdata=lines[1][:-1].split(" ")
        eimlam_min=float(readdata[0])
        eimlam_max=float(readdata[1])
        eimlam_num=int(readdata[2])
        eimlam=np.linspace(eimlam_min,eimlam_max,eimlam_num)

        readdata=lines[0][:-1].split(" ")

        eimwidth_min=float(readdata[0])
        eimwidth_max=float(readdata[1])
        eimwidth_num=int(readdata[2])

        weff = ([float(x) for x in lines[2][:-2].split(" ")])

        for ii in range(3,3+eimwidth_num):
            readdata=lines[ii][:-2].split(" ")
            neff.append([float(x) for x in readdata])


        Q_new=np.asarray(weff)*(0.5*1.5E9)
        # plt.plot(Q_new,np.asarray(neff),linewidth=2.5,label="%.3f$\mu m$"%(offsetii))   # z=column: len(x), row: len(y)
        # plt.plot(Q_new,np.asarray(neff),linewidth=2.5,color="C3")   # z=column: len(x), row: len(y)

        # fill region
        if offsetii==-0.025:
            Qnew2=Q_new
            neff2= np.reshape(neff,[len(neff)])
            # ax.plot(Q_new,np.asarray(neff),linewidth=2.5,color="C3")   # z=column: len(x), row: len(y)
        elif offsetii==0.1:
            Qnew1=Q_new
            neff1= np.reshape(neff,[len(neff)])
            # ax.plot(Q_new,np.asarray(neff),linewidth=2.5,color="C3")   # z=column: len(x), row: len(y)

    neff3=xymap(Qnew1, neff1, Qnew2, neff2)
    ax.fill_between(Qnew1, neff1, neff3, where =neff3 >= neff1, alpha=0.3, facecolor='red', interpolate=True,label="PN-V")

def PN_H(plt,ax,Q,Nscan):
    # offset=np.linspace(-0.28,+0.28,5)
    W_max=max(Q)/(0.25*1E-4*1.5E17)/2.*1.E4     # um, half part
    # offset=np.linspace(0.0,0.25,5)
    offset=[0,0.1,0.15,0.25]
    for offsetii in offset:
        f_psprofile=open("EIM/psprofile_s.txt",'w')
        eimstr="""
ns  1.45
nf  3.45
nc  1.45
w   0.5
h   0.25
d   0.2
hc  1.0
lambda_min  1.55 // min wavelength
lambda_max  1.55 // max wavelength
lambda_SweepNum 1 // number
devtype horizontal
npratio 1.0 // npratio
//offset  0.0 // offset
pdwidth_min 1e-6 // min wavelength
//pdwidth_max 0.128985685926 // max wavelength
//pdwidth_SweepNum    100 // number
na 3.450335 // min wavelength
nab 3.450335 // min wavelength
"""
        f_psprofile.write(eimstr)
        f_psprofile.write("offset\t"+str(offsetii)+" //offset \n")
        f_psprofile.write("pdwidth_max\t"+str(W_max)+" // max wavelength\n")
        f_psprofile.write("pdwidth_SweepNum\t"+str(Nscan)+" //number \n")

        f_psprofile.close()

        call(["./EIM/pneim.exe",'-i','./EIM/psprofile_s.txt'])

        # namestr="outputPN1.55"+"-"+"1.55"+"-"+"1"+".txt"
        namestr="output.txt"
        eimfile=open(namestr,"r")
        lines=eimfile.readlines()
        neff=[]
        readdata=lines[1][:-1].split(" ")
        eimlam_min=float(readdata[0])
        eimlam_max=float(readdata[1])
        eimlam_num=int(readdata[2])
        eimlam=np.linspace(eimlam_min,eimlam_max,eimlam_num)

        readdata=lines[0][:-1].split(" ")
        eimwidth_min=float(readdata[0])
        eimwidth_max=float(readdata[1])
        eimwidth_num=int(readdata[2])

        weff = ([float(x) for x in lines[2][:-2].split(" ")])

        for ii in range(3,3+eimwidth_num):
            readdata=lines[ii][:-2].split(" ")
            neff.append([float(x) for x in readdata])
        eimwidth=np.linspace(eimwidth_min,eimwidth_max,eimwidth_num)

        Q_new=np.asarray(weff)*(0.25*1.5E9)

        neff=np.asarray(neff)
        print(max(neff)-min(neff))      # 0.00036505, 0.00035037
        neff=np.asarray(neff)*0.9597863306396385+0.10156678 # Tool Metric at lower has error. Attention!!
        # plt.plot(Q_new, neff,linewidth=2.5,label="%.3f$\mu m$"%offsetii)
        plt.plot(Q_new, neff,linewidth=2.5,color="C0")
        # plt.plot(Q_new, neff,linewidth=2.5)

        # fill region
        if offsetii==0:
            Qnew2=Q_new
            neff2= np.reshape(neff,[len(neff)])
            ax.plot(Q_new, neff,color="C0",linewidth=2.5)
        elif offsetii==0.25:
            Qnew1=Q_new
            neff1= np.reshape(neff,[len(neff)])
            ax.plot(Q_new, neff,color="C0",linewidth=2.5)

    neff3=xymap(Qnew1, neff1, Qnew2, neff2)
    ax.fill_between(Qnew1, neff1, neff3, where =neff3 >= neff1, alpha=0.3, facecolor='blue', interpolate=True,label="PN-H")
    return max(Q_new)

def PIN(ax, Q, Nscan):
    f_psprofile=open("EIM/psprofile_s.txt",'w')
    eimstr="""
ns  1.45
nf  3.45
nc  1.45
w   0.5
h   0.25
d   0.2
hc  1.0
lambda_min 1.55      // min wavelength
lambda_max 1.55      // max wavelength
lambda_SweepNum 1    // number
//na_min 3.450335    // min wavelength
//na_max 3.450468      // max wavelength
//na_SweepNum 100.0 // number
"""
    # 3.45046804966
    carr_density=max(Q)/(0.5E-4 * 0.25E-4)          # p and n
    delta_nref=-8.8E-22*carr_density/2. - 8.5E-18*((carr_density/2)**0.8)
    f_psprofile.write("na_min "+str(3.45)+" // min wavelength\n")
    f_psprofile.write("na_max "+str(3.45-delta_nref)+" // min wavelength\n")
    f_psprofile.write("na_SweepNum\t"+str(Nscan)+" //number \n")

    f_psprofile.write(eimstr)
    f_psprofile.close()

    call(["./EIM/pineim.exe",'-i','./EIM/psprofile_s.txt'])

    namestr="output.txt"
    eimfile=open(namestr,"r")
    lines=eimfile.readlines()
    neff=[]
    readdata=lines[1][:-1].split(" ")
    eimlam_min=float(readdata[0])
    eimlam_max=float(readdata[1])
    eimlam_num=int(readdata[2])

    readdata=lines[0][:-1].split(" ")
    eimna_min=float(readdata[0])
    eimna_max=float(readdata[1])
    eimna_num=int(readdata[2])
    for ii in range(2,2+eimna_num):
        readdata=lines[ii][:-2].split(" ")
        neff.append([float(x) for x in readdata])

    eimna=np.linspace(eimna_max,eimna_min,eimna_num)

    ax.plot(Q,neff,linewidth=3,color="C2",alpha=0.5,label="PIN")

class PS_Study:
    def __init__(self):
        # self.doping_neff()
        # self.sweep_var_neff()
        self.sweep_var_neff_2D()
        # self.sweep_var_neff_n_thermo()
        # self.sweep_var_neff_n_electro()

    def sweep_var_neff_2D(self):
        ratio_list = np.linspace(0.90, 1.10, 50)
        # vmm_list=[0, -8]
        tempr_list=[293, 353]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"

        from Global_dict import dict
        initpar= zip(["rib width", "etching depth"] , [0.4, 0.3])

        rib_w_2D, d_etch_2D= np.meshgrid(0.4 * ratio_list, 0.3 * ratio_list)

        PSneff_2D=[]
        PSneff_del_2D=[]
        # PSalpha_list=[]
        for var1_1D, var2_1D in zip(rib_w_2D, d_etch_2D):
            PSneff_1D=[]
            PSneff_del_1D=[]
            for var1, var2 in zip(var1_1D, var2_1D):
                setattr(g, dict["rib width"], var1 )
                setattr(g, dict["etching depth"], var2 )

                PSneff_temp=[]
                PSalpha_temp=[]
                for tempr_temp in tempr_list:
                    g.tempr = tempr_temp
                    call(["rm","./data/temp/EIM/"+namestr])

                    try:
                        PS=PhaseShifterClass()
                    except:
                        __import__('pdb').set_trace()
                    PSneff_temp.append(PS.neff[1][0])
                    PSalpha_temp.append(PS.alpha_ps_avr[0])

                PSneff_1D.append(PSneff_temp[0])
                PSneff_del_1D.append(PSneff_temp[1]-PSneff_temp[0])
            PSneff_2D.append(PSneff_1D)
            PSneff_del_2D.append(PSneff_del_1D)

        fig, ax = plt.subplots()
        plt.contour(rib_w_2D, d_etch_2D, PSneff_2D, linewidths = 0.5, colors = 'k')
        cs = plt.contourf(rib_w_2D, d_etch_2D, PSneff_2D, 50, cmap = plt.get_cmap('rainbow'))
        # cs = plt.pcolormesh(rib_w_2D, d_etch_2D, PSneff_2D, cmap = plt.get_cmap('rainbow'))

        ax.set_xlabel("rib width ($\mu m$)")
        ax.set_ylabel("etching depth ($\mu m$)")

        # add default colorbar for the map
        clb=plt.colorbar(cs)
        clb.ax.set_title(r'$n$')

        plt.savefig("n_eff_2D.pdf")

        fig, ax = plt.subplots()
        plt.contour(rib_w_2D, d_etch_2D, PSneff_del_2D, linewidths = 0.5, colors = 'k')
        cs = plt.contourf(rib_w_2D, d_etch_2D, PSneff_del_2D, 50, cmap = plt.get_cmap('rainbow'))
        # cs = plt.pcolormesh(rib_w_2D, d_etch_2D, PSneff_2D, cmap = plt.get_cmap('rainbow'))

        ax.set_xlabel("rib width ($\mu m$)")
        ax.set_ylabel("etching depth ($\mu m$)")

        # add default colorbar for the map
        clb=plt.colorbar(cs)
        clb.ax.set_title(r'$\Delta n (T) $')
        plt.savefig("n_eff_del_2D.pdf")


        fig, ax = plt.subplots()
        cs = plt.contourf(rib_w_2D, d_etch_2D,  np.asarray(PSneff_2D) + 375* np.asarray(PSneff_del_2D), 50, cmap = plt.get_cmap('rainbow'))

        ax.set_xlabel("rib width ($\mu m$)")
        ax.set_ylabel("etching depth ($\mu m$)")

        # add default colorbar for the map
        clb=plt.colorbar(cs)
        clb.ax.set_title(r'n - 100 * $\Delta n$')

        plt.savefig("n_eff_2D_opt.pdf")

    def sweep_var_neff_n_thermo(self):
        ratio_list = np.linspace(0.8,1.20,50)
        # vmm_list=[0,-8]
        tempr_list=[293, 353]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"

        fig,ax = plt.subplots(1)
        from Global_dict import dict
        initpar= zip(["rib width", "film height", "etching depth", "cladding height"] , [0.4, 0.4, 0.3, 1.2])
        for var_name, var_temp in initpar:
            PSneff_list=[]
            PSalpha_list=[]

            for tempr_temp in tempr_list:
                g.tempr = tempr_temp
                PSneff_temp=[]
                PSalpha_temp=[]
                # for var_temp in var_list:
                for ratio_temp in ratio_list:
                    setattr(g, dict[var_name], var_temp * ratio_temp )
                    call(["rm","./data/temp/EIM/"+namestr])
                    PS=PhaseShifterClass()
                    PSneff_temp.append(PS.neff[1][0])
                    PSalpha_temp.append(PS.alpha_ps_avr[0])

                PSalpha_list.append(PSalpha_temp)
                PSneff_list.append(PSneff_temp)
                # call(["rm","./data/temp/EIM/"+namestr])

            PSneff_list=np.asarray(PSneff_list)
            ax.plot(ratio_list,PSneff_list[1]-PSneff_list[0], label=var_name)

            setattr(g, dict[var_name], var_temp)        # reset the value

        ax.set_xlabel("Parameter Tuning Ratio")
        ax.set_ylabel(r'$\Delta n_{eff}$ (20$^{\circ}C$ $-$ 80$^{\circ}C$)')
        import matplotlib.ticker as mtick
        def mjrFormatter(x, pos):
                return "{0:.0f}%".format(x * 100)
        ax.xaxis.set_major_formatter(mtick.FuncFormatter(mjrFormatter))
        plt.legend()
        plt.savefig("n_ref_del_thermo.pdf")

    def sweep_var_neff_n_electro(self):
        ratio_list = np.linspace(0.8,1.20,10)
        vmm_list=[0,-8]
        # tempr_list=[293, 353]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"

        fig, ax = plt.subplots()
        fig2, ax2 = plt.subplots()
        from Global_dict import dict
        initpar= zip(["rib width", "film height", "etching depth", "cladding height"] , [0.4, 0.4, 0.3, 1.2])
        for var_name, var_temp in initpar:
            PSneff_list=[]
            PSalpha_list=[]
            for vmm_temp in vmm_list:
                # g.tempr = tempr_temp
                g.vmm=[vmm_temp]
                PSneff_temp=[]
                PSalpha_temp=[]
                # for var_temp in var_list:
                for ratio_temp in ratio_list:
                    setattr(g, dict[var_name], var_temp * ratio_temp )
                    call(["rm","./data/temp/EIM/"+namestr])
                    PS=PhaseShifterClass()
                    PSneff_temp.append(PS.neff[1][0])
                    PSalpha_temp.append(PS.alpha_ps_avr[0])

                PSalpha_list.append(PSalpha_temp)
                PSneff_list.append(PSneff_temp)
                # call(["rm","./data/temp/EIM/"+namestr])

            PSneff_list=np.asarray(PSneff_list)
            ax.plot(ratio_list,PSneff_list[1]-PSneff_list[0], label=var_name)
            ax2.plot(ratio_list,PSneff_list[0], label=var_name )

            setattr(g, dict[var_name], var_temp)        # reset the value


        ax.set_xlabel("Parameter Tuning Ratio")
        ax.set_ylabel(r'$\Delta n_{eff}$  $\times$ $10^{-5}$ (0V $-$ -8V)')
        import matplotlib.ticker as mtick
        def mjrFormatter_x(x, pos):
            return "{0:.0f}%".format(x * 100)
        def mjrFormatter_y(y, pos):
            return "{0:.2f}".format(y * 1E5)
        ax.xaxis.set_major_formatter(mtick.FuncFormatter(mjrFormatter_x))
        ax.yaxis.set_major_formatter(mtick.FuncFormatter(mjrFormatter_y))

        ax2.set_xlabel("Parameter Tuning Ratio")
        ax2.set_ylabel(r'$n_{eff}$')
        ax2.xaxis.set_major_formatter(mtick.FuncFormatter(mjrFormatter_x))
        ax.legend()
        fig.savefig("n_ref_del_electro.pdf")
        ax2.legend()
        fig2.savefig("n_ref.pdf")

    def sweep_var_neff(self):
        tempr_list=np.linspace(0.25,0.35,20)
        var_list = tempr_list
        var_name = "d_etch_ps"
        var_doc = "Etching Depth (nm)"

        # tempr_list=np.linspace(273,343,10)
        # var_list = tempr_list
        # var_name = "tempr"
        # var_doc = "Temperature ($^{\circ}C$)"

        # width_list=np.linspace(0.3,0.5,20)
        # var_list = width_list
        # var_name = "rib_width_ps"
        # var_doc = "waveguide width ($\mu m$)"

        PSneff_list=[]
        PSalpha_list=[]

        vmm_list=[0,-8]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        for vmm_temp in vmm_list:
            g.vmm=[vmm_temp]
            PSneff_temp=[]
            PSalpha_temp=[]

            for var_temp in var_list:
                setattr(g, var_name, var_temp)
                call(["rm","./data/temp/EIM/"+namestr])
                PS=PhaseShifterClass()
                PSneff_temp.append(PS.neff[1][0])
                PSalpha_temp.append(PS.alpha_ps_avr[0])

            PSalpha_list.append(PSalpha_temp)
            PSneff_list.append(PSneff_temp)
            # call(["rm","./data/temp/EIM/"+namestr])

        self.figshow(vmm_list, var_list, var_doc, PSneff_list, PSalpha_list)

    def figshow(self, vmm_list, var_list, var_doc, PSneff_list, PSalpha_list):
        # ===================Compare====================================
        fig = plt.figure()
        ax=[]
        for ii in range(1,5):
            ax.append(fig.add_subplot(2,2,ii))

        PSneff_list=np.asarray(PSneff_list)
        PSalpha_list=np.asarray(PSalpha_list)
        for ii in range(0,len(vmm_list)):
            ax[0].plot(var_list,PSneff_list[ii],label="%dV"%vmm_list[ii],linewidth=3)
            ax[1].plot(var_list,PSalpha_list[ii],label="%dV"%vmm_list[ii],linewidth=3)
        ax[2].plot(var_list,PSneff_list[1]-PSneff_list[0],linewidth=3)
        ax[3].plot(var_list,PSalpha_list[1]-PSalpha_list[0],linewidth=3)

        ylabel_list=["Refractive index $n$", "Absorption $(cm^{-1})$","$\Delta n$","$\Delta alpha$ $(cm^{-1})$"]
        for ax_temp, ylabel_temp in zip(ax,ylabel_list):
            ax_temp.set_xlabel(var_doc,fontweight='bold')
            ax_temp.set_ylabel(ylabel_temp, fontweight='bold')
            ax_temp.legend(loc="best")
            ax_temp.spines['top'].set_visible(False)
            ax_temp.spines['right'].set_visible(False)

        # plt.subplots_adjust(left=0.16, bottom=None, right=0.94, top=None, wspace=None, hspace=None)
        plt.show()
        # plt.savefig('data/temp/output/temp.pdf')


    def doping_neff(self):
        N_A_list=np.linspace(1E16,1E19,100)
        PSneff_list=[]
        PSalpha_list=[]

        vmm_list=[0,-8]
        namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
        for vmm_temp in vmm_list:
            g.vmm=[vmm_temp]
            PSneff_temp=[]
            PSalpha_temp=[]

            for N_A_temp in N_A_list:
                g.N_A=N_A_temp
                g.N_D=N_A_temp
                call(["rm","./data/temp/EIM/"+namestr])
                PS=PhaseShifterClass()
                PSneff_temp.append(PS.neff[1][0])
                PSalpha_temp.append(PS.alpha_ps_avr[0])
                # print(PS.neff)

            PSalpha_list.append(PSalpha_temp)
            PSneff_list.append(PSneff_temp)
            # call(["rm","./data/temp/EIM/"+namestr])

        # ===================Compare====================================
        fig = plt.figure()
        ax=[]
        for ii in range(1,5):
            ax.append(fig.add_subplot(2,2,ii))

        PSneff_list=np.asarray(PSneff_list)
        PSalpha_list=np.asarray(PSalpha_list)
        for ii in range(0,len(vmm_list)):
            ax[0].plot(N_A_list,PSneff_list[ii],label="%dV"%vmm_list[ii],linewidth=3)
            ax[1].plot(N_A_list,PSalpha_list[ii],label="%dV"%vmm_list[ii],linewidth=3)
        ax[2].plot(N_A_list,PSneff_list[1]-PSneff_list[0],linewidth=3)
        ax[3].plot(N_A_list,PSalpha_list[1]-PSalpha_list[0],linewidth=3)

        ylabel_list=["Refractive index $n$", "Absorption $(cm^{-1})$","$\Delta n$","$\Delta alpha$ $(cm^{-1})$"]
        for ax_temp, ylabel_temp in zip(ax,ylabel_list):
            ax_temp.set_xlabel("Doping concentration ($cm^{-3}$)")
            ax_temp.set_ylabel(ylabel_temp)
            ax_temp.legend(loc="best")
            ax_temp.spines['top'].set_visible(False)
            ax_temp.spines['right'].set_visible(False)

        # plt.subplots_adjust(left=0.16, bottom=None, right=0.94, top=None, wspace=None, hspace=None)
        plt.show()
        # plt.savefig('data/temp/output/temp.pdf')

        # plt.show()

    def Q_neff(self):
        # TODO: PN-V, PN-H, PIN-H
        Nscan=500
        # Q=np.linspace(1.0e5,5.5e8,Nscan)        # cm^-2  TODO: bugs report-when W_max > 0.31um
        Q=np.linspace(1.0e5,5e8,Nscan)        # cm^-2  TODO: bugs report-when W_max > 0.31um

        # ===================Compare====================================
        fig = plt.figure()
        ax = fig.add_subplot(111)
        ax = fig.add_subplot(111)
        ax.xaxis.set_tick_params(labelsize=12)
        ax.yaxis.set_tick_params(labelsize=12)

        ax.set_xlim(1e5,1.9e8)

        ax.set_xlabel('$|\Delta Q|$ $(cm^{-1})$')
        ax.set_ylabel('$n_{eff}$')

        # PN-V
        PN_V(ax,ax,Q,Nscan)
        # PN-H
        Q_max=PN_H(ax,ax,Q,Nscan)

        # PIN
        Q=np.linspace(1.0e5,Q_max,Nscan)        # cm^-2  TODO: bugs report-when W_max > 0.31um
        PIN(ax,Q,Nscan)

        plt.subplots_adjust(left=0.16, bottom=None, right=0.94, top=None, wspace=None, hspace=None)

        ax.text(0.7E8,2.5256," offset:")
        ax.text(0.8E8,2.52556,"$0\mu m$")
        ax.text(0.7E8,2.5255,"$0.1\mu m$")
        ax.text(0.45E8,2.5254,"$0.15\mu m$")
        ax.text(0.25E8,2.52535,"$0.25\mu m$")

        ax.legend(loc="upper left")
        plt.show()

if __name__=="__main__":
    PS=PS_Study()
