#!/usr/bin/env python
# encoding: utf-8

import matplotlib.pyplot as plt
import numpy as np
import matplotlib.patches as mpatches
import matplotlib as mpl
from study.utils import *
from measure import plotshow

# from variation.processvar import CoherentNoiseMap, BiGaussianMap, RandMap
from variation.processvar import *
if "xuanqi-seaborn" in mpl.style.available:
    mpl.style.use('xuanqi-seaborn')
else:
    print("matplotlib: use default style")

from study.plot3D import *
from study.utils import *
from subprocess import call
import Global_Var as g
g.init()
from lib_O.MR_Model import MRClass

def Fig_Probability(data, xlabel,name=None):
    fig, ax = plt.subplots(1)
    ax.set_ylabel("Probability Density") #,fontweight='bold'
    # unit = {"linewidth":"nm", "dopant": r'$\times 10^{16}$ $cm^{-3}$',"gap":"nm", "thickness":"nm", "loss":"dB", }
    # for item in ["linewidth", "gap", "thickness", "loss","dopant"]:
    # count, bins, ignored = plt.hist(data, 20, normed=True , alpha=0.8)
    if isinstance(xlabel, (list,)):
        for dataii, labelii in zip(data, xlabel):
            count, bins, ignored = plt.hist(dataii, 20, weights=np.ones(len(dataii)) / len(dataii), alpha=0.6, label=labelii)
        ax.set_xlabel("Variation")
    else:
        count, bins, ignored = plt.hist(data, 20, weights=np.ones(len(data)) / len(data), alpha=0.8)
        ax.set_xlabel(xlabel)
    # plt.legend(fontsize=20)
    if name == None :
        plotshow(fig=fig, title="output_var.pdf")
    else:
        plotshow(fig=fig, title=name)

def obtain_pv():
    h5data={"x":[], "y":[], "linewidth":[], "gap":[], "thickness":[], "dopant": [], "loss":[]}

    if h5read(h5data,"process_variation"):
        h5data["dopant"] = h5data["dopant"] / 1E16
        fig, ax = plt.subplots(1)
        # fig.set_size_inches(18.5, 5.5)
        ax.set_ylabel("Probability Density") #,fontweight='bold'
        unit = {"linewidth":"nm", "dopant": r'$\times 10^{16}$ $cm^{-3}$',"gap":"nm", "thickness":"nm", "loss":"dB", }
        for item in ["linewidth", "gap", "thickness", "loss","dopant"]:
            if item == "dopant":
                count, bins, ignored = plt.hist(h5data[item], 40, normed=True , alpha=0.6, label=item+"\n("+unit[item]+")")
            else:
                count, bins, ignored = plt.hist(h5data[item], 40, normed=True , alpha=0.6, label=item+" ("+unit[item]+")")
        ax.set_xlabel("Variation") #,fontweight='bold'
        plt.legend(fontsize=20)
        plt.savefig("input_var.pdf")
        return h5data['x'], h5data['y'], h5data['linewidth'], h5data['gap'], h5data['thickness'], h5data['dopant'], h5data['loss']

    tun_num = 100
    xi, yi = np.meshgrid(np.linspace(-100, 100, tun_num), np.linspace(-100, 100, tun_num))

    line_width_map = CoherentNoiseMap(radius=20, amplitude=8)
    fig, xx, yy, linewidth_vv = line_width_map.visualize(positions=zip(xi.ravel(), yi.ravel()), fig_name="linewidth_var")

    # Gap Variation
    amplitude = 3
    vv =  - np.asarray(linewidth_vv)
    vvmin = min(vv)
    vvmax = max(vv)
    gap_vv =  vv / (vvmax - vvmin) * amplitude
    data = [xx, yy, gap_vv]
    line_width_map.visualize_simple(positions=zip(xi.ravel(), yi.ravel()), data=data, fig_name="gap_var")

    # Thickness Variation
    thickness_map = BiGaussianMap()
    fig, xx, yy, thickness_vv = thickness_map.visualize_simple(positions=zip(xi.ravel(),yi.ravel()),cbar_labelname="thickness_var")

    # Dopant Variation
    dopant_map = RandomMap()
    fig, xx, yy, dop_vv = dopant_map.visualize_simple(positions=zip(xi.ravel(),yi.ravel()),cbar_labelname="dopant_var")

    # Loss Variation
    loss_map = CoherentNoiseMap(radius=30, amplitude=1.5)
    fig, xx, yy, loss_vv = loss_map.visualize_simple(positions=zip(xi.ravel(),yi.ravel()),cbar_labelname="loss_var")

    h5data={"x":xi, "y":yi, "linewidth":linewidth_vv, "gap":gap_vv, "thickness":thickness_vv, "dopant": dop_vv, "loss":loss_vv}
    h5save(h5data,"process_variation")

    return h5data['x'], h5data['y'], h5data['linewidth'], h5data['gap'], h5data['thickness'], h5data['dopant'], h5data['loss']

def detect_delta_lambda(wavelength, I_pass, target_lambda):
    delta_lambda = np.inf
    for ii in range(1, len(I_pass)-1):
        if (I_pass[ii-1] >= I_pass[ii]) and (I_pass[ii] <= I_pass[ii+1]):
            if abs(target_lambda-wavelength[ii]) < abs(delta_lambda):
                delta_lambda = target_lambda-wavelength[ii]
    return delta_lambda

def MonteCarlo_Sim():
    # h5data={"x":[], "y":[], "linewidth":[], "gap":[], "thickness":[], "dopant": [], "loss":[]}
    h5data={"PLmin":[], "PLmax":[], "delta_lambda":[]}

    if h5read(h5data,"process_var_MR"):
        # Fig_Probability(h5data["PLmin"],xlabel="Passing Loss (dB)", name="PL_var.pdf")
        # Fig_Probability(h5data["PLmax"],xlabel="Extinction Ratio (dB)", name="ER_var.pdf")
        Fig_Probability([(h5data["PLmin"] - np.mean(h5data["PLmin"]))*1E2, h5data["PLmax"]- np.mean(h5data["PLmax"])],xlabel=[r'Passing Loss ($\times$$10^{-2}$ dB)',"Extinction Ratio (dB)"])

        Fig_Probability(1E3*h5data["delta_lambda"],xlabel="$\Delta$ Resonant Wavelength (nm)", name="wavelength_var.pdf")

    xx, yy, linewidth_vv, gap_vv, thickness_vv, dopant_vv, loss_vv =  obtain_pv()
    namestr="output"+str(g.edevtype)+str(g.lam_min)+"-"+str(g.lam_max)+"-"+str(g.lam_num)+".txt"
    # for ii in range(0, len(thickness_vv)):

    PLmin = []
    PLmax = []
    delta_lambda = []

    fig, ax = plt.subplots(1)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Normalized Transmission (dB)")

    # init ====
    MR=MRClass()
    MR.modulator()
    PLmin.append(MR.PLmin[0])
    PLmax.append(MR.PLmax[0])

    eimlam=np.linspace(MR.eimlam_min,MR.eimlam_max,MR.eimlam_num) + g.lam_shift * 1.E-3
    ax.plot(1E3 * eimlam,MR.I_pass[-1], color="r",alpha=1)
    loopnum = 50

    rib_width_ps_0 = g.rib_width_ps
    gap_cp_0 = g.gap_cp
    h_film_ps_0 = g.h_film_ps
    alpha_ps0_0 = g.alpha_ps0

    for ii in range(0, loopnum):
        g.rib_width_ps = rib_width_ps_0 + linewidth_vv[ii]/1000.0       # unit:um
        g.coupler_gap= gap_cp_0  + gap_vv[ii]/1000.0
        g.h_film_ps= h_film_ps_0 + thickness_vv[ii]/1000.0
        g.alpha_ps0= alpha_ps0_0 + loss_vv[ii] / (20.0 * np.log10(np.e)) * 1.0E-3 # + ii*0.001           # loss: dB/10um

        call(["rm","./data/temp/EIM/"+namestr])
        MR=MRClass()
        # MR.switch()
        MR.modulator()
        PLmin.append(MR.PLmin[-1])
        PLmax.append(MR.PLmax[-1])
        # I_pass.append(MR.I_pass[-1])        # -10V
        delta_lambda.append(detect_delta_lambda(eimlam, MR.I_pass[-1],1.31))

        ax.plot(1E3 * eimlam, MR.I_pass[-1], color="r",alpha=0.3)
        plt.savefig("pv_temp.pdf")

    # for ii in range(1, loopnum+1):
        # ax.plot(1E3 * eimlam,I_pass[ii], color="r",alpha=0.3)
    Fig_Probability(PLmin,xlabel="Passing Loss (dB)", name="PL_var.pdf")
    Fig_Probability(PLmax,xlabel="Extinction Ratio (dB)", name="ER_var.pdf")
    Fig_Probability(np.asarray(delta_lambda)*1E3,xlabel="Resonant Wavelength (nm)", name="wavelength_var.pdf")
    h5data={"PLmin":PLmin, "PLmax":PLmax, "delta_lambda":delta_lambda}
    h5save(h5data,"process_var_MR")
    pass

def Gaussion_1D(mu, sigma, kwds):
    # mu, sigma = 0, 0.5      # mean and standard deviation
    s = np.random.normal(mu, sigma, 1000)

    print(abs(mu - np.mean(s)) < 0.01)
    print(abs(sigma - np.std(s, ddof=1)) < 0.01)

    fig, ax = plt.subplots(1)

    # count, bins, ignored = plt.hist(s, 30, normed=1)
    count, bins, ignored = plt.hist(s, 40)

    xx = bins
    yy=1 / (sigma * np.sqrt(2 * np.pi)) * np.exp(-(xx - mu)**2 / (2 * sigma**2)) * mu * 28
    ax.plot(xx, yy, color='r')

    # ax.text(0, 0.3, "$0.25\mu m$", fontsize=12, fontweight='bold')

    text=r'$\mu$=%2d$\times 10^{17}$'%(mu/1.0E17) +'\n'\
         + r'$\sigma$=%2d$\times 10^{17}$'%(sigma/1.0E17) +'\n' \
         + r'%2d samples'%(1000) \

    empty_patch = mpatches.Patch(color='none', label=text)
    legend=plt.legend(handles=[empty_patch])
    # legend.get_frame().set_linewidth(0.0)

    ax.set_ylabel("Frequency") #,fontweight='bold'

    # ax.set_xlabel(kwds['labelx'],fontsize=18) #,fontweight='bold'
    ax.set_xlabel(kwds['labelx']) #,fontweight='bold'
    ax.legend(loc=0)
    plt.savefig("dop_var.pdf")
    return s


if __name__ == '__main__':
    MonteCarlo_Sim()
    # obtain_pv()
    import sys; sys.exit()

    kwds={'labelx':"\nDoping concentration ($cm^{-3}$)","labely":"Loss (dB)",'label1':"PL_max",'label2':"PL_min"}
    s=Gaussion_1D(6E17, 1E17, kwds)

    h5data={"N_A":[],"PLmin":[],"PLmax":[]}
    # # kwds={'labelx':"Doping Concentration ($cm^{-3}$)","labely1":"Crosstalk Coefficient (dB)","labely2":r'Passing Loss ($10^{-3}$ dB)',"axislog":"logx","title":"s_doping_loss_MR"}
    if h5read(h5data,"s_doping"):
        ER=[]
        PL=[]
        for s_temp in s:
            ii,val=find_nearest(h5data['N_A'],s_temp)
            ER.append(h5data['PLmax'][ii])
            PL.append(h5data['PLmin'][ii])

        fig, ax = plt.subplots(1)
        # for kk in ['top', 'bottom','right','left']:
            # ax.spines[kk].set_visible(False)

        count, bins, ignored = plt.hist(ER, 40)
        # ax.set_xlabel("Extinction Ratio (dB)") #,fontweight='bold'
        ax.set_xlabel("Extinction Ratio (dB)") #,fontweight='bold'
        ax.set_ylabel("Frequency") #,fontweight='bold'
        plt.savefig("./ER_by_vardop.pdf")

        fig, ax = plt.subplots(1)
        # for kk in ['top', 'bottom','right','left']:
            # ax.spines[kk].set_visible(False)

        count, bins, ignored = plt.hist(PL, 40)
        ax.set_xlabel("Passing Loss (dB)") #,fontweight='bold'
        ax.set_ylabel("Frequency") #,fontweight='bold'
        plt.savefig("./PL_by_vardop.pdf")
    else:
        print("false")


