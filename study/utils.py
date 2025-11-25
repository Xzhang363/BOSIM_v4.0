#!/usr/bin/env python
# encoding: utf-8


import os
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import host_subplot
# import mpl_toolkits.axisartist as AA

import h5py
import time

import numpy as np

from measure import find_nearest,plotshow, fig2tar
from scipy.interpolate import UnivariateSpline
from scipy.optimize import curve_fit

labelftsize_2axis=22
tickftsize_2axis=22

labelftsize=18
tickftsize=18

def fig_draw(x,ylist,kwds):
    fig,ax = plt.subplots(1)
    ax.xaxis.offsetText.set_fontsize(labelftsize-4)
    ax.tick_params(labelsize=tickftsize)  # don't put tick labels at the top

    ylist[0],nanindex0=data_split(ylist[0])
    ylist[1],nanindex1=data_split(ylist[1])
    plt.axvspan(x[nanindex0[0]], x[nanindex0[-1]], alpha=0.3, facecolor="#7f7f7f")         #'#d62728

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_xlabel(kwds['labelx'],fontsize=labelftsize)
    ax.set_ylabel(kwds['labely'],fontsize=labelftsize)

    # ax.set_ylim(5,10)  # don't put tick labels at the top

    # kwargs={'color':"C2",'linewidth':8.0}
    # ax.plot(x,y1,label=kwds['label1'],**kwargs)
    kwargs={'linewidth':3,'linestyle':"-"}
    color_map=["C2","C3"]
    labellist=['label1','label2']
    for ii in range(0,len(ylist)):
        # xnew,ynew=fig_interpolate(x,ylist[ii])       # yy_2 curve
        if len(nanindex0)==0:
            xnew,ynew=fig_interpolate(x,ylist[ii])       # yy_2 curve
        else:
            xnew,ynew=(x,ylist[ii])

        kwargs['color']=color_map[ii]
        kwargs['label']=kwds[labellist[ii]]

        ax.plot(xnew,ynew,**kwargs) # +V1[ii]
        # if (kwds['axislog']=="no"):
        #     # ax.plot(x,ylist[ii],**kwargs) # +V1[ii]
        #     ax.plot(xnew,ynew,**kwargs) # +V1[ii]
        # elif (kwds['axislog']=="logx"):
        #     ax.semilogx(xnew,ynew,**kwargs) # +V1[ii]
        # elif (kwds['axislog']=="logy"):
        #     ax.semilogy(xnew,ynew,**kwargs) # +V1[ii]
        # elif (kwds['axislog']=="loglog"):
        #     ax.loglog(xnew,ynew,**kwargs) # +V1[ii]

    # kwargs.update(color="C3")  # switch to the bottom axes
    # ax.plot(x,y2,label=kwds['label2'],**kwargs)
    ax.legend(loc=0, fontsize=labelftsize-2)

    plt.tight_layout()
    plt.savefig('./'+kwds['title']+".pdf")
    # plt.show()
    return ax

def data_split(y):        # remove invalid points
    y=[ np.nan if ytemp==0 else ytemp for ytemp in y ]
    nanindex=np.where(np.isnan(y)==True)[0]
    y[nanindex[0]-1] =np.nan
    y[nanindex[-1]+1] =np.nan
    nanindex=np.where(np.isnan(y)==True)[0]
    return y,nanindex

def fig_2axes(x,ylist,kwds):
    host = host_subplot(111)
    plt.subplots_adjust(right=0.75)
    par = host.twinx()

    ylist[0], nanindex0=data_split(ylist[0])
    ylist[1], nanindex1=data_split(ylist[1])

    plt.axvspan(x[nanindex0[0]], x[nanindex0[-1]], alpha=0.3, facecolor="#7f7f7f")         #'#d62728

    host.spines['top'].set_visible(False)
    host.xaxis.offsetText.set_fontsize(labelftsize_2axis-4)
    host.tick_params(labelsize=tickftsize)  # don't put tick labels at the top
    par.xaxis.offsetText.set_fontsize(labelftsize_2axis-4)
    par.tick_params(labelsize=tickftsize)  # don't put tick labels at the top

    # par.ticklabel_format(style='sci', axis='y', scilimits=(0,0))    # par use scientrific notation, e.g. 1e-1
    # host.set_ylim(27,33)  # don't put tick labels at the top
    # par.set_ylim(3,4)  # don't put tick labels at the top
    # host.set_ylim(5,32)  # don't put tick labels at the top
    # par.set_ylim(2.5,10)  # don't put tick labels at the top

    if kwds['sci']=="yes":
        par.ticklabel_format(style='sci', axis='y', scilimits=(0,0))

    par.yaxis.offsetText.set_fontsize(labelftsize_2axis-4)      # set fontsize
    par.yaxis.offsetText.set_color("C3")          # set fontsize
    par.yaxis.offsetText.set_x(1)          # set fontsize

    host.set_xlabel(kwds['labelx'],fontsize=labelftsize_2axis) # fontweight='bold'
    host.set_ylabel(kwds['labely1'],fontsize=labelftsize_2axis)
    par.set_ylabel(kwds['labely2'],fontsize=labelftsize_2axis)

    host.axis["left"].label.set_color("C2")
    host.axis["left"].major_ticklabels.set_color("C2")
    par.axis["right"].label.set_color("C3")
    par.axis["right"].major_ticklabels.set_color("C3")

    kwargs={'color':"C2",'linewidth':3}
    color_map={"host":"C2","par":"C3"}
    for ax,axname,yy in zip([host,par],["host","par"],ylist):
        # kwargs['color']={'color':"C0",'linewidth':3}
        # magic_print(ax)
        if len(nanindex0)==0:
            xnew,ynew=fig_interpolate(x,yy)       # yy_2 curve
        else:
            xnew,ynew=(x,yy)       # yy_2 curve

        kwargs['color']=color_map[axname]
        if (kwds['axislog']=="no"):
            ax.plot(xnew,ynew,**kwargs) # +V1[ii]
        elif (kwds['axislog']=="logx"):
            ax.semilogx(xnew,ynew,**kwargs) # +V1[ii]
        elif (kwds['axislog']=="logy"):
            ax.semilogy(xnew,ynew,**kwargs) # +V1[ii]
        elif (kwds['axislog']=="loglog"):
            ax.loglog(xnew,ynew,**kwargs) # +V1[ii]

    # par.semilogx(x,y2,**kwargs)

    handles, labels = host.get_legend_handles_labels()

    plt.tight_layout()
    plt.savefig('./'+kwds['title']+".pdf")
    return host,par

def h5save(datalist,title):
    h5f=h5py.File('./data/temp/output/study_'+title+'.h5','w')
    for elem in datalist:
        h5f.create_dataset(elem,data=datalist[elem])
    h5f.close()

def h5read(datalist,title):
    # h5f=h5py.File('./data/temp/output/study_'+title+'.h5','w')
    filename="./data/temp/output/study_"+title+".h5"
    if os.path.isfile(filename):
        h5f=h5py.File(filename,'r')            # h5py
        for elem in datalist:
            # datalist[elem]=h5f[elem][:]
            datalist[elem]=h5f[elem][:]
        h5f.close()
        return True
    else:
        print("Cannot find the file: "+ filename)
        return False

def b_linspace(space):      # bosim linspace
    # space=[[-80,-10,10], [-10,10,20], [10,80,10]]
    data=[]
    for space_temp in space:
        data=np.append(data, np.linspace(space_temp[0],space_temp[1],space_temp[2],endpoint=False))
    data=np.append(data,space_temp[1])
    return data

def fig_interp2D(x,y,z):
    from scipy import interpolate
    # f = interpolate.interp2d(x,y, z, kind='linear')
    # f = interpolate.interp2d(x,y, z, kind='linear')
    f = interpolate.interp2d(x,y, z, kind='quintic')
    # f = interpolate.interp2d(x,y, z, kind='cubic')
    xnew = np.linspace(min(x), max(x), len(x))
    ynew = np.linspace(min(y), max(y), len(y))
    znew = f(xnew, ynew)
    return xnew,ynew,znew

def fig_interpolate(x,y):
    from scipy import interpolate
    # f = interpolate.interp1d(np.asarray(x), np.asarray(y),kind="quadratic")
    try:
        f = interpolate.interp1d(np.asarray(x), np.asarray(y),kind="cubic")     # linear, nearest, zero, slinear, cubic, quadratic
        xnew = np.linspace(x.min(), x.max(), 1E2*len(x))
        ynew = f(xnew)
    except:
        xnew=x
        ynew=y

    # popt, pcov = curve_fit(func, np.asarray(x), np.asarray(y))
    # y_2= func(np.asarray(x),*popt)
    return xnew, ynew

def func(x, a0,a1,a2,a3,a4,a5,a6,a7,a8):
    alist=[a0,a1,a2,a3,a4,a5,a6,a7,a8]
    y=0
    for ii in range(0,len(alist)):
        y=y+alist[ii]* x**ii
    return y

def fig_curvefit(x,y):
    # spl=splrep(con_dop_e,mu_e)
    # mu_e_2=splev(con_dop_e_2,spl)

    # spl=UnivariateSpline(con_dop_e,mu_e)
    # con_dop_e_2=np.linspace(1E14,1E19,1E5)
    # spl.set_smoothing_factor(0.5)
    # mu_e_2=spl(con_dop_e_2)
    popt, pcov = curve_fit(func, np.asarray(x), np.asarray(y))
    y_2= func(np.asarray(x),*popt)

    return x, y_2

def gnuplotsave(x,y,z):
    f=open("3D.dat",'w')
    xx,yy=np.meshgrid(x,y)
    for x_row, y_row, z_row in zip(xx,yy,z):     # line
        for x_temp, y_temp, z_temp in zip(x_row,y_row,z_row):     # line
            # if y_temp > 4:
            temp_line="%f\t"%x_temp + "%.5E\t"%y_temp + "%f\n"%z_temp
            f.write(temp_line)

        # if y_temp > 6:
        #     f.write("\n")
        f.write("\n")
    f.close()
