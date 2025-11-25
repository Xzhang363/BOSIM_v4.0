#!/usr/bin/env python
# encoding: utf-8

from mpl_toolkits.mplot3d import axes3d
from subprocess import call
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from measure import plotshow

# ======================
# Figure
# ======================
labelftsize=14
tickftsize=12

# z=column: len(x), row: len(y)
def plot3d_xyz(x,y,z,label,**kwds):
    if len(x)<2 or len(y)<2 or len(z)<2:
        return
    fig = plt.figure()
    ax = fig.gca(projection='3d')

    ax.set_xlabel(label[0],fontsize=labelftsize, linespacing=1.1)
    ax.set_ylabel(label[1],fontsize=labelftsize, linespacing=3.1)
    ax.set_zlabel(label[2],fontsize=labelftsize, linespacing=3.1)

    kwargs={'color':'C1'}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x,y,z,ax,**kwargs)          # x.size=m, y.size=n, z.shape={n,m}

    ax.view_init(elev=52., azim=-64)
    ax.legend(loc="upper right",fontsize=labelftsize-2, bbox_to_anchor=(0.9,0.95))

    # save and show===========
    plt.show()
    # kwds["fig"]=fig
    # plotshow(**kwds)

    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])
    return

def plot3d_xyz1z2(x,y,z1,z2,label,**kwds):
    if len(x)<2 or len(y)<2 or len(z1)<2 or len(z2)<2:
        return
    # init===========
    fig = plt.figure()
    ax = fig.gca(projection='3d')

    ax.set_xlabel(label[0],fontsize=labelftsize,linespacing=3.1)
    ax.set_ylabel(label[1],fontsize=labelftsize,linespacing=3.1)
    ax.set_zlabel(label[2],fontsize=labelftsize,linespacing=3.1)
    # ax.set_scale

    kwargs={'color':'C1', 'label':"hole"}           # orange colormap: <https://matplotlib.org/users/colors.html>
    plot3d_line(x,y,z1,ax,**kwargs)

    kwargs={'color':'C0', 'label':"electron"}       # green C3,  C9.olive
    plot3d_line(x,y,z2,ax,**kwargs)

    # ax.view_init(elev=18., azim=-70)
    ax.view_init(elev=31., azim=-64)
    ax.legend(loc=0,bbox_to_anchor=(0.4,0.8))

    # save and show===========
    kwds["fig"]=fig
    plotshow(**kwds)
    # plt.savefig('temp.pdf')
    # call(["zathura",'temp.pdf'])

def plot3d_line(x,y,z,ax,**kwargs):
    X= np.ones([len(y),1]) * x.reshape([1,len(x)])
    Y= y.reshape([len(y),1]) * np.ones([1,len(x)])
    Z= z
    # print(type(X),type(Y),type(Z))
    print("3D figure-X:",X.shape, " Y:",Y.shape, " Z:", np.asarray(Z).shape)

    ax.xaxis.offsetText.set_fontsize(labelftsize-4)
    ax.tick_params(labelsize=tickftsize)  # don't put tick labels at the top

    # ax.yaxis.set_scale('log')
    # ax.set_yscale('log')

    ax.plot_wireframe(X,Y,Z, rstride=5, cstride=5,alpha=0.6,**kwargs)
    # ax.plot_wireframe(X,Y,Z, rstride=1, cstride=1,alpha=0.6,**kwargs)
    # ax.plot_wireframe(X,Y,Z, rstride=8, cstride=8,alpha=0.6,**kwargs)
    ax.plot_surface(X, Y, Z, rstride=8, cstride=8, alpha=0.3,color=kwargs["color"])



    ax.contour(X, Y, Z, zdir='x',stride=1000,offset=1.00*x.min(), cmap=cm.jet)          # note difference between contour and contourf
    ax.contour(X, Y, Z, zdir='y',stride=1000,offset=1.00*y.max(), cmap=cm.jet)

def plot3d_auline(x,V,length,ax,**kwargs):     # auxiliary line, vertical       , 3 * 2d array => X, Y, Z value
    X=np.ones([len(V),1]) *np.zeros([1,len(x)])         # the 2nd item, loc @ 0
    Y=V.reshape([len(V),1]) * np.ones([1,len(x)])

    dotloc_x=np.linspace(0,length,len(x))
    Z=np.ones([len(V),1]) * dotloc_x.reshape([1,len(x)])

    ax.plot_wireframe(X,Y,Z, rstride=10, cstride=0, linestyle=':',**kwargs)

def fig_contourf(X,Y,Z,**kwds):
    origin = 'lower'
    # levels = [-1.5, -1, -0.5, 0, 0.5, 1]
    levels = [0, 1E1, 2E1, 4E1, 6E1, 8E1, 1E2]

    fig = plt.figure()
    ax = fig.add_subplot(111)

    ax.set_xlabel(kwds["label"][0],fontsize=labelftsize+4, linespacing=1.1)
    ax.set_ylabel(kwds["label"][1],fontsize=labelftsize+4, linespacing=1.1)
    ax.tick_params(labelsize=tickftsize)  # don't put tick labels at the top

    # for x_tick_temp in ax.get_xticklabels():
    #     print(x_tick_temp.get_text())

    CS3 = plt.contourf(X, Y, Z, levels,
                   # colors=('r', 'g', 'b'),
                   # colors=('r', 'g', 'b'),
                    cmap='RdBu_r',
                   origin=origin,
                   extend='both')
    CS3.cmap.set_under('yellow')
    CS3.cmap.set_over('cyan')

    CS4 = plt.contour(X, Y, Z, levels,
                      colors=('k',),
                      linewidths=(3,),
                      origin=origin)
    plt.clabel(CS4, fmt='%2.1f', colors='w', fontsize=labelftsize)
    cb=plt.colorbar(CS3)
    cb.ax.tick_params(labelsize=tickftsize)
    cb.set_label(kwds["label"][2],fontsize=labelftsize+4)

    # fig, axs = plt.subplots(2, 2)
    # fig.subplots_adjust(hspace=0.3)
    # extends = ["neither", "both", "min", "max"]
    # cmap = plt.cm.get_cmap("winter")
    # cmap.set_under("magenta")
    # cmap.set_over("yellow")

    # for ax, extend in zip(axs.ravel(), extends):
        # cs = ax.contourf(X, Y, Z, levels, cmap=cmap, extend=extend, origin=origin)
        # fig.colorbar(cs, ax=ax, shrink=0.9)
        # ax.set_title("extend = %s" % extend)
        # ax.locator_params(nbins=4)

    # labels = [item.get_text() for item in ax.get_xticklabels(which="both")]
    # labels[0] = r"$10^{1}$"
    # ax.set_xticklabels(labels)
    plt.show()

if __name__ == '__main__':
    delta = 0.25

    # x = y = np.arange(-3.0, 3.01, delta)
    x = np.arange(10, 60, 1)        # footprint
    # xlog = np.log10(x)
    y = np.arange(10, 80, delta)        # latency
    # y = np.arange(-3, 3, delta)        # latency

    X, Y = np.meshgrid(x, y)
    # Z1 = plt.mlab.bivariate_normal(X, Y, 1.0, 1.0, 0.0, 0.0)
    # Z2 = plt.mlab.bivariate_normal(X, Y, 1.5, 0.5, 1, 1)
    # Z = 10 * (Z1 - Z2)
    Z = 1E3* plt.mlab.bivariate_normal(X, Y, 1, 1, 20, 30)


    nr, nc = Z.shape

    # Z[:nr//6, :nc//6] = 100

    # put NaNs in one corner:
    # Z[-nr//6:, -nc//6:] = np.nan
    # # contourf will convert these to masked


    # Z = np.ma.array(Z)
    # # mask another corner:
    # Z[:nr//6, :nc//6] = np.ma.masked

    # mask a circle in the middle:
    interior = np.sqrt((X**2) + (Y**2)) < 10
    # Z[interior] = np.ma.masked
    Z[interior] = 10

    kwds={"label":["Bit Rate ($Gbps$)","Energy Efficiency (pJ/bit)", "Footprint ($\mu m^{2}$)"]}
    fig_contourf(X,Y,Z,**kwds)

