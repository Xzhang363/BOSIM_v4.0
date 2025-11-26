#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        BOSIM.py
#*
#* File Developer:   Xuanqi Chen
#*
#* Software:         BOSIM Basic Optical Switch Integration Model
#* Software Version: 4.0
#* Author:           Xuanqi Chen, Jiang Xu
#*
#* Past Members:     Xianqing Zhang, Yuxiang Fu, Yi-Shing Chang, Jun Feng, Jiaxu Zhang, Shixi Chen
#*
#* The copyright information of this software can be found in the file LICENSE.
#*
#**************************************************************************************************/
# encoding: utf-8

import Global_Var as g
g.init()
g.printprofile()
from BOE_Model import BOEClass
from BEE_Model import BEEClass
from schematic import BOSIM_schematic

class BOSIM():
    def __init__(self):
        BOEClass.__init__(self)
        # BEEClass.__init__(self)
        pass
    def schematic(self):
        BOSIM_schematic()
    # def steady(self):
    # def transient(self):


if __name__ == '__main__':
    print('\n********************* Middle Result *******************\n')
    bosim = BOSIM()
    # g.analysisstate="transient"
    # bosim.MR.modulator()
    # bosim.MR.eyediagram()
    # bosim.MR.waveform()
    # bosim.MR.spectrum()
    # bosim.MR.PhaseEfficiency()
    # bosim.MR.switch()
    g.Rmr=50
    bosim.MR.temperaturespectrum()
    # g.analysisstate="steady"
    # bosim.MR.modulator()
    print('\n************************ Simulation End ***********************\n')
