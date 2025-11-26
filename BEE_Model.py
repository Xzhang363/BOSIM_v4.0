#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        BEE_Model.py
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

import numpy as np
from schematic import BOSIM_schematic
import Global_Var as g
from lib_E.PN_Model import PNClass
from lib_E.PIN_Model import PINClass
from lib_E.MOS_Model import MOSClass
# g.init()

#BEE: Basic Electrical Element
class _BEEClassPN(PNClass):
    def __init__(self):
        self.PN = PNClass.__init__(self)

class _BEEClassPIN(PINClass):
    def __init__(self):
        self.PIN = PINClass.__init__(self)

class _BEEClassMOS(MOSClass):
    def __init__(self):
        self.MOS = MOSClass.__init__(self)

if g.edevtype == "PN":
    BEEClass = _BEEClassPN
elif g.edevtype == "PIN":
    BEEClass = _BEEClassPIN
elif g.edevtype == "MOS":
    BEEClass = _BEEClassMOS

# test-bench
if __name__ == '__main__':
    print('\n******************* Electrical Middle Result ******************\n')
    # # PN=PNClass()
    # # PN.CalVoltJunction()
    # # PN.Delay()
    # # PN.Power()
    # # m,n=PN.TransferIndex()

    # BEE.Delay()
    # BEE.Power()
    # BEE.TransferIndex()
    BEE=BEEClass()

    print('\n************************ Simulation End ***********************\n')
