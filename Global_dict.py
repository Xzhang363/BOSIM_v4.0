#!/usr/bin/env python
#/***************************************************************************************************
#* File Name:        Global_dict.py 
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

# kwargs and config-file name mapping
dict = {
        # ==============================
        # Simulator Profile
        # ==============================
        "Notebook": "isjupyter",
        "Analysis State": "analysisstate",
        "Middle Fig": "middlefigflag",

        # ==============================
        # Electrical_Parameters
        # ==============================
        "Electrical Device":"edevtype",
        "PNType": "pntype",
        "Modulation Mechanism": "modmech",

        #=== Semiconductor
        "P-area-NA":"N_A",
        "I-area-NI":"N_I",          # PIN
        "N-area-ND":"N_D",
        "P-area-x":"x_p",
        "I-area-x":"x_i",           # PIN
        "N-area-x":"x_n",

        "Temperature": "tempr",

        "epsilon0": "epsilon0",
        "epsilonr_Si": "epsilonrsi",
        "bolzman constant": "k_sem",

        "q": "q_elec",
        "ni": "ni",

        "Dp": "Dp",
        "Dn": "Dn",

        "Lp": "Lp",
        "Ln": "Ln",
        "Deplation Width Correction Factor":"alpha_wd",
        "Absorption Correction Factor":"alpha_absorp",

        #=== Spice Model Params
        "TT": "tau",
        "Series-Resistance":"Rs",
        "I_S":"I_S",
        "n_pn":"n_pn",
        "V0": "V0",
        "V_hj": "V_hj",
        "Cj0": "Cj0",
        "Vt": "Vt",
        # "q": "q",
        "IBV": "IBV",
        "BV": "BV",

        #=== Simulation Params
        "Min_Voltage":"vmin",
        "Max_Voltage":"vmax",
        "Init_Voltage":"vinit",
        "VSweepnum":"vsweepnum",
        "Volt Measure Point":"vmm",
        "spectrum color": "color_spec_fig",
        "spectrum axis limit": "xylim_spec_fig",        # spectrum x,y limit for fig

        "DC_Bias":"dc_bias",
        "Vpp": "vpp",
        "Frequency":"freq",
        "Period":"t_cycle",
        "Periodnum":"num_cycle",
        "TimeSweepnum":"tsweepnum",
        "WidthSweepnum":"wsweepnum",
        "naSweepnum":"nasweepnum",
        "pdwidth_SweepNum":"pdwidth_num",       # P delpetion area sweep num
        "EyeScale":"eyescale",
        "EyeColor":"eyecolor",
        "EyePeriodnum":"eyeperiodnum",
        "EyePointloc":"eyepointloc",
        "Eyeyaxisprofile":"eyeyaxisprofile",

        # ==============================
        # Optical_Parameters
        # ==============================
        "Optical Device":"odevtype",        # optical device type

        # === Semiconductor Model Params
        "substrate refractive index": "n_sub",      # silica
        "guiding film refractive index": "n_ps",     # silicon as usual
        "clad refractive index": "n_clad",         # air
        "air refractive index": "n_air",         # air

        "guiding film absorption": "alpha_ps0",          # initial absorption of film
        "waveguide absorption": "alpha_wg0",          # initial absorption of film

        # === Simulation Params
        "central wavelength": "lam0",
        "min_wavelength": "lam_min",
        "max_wavelength":"lam_max",
        "wavelength resolution": "lam_num",

        # === Phaseshifter
        "rib width": "rib_width_ps",
        "film height": "h_film_ps",
        "etching depth":"d_etch_ps",
        "cladding height": "h_clad_ps",
        "pn offset": "offset_pn_ps",              #// x or y offset to center, PN interface
        "pn horizontal offset": "offset_pn_hori_ps",              #// x or y offset to center, PN interface
        "pn vertical offset": "offset_pn_vert_ps",              #// x or y offset to center, PN interface
        "Phaseshifter Length": "len_ps",
        "Arm Difference Length": "len_arm_diff",

        # Coupler----
        "coupler_length":"len_cp",         #cp_l
        "coupler_width":"width_cp",
        "coupler_gap":"gap_cp",
        "coupler_height":"height_cp",
        "coupler_effective_refractive_index":"nref_cp",
        "coupler_beta":"beta_cp",
        "coupler_kab":"kab_cp",             #cp_kab

        # MR----
        "input signal field_amplitude(Ein)": "E_in",
        "radius":"Rmr",
        "Phaseshifter Ratio": "Rmr_ratio",
        "Rmr_ratio": "Rmr_ratio",
        "wavelength shift": "lam_shift",

        # MZ----
        "CouplerType":"couplertype",
        "MMI-1 Type": "type1_MMI",
        "MMI-2 Type": "type2_MMI",
        "MMI width": "width_MMI_cp",
        "MMI waveguide width":"width_MMI_wg",
        "MMI waveguide thickness": "thickness_MMI",
        "MMI length": "len_MMI",

        "MMI-waveguide offset": "offset_MMI",
        }

if __name__ == '__main__':
    print(dict)
