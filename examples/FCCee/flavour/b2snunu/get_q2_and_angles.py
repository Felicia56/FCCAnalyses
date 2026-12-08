#!/usr/bin/env python

######### get_q2_and_angles.py ###################
#                                                #
# Purpose: get q2 and angle definitions and plot #
#                                                #
##################################################

from argparse import ArgumentParser

from ROOT import RDataFrame, TCanvas, TLegend, kAzure, kCyan, kMagenta, kViolet, kOrange, kYellow, gStyle, gROOT
from array import array
import numpy as np
import os, sys


### My definitions ###



TitleDict = {
    "qsq"      : ["#font[12]{q^{2}}", "GeV^{2}/#font[12]{c}^{4}", 60, 0., 60.],
    "qsq_paper": ["#font[12]{q^{2}}", "GeV^{2}/#font[12]{c}^{4}", 60, -30., 30.],
    "E_Lb"     : ["#it{E}(#it{#Lambda}_{#it{b}}^{0})", "GeV", 70, 0, 70],
    "p_Lb"     : ["#it{p}(#it{#Lambda}_{#it{b}}^{0})", "GeV/#font[12]{c}", 70, 0., 70],
    "cosTL"    : ["cos#it{#theta_{#Lambda}}", "", 40, -1., 1.],
}



### My functions ###

def my_args():
    parser = ArgumentParser(description="Add q2 and angles")
    parser.add_argument('--filename', default='outputs/stage1/training/Lb2LNuNu/output.root',
                        required=False, help="Where is the output file?")
    args = parser.parse_args()
    return args.filename


def get_leg(key):
    leg = ""
    if "alt2" in key:
        leg = "#it{#Delta E} + #it{E}_{#it{#Lambda}}"
    elif "alt" in key:
        leg = "#it{E_{max hem}}"# = E(#it{#Lambda}_{#it{b}}^{0})"
    elif "true" in key:
        leg = "#it{E_{true}}"# = E(#it{#Lambda}_{#it{b}}^{0})"
    else:
        leg = "#it{E_{min hem}}"# = E(#it{#Lambda}_{#it{b}}^{0})"
        
    if "paper" in key:
        leg += " Paper"
    return leg




def draw_vars(dframe, var0, var1, var2, var3, var4=None, var5=None, var6=None):
    gStyle.SetLegendTextSize(0.05)
    c = TCanvas('c', 'c', 800, 600)
    leg = TLegend(0.68, 0.68, 0.88, 0.91)

    print(" >> Draw var", var0, var1, var2, var3, var4, var5, var6)

    #if var3 == "E_Lb_true":
    #    var3 = "MC_e[B_indx]"
    #if var3 == "p_Lb_true":
    #    var3 = "MC_p[B_indx]"
    
    #histo_q2a = dframe.Histo1D(var0)
    histo_q2a = dframe.Histo1D((var0, var0, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var0)
    maxi = histo_q2a.GetMaximum()
    xmini = histo_q2a.GetXaxis().GetXmin()
    xmaxi = histo_q2a.GetXaxis().GetXmax()
    #print(xmini, xmaxi)
    print("xmaxi:", maxi)
    
    #histo_q2b = dframe.Histo1D(var1)
    histo_q2b = dframe.Histo1D((var0, var0, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var1)
    maxi = max(maxi, histo_q2b.GetMaximum())
    xmini = min(xmini, histo_q2b.GetXaxis().GetXmin())
    xmaxi = max(xmaxi, histo_q2b.GetXaxis().GetXmax())
    #print(histo_q2b.GetXaxis().GetXmin(), histo_q2b.GetXaxis().GetXmax())
    print("xmaxi:", histo_q2b.GetMaximum())

    #histo_q2c = dframe.Histo1D(var2)
    histo_q2c = dframe.Histo1D((var0, var0, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var2)
    maxi = max(maxi, histo_q2c.GetMaximum())
    xmini = min(xmini, histo_q2c.GetXaxis().GetXmin())
    xmaxi = max(xmaxi, histo_q2c.GetXaxis().GetXmax())
    #print(histo_q2c.GetXaxis().GetXmin(), histo_q2c.GetXaxis().GetXmax())
    print("xmaxi:", histo_q2c.GetMaximum())

    if var4:
        histo_q2d = dframe.Histo1D(var4)
        maxi = max(maxi, histo_q2d.GetMaximum())
        xmini = min(xmini, histo_q2d.GetXaxis().GetXmin())
        xmaxi = max(xmaxi, histo_q2d.GetXaxis().GetXmax())
        print(histo_q2d.GetXaxis().GetXmin(), histo_q2d.GetXaxis().GetXmax())

    if var5:
        histo_q2e = dframe.Histo1D(var5)
        maxi = max(maxi, histo_q2e.GetMaximum())
        xmini = min(xmini, histo_q2e.GetXaxis().GetXmin())
        xmaxi = max(xmaxi, histo_q2e.GetXaxis().GetXmax())
        print(histo_q2e.GetXaxis().GetXmin(), histo_q2e.GetXaxis().GetXmax())

    if var6:
        histo_q2f = dframe.Histo1D(var6)
        maxi = max(maxi, histo_q2f.GetMaximum())
        xmini = min(xmini, histo_q2f.GetXaxis().GetXmin())
        xmaxi = max(xmaxi, histo_q2f.GetXaxis().GetXmax())
        print(histo_q2f.GetXaxis().GetXmin(), histo_q2f.GetXaxis().GetXmax())

    histo_q2g = dframe.Histo1D(var3)
    print("xmaxi:", histo_q2g.GetMaximum())

    histo_q2a = dframe.Histo1D((var0, var0, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var0)
    histo_q2a.SetTitle("")
    title = TitleDict[var0][0]
    if var0 in ["E_Lb", "p_Lb", "qsq", "qsq_paper"]:
        title = title + " [" + TitleDict[var0][1] + "]"
    histo_q2a.GetXaxis().SetTitle( title )
    #binsize = (xmaxi - xmini)/100
    binsize = (TitleDict[var0][4] - TitleDict[var0][3])/TitleDict[var0][2]
    print(TitleDict[var0][4], TitleDict[var0][3], TitleDict[var0][2], binsize)
    histo_q2a.GetYaxis().SetTitle("Candidates/("+str(int(binsize))+TitleDict[var0][1]+")")

    histo_q2a.SetLineColor(kAzure-2)
    histo_q2a.SetMarkerColor(kAzure-2)
    histo_q2a.SetMaximum(1.2*maxi)
    histo_q2a.SetMarkerSize(2)
    histo_q2a.DrawCopy("P")

    histo_q2b.SetLineColor(kCyan+3)
    histo_q2b.SetMarkerColor(kCyan+3)
    histo_q2b.SetMarkerSize(2)
    histo_q2b.DrawCopy("P SAME")

    histo_q2c.SetLineColor(kViolet-7)
    histo_q2c.SetMarkerColor(kViolet-7)
    histo_q2c.SetMarkerSize(2)
    histo_q2c.DrawCopy("P SAME")

    if var4:
        histo_q2d.SetLineColor(kMagenta-2)
        histo_q2d.SetMarkerColor(kMagenta-2)
        histo_q2d.SetMarkerSize(2)
        histo_q2d.DrawCopy("P SAME")

    if var5:
        histo_q2e.SetLineColor(kOrange+4)
        histo_q2e.SetMarkerColor(kOrange+4)
        histo_q2e.SetMarkerSize(2)
        histo_q2e.DrawCopy("P SAME")

    if var6:
        histo_q2f.SetLineColor(kYellow-3)
        histo_q2f.SetMarkerColor(kYellow-3)
        histo_q2f.SetMarkerSize(2)
        histo_q2f.DrawCopy("P SAME")
    
    histo_q2g.SetLineColor(kYellow-3)
    histo_q2g.SetMarkerColor(kYellow-3)
    histo_q2g.SetMarkerSize(2)
    histo_q2g.DrawCopy("P SAME")
    
    c.Update()

    leg.AddEntry(histo_q2a.GetPtr(), get_leg(var0), "lp") 
    leg.AddEntry(histo_q2b.GetPtr(), get_leg(var1), "lp") 
    leg.AddEntry(histo_q2c.GetPtr(), get_leg(var2), "lp") 
    leg.AddEntry(histo_q2g.GetPtr(), get_leg(var3), "lp")
    if var4:
        leg.AddEntry(histo_q2d.GetPtr(), get_leg(var4), "lp")
    if var5:
        leg.AddEntry(histo_q2e.GetPtr(), get_leg(var5), "lp")
    if var6:
        leg.AddEntry(histo_q2f.GetPtr(), get_leg(var6), "lp") 

    leg.Draw()
    c.Update()
    
    c.SaveAs(f"Comparison_{var0}.pdf")
    c.Close()
    return None

def get_true_vars(dframe):
    # Loop over entries..
    # Neutrinos are D2 & D3. 
    
    #df_filtered = df.Filter("std::abs(MC_PDF) == 5122")
   
    df = dframe.AsNumpy(["MC_PDG","MC_n","MC_D1","MC_D2","MC_D3","MC_D4","MC_px","MC_py","MC_pz","MC_p","MC_e",
                         "qsq", "qsq_paper","qsq_alt", "qsq_paper_alt", "qsq_alt2", "qsq_paper_alt2",
                         "E_Lb", "E_Lb_alt", "E_Lb_alt2",
                         "p_Lb", "p_Lb_alt", "p_Lb_alt2",
                         "E_L_Lbrest", "E_L_Lbrest_alt", "E_L_Lbrest_alt2",
                         "cosTL", "cosTL_alt", "cosTL_alt2",
                         "pPiCandidates_truth" # pointer to the truth Lambda candidate
                         ])
    ## Check : pPiCandidates_truth,
    
    nbr = df["MC_PDG"].shape[0]
    #print("nbr", nbr)
    #print("n", df["MC_n"]) # N mc particles within event

    qsq_vals_column = np.zeros(nbr)
    E_Lb_vals_column = np.zeros(nbr)
    p_Lb_vals_column = np.zeros(nbr)
    
    #print("nbr:", nbr)
    
    for iev in range(nbr):
        qsq_vals  = []
        E_Lb_vals = []
        p_Lb_vals = []
        
        Lb_pos_list = np.where(np.abs(df["MC_PDG"][iev]) == 5122)[0]
        #print("Lb pos list:", Lb_pos_list)

        #if len(Lb_pos_list) == 1:
        Lb_indx = Lb_pos_list[0] 
        #print("Lb indx:", Lb_indx)

        E_Lb_true = df["MC_e"][iev][int(Lb_indx)]
        p_Lb_true = df["MC_p"][iev][int(Lb_indx)]
        
        #print("MC D2:", df["MC_D2"][iev])

        d1 = df["MC_D1"][iev][int(Lb_indx)]
        d2 = df["MC_D2"][iev][int(Lb_indx)]
        d3 = df["MC_D3"][iev][int(Lb_indx)]
        d4 = df["MC_D4"][iev][int(Lb_indx)]

        #print("d2:", d2)
        #print("d3:", d3)

        #print(type(d3), d3<0)

        # otherwise no particle associated if -999
        if d2<0 or d3<0:
            print("d1,d4:", d1, d4)
        else:    
            pdg_d2 = df["MC_PDG"][iev][d2]
            pdg_d3 = df["MC_PDG"][iev][d3]
        
            #print("Check if MC match:", np.abs(pdg_d2) == 12 , "and", pdg_d3 == -pdg_d2,"(", pdg_d2, pdg_d3, ")")

            #DeltaE2 = (df["MC_e"][iev][d2] + df["MC_e"][iev][d3])**2
            #DeltaP2 = (df["MC_px"][iev][d2] + df["MC_px"][iev][d3])**2 + (df["MC_py"][iev][d2] + df["MC_py"][iev][d3])**2 + (df["MC_pz"][iev][d2] + df["MC_pz"][iev][d3])**2
            #qsq_true = DeltaE2 - DeltaP2

            p  = df["MC_p"][iev][d2]
            px = df["MC_px"][iev][d2]
            py = df["MC_py"][iev][d2]
            pz = df["MC_pz"][iev][d2]
            e  = df["MC_e"][iev][d2]
            #print(p, np.sqrt(px*px + py*py + pz*pz), e)

            #print("qsq true: ", qsq_true)
            if (np.abs(pdg_d2) == 12)  and (pdg_d3 == -pdg_d2):
                #qsq_vals.append(qsq_true)
                E_Lb_vals.append(E_Lb_true)
                p_Lb_vals.append(p_Lb_true)
                
        if len(np.where(np.abs(df["MC_PDG"][iev]) == 5122)[0]) == 2:
            print("Second Lb")
            Lb_indx = Lb_pos_list[1] 
            #print("Lb indx:", Lb_indx)
            
            d1 = df["MC_D1"][iev][int(Lb_indx)]
            d2 = df["MC_D2"][iev][int(Lb_indx)]
            d3 = df["MC_D3"][iev][int(Lb_indx)]
            d4 = df["MC_D4"][iev][int(Lb_indx)]

            E_Lb_true = df["MC_e"][iev][int(Lb_indx)]
            p_Lb_true = df["MC_p"][iev][int(Lb_indx)]
            
            #print("d2:", d2)
            #print("d3:", d3)
            #print("d1,d4:", d1, d4)

            if d2>0 and d3>0:
                pdg_d2 = df["MC_PDG"][iev][d2]
                pdg_d3 = df["MC_PDG"][iev][d3]

                #print(pdg_d2, pdg_d3)    
                #print("Check if MC match:", np.abs(pdg_d2) == 12 , "and", pdg_d3 == -pdg_d2)
            
                #DeltaE2 = (df["MC_e"][iev][d2] + df["MC_e"][iev][d3])**2
                #DeltaP2 = (df["MC_px"][iev][d2] + df["MC_px"][iev][d3])**2 + (df["MC_py"][iev][d2] + df["MC_py"][iev][d3])**2 + (df["MC_pz"][iev][d2] + df["MC_pz"][iev][d3])**2
                #qsq_true = DeltaE2 - DeltaP2
        
                #print("qsq true: ", qsq_true)
                #qsq_vals.append(qsq_true)
                if (np.abs(pdg_d2) == 12)  and (pdg_d3 == -pdg_d2):
                    E_Lb_vals.append(E_Lb_true)
                    p_Lb_vals.append(p_Lb_true)
 
        elif len(np.where(np.abs(df["MC_PDG"][iev]) == 5122)[0]) > 2:
            print("Something weird is happening. More than 2 Lb's. EXIT")
            return None

        #print("length of E(Lb) is:", len(E_Lb_vals), type(E_Lb_vals), type(E_Lb_vals[0]))
        if len(E_Lb_vals)>1:
            print("Length of E(Lb) is too long:", len(E_Lb_vals), type(E_Lb_vals), type(E_Lb_vals[0]))
        
        #qsq_vals_column[iev] = qsq_true
        E_Lb_vals_column[iev] = E_Lb_vals[0]
        p_Lb_vals_column[iev] = p_Lb_vals[0]

    #df["qsq_true"] = qsq_vals_column
    df["E_Lb_true"] = E_Lb_vals_column
    df["p_Lb_true"] = p_Lb_vals_column
    
    #print("min:", qsq_vals_column.min(), "max:", qsq_vals_column.max())
    '''
    #df.Define("E_Lb_true", df["MC_e"][abs(df['MC_PDG'])==5122])
    #df.Define("p_Lb_true", df["MC_p"][abs(df['MC_PDG'])==5122])
    df.Define("px_Lb_true", df["MC_p"][abs(df['MC_PDG'])==5122])
    df.Define("py_Lb_true", df["MC_p"][abs(df['MC_PDG'])==5122])
    df.Define("pz_Lb_true", df["MC_p"][abs(df['MC_PDG'])==5122])
    df.Define("Lbvec_true", "ROOT::Math::PxPyPzEVector(px_Lb_true, py_Lb_true, pz_Lb_true, E_Lb_true)")
    df.Define("Lvec_L", "ROOT::Math::PxPyPzEVector(px_L_true, )")
    '''
    return df

'''
def draw_costl(dframe):
    gStyle.SetLegendTextSize(0.05)
    c = TCanvas('c', 'c', 800, 600)
    leg = TLegend(0.68, 0.68, 0.88, 0.91)
    
    histo_q2a = dframe.Histo1D(("cosTL", "cosTL", 40, -1, 1), "cosTL")
    histo_q2b = dframe.Histo1D("cosTL_alt")
    histo_q2c = dframe.Histo1D("cosTL_alt2")

    histo_q2a.GetXaxis().SetTitle("cos#it{#theta_{#Lambda}}")
    histo_q2a.GetYaxis().SetTitle("Candidates/("+str(round(2.0/40.0,3))+")")
    histo_q2a.SetLineColor(kAzure-2)
    histo_q2a.SetMarkerColor(kAzure-2)
    histo_q2a.SetMarkerSize(2)
    histo_q2a.DrawCopy("P")

    histo_q2b.SetLineColor(kViolet-7)
    histo_q2b.SetMarkerColor(kViolet-7)
    histo_q2b.SetMarkerSize(2)
    histo_q2b.DrawCopy("P SAME")

    histo_q2c.SetLineColor(kOrange+4)
    histo_q2c.SetMarkerColor(kOrange+4)
    histo_q2c.SetMarkerSize(2)
    histo_q2c.DrawCopy("P SAME")

    c.Update()

    leg.AddEntry(histo_q2a.GetPtr(), "Emin", "lp") 
    leg.AddEntry(histo_q2b.GetPtr(), "Emax", "lp") 
    leg.AddEntry(histo_q2c.GetPtr(), "#Delta E", "lp") 

    leg.Draw()
    c.Update()
    
    c.SaveAs("Comparison_cosTL.pdf")
    c.Close()
    return None
'''

### Main part ###

if __name__ == '__main__':
    gStyle.SetOptStat("")
    gROOT.SetBatch(True)
    gROOT.LoadMacro("./lhcbstyle.C")

    fname = my_args()

    print(" >> Plotting hemisphere variables")
    ## Do we understand our hemispheres? 

    # Which hemisphere is our signal hemisphere ? angle is "(EVT_Thrust_X*pPiCandidates_px + EVT_Thrust_Y*pPiCandidates_py + EVT_Thrust_Z*pPiCandidates_pz)/(sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z*EVT_Thrust_Z)*pPiCandidates_p)>>h(100, -2, 2)"
    # Same as thrust angle? : events->Draw("(EVT_Thrust_X*pPiCandidates_px + EVT_Thrust_Y*pPiCandidates_py + EVT_Thrust_Z*pPiCandidates_pz)/(sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z*EVT_Thrust_Z)*pPiCandidates_p - cos(pPiCandidates_anglethrust))>>h(100, -2, 2)")

    # Check cut "has_anglethrust_emin>0" saved in "CUT_hasCandEmin"

    ## Do we understand our inputs?
    # "Vertex_d2PV" : distance of to PV and significance "Vertex_d2PV/Vertex_d2PVErr"
    # E_L = E_L_constr : calculation with pPiCandidates_p and pPiCandidates_mass / 1.115683 GeV ?
    # !!! If multiple candidates -> fill Lvec_L correctly

    df = RDataFrame("events", fname)
    
    ## Add cosTL_true + E_L_Lb calculation
    dframe = df#get_true_vars(df)
    
    ## Do these shapes make sense?
    draw_vars(dframe, "E_Lb", "E_Lb_alt", "E_Lb_alt2", "E_Lb_true")
    draw_vars(dframe, "p_Lb", "p_Lb_alt", "p_Lb_alt2", "p_Lb_true")

    ## Truth matching:
    # Check MC_Vertex_PDG(mother/gmother)
    
    # Obtaining results of
    #draw_vars(dframe, "E_L_Lbrest", "E_L_Lbrest_alt", "E_L_Lbrest_alt2")#, "E_L_Lbrest_true")
    #draw_vars(dframe, "cosTL", "cosTL_alt", "cosTL_alt2")#, "cosTL_true")
    draw_vars(dframe, "qsq", "qsq_alt", "qsq_alt2", "qsq_true")
    draw_vars(dframe, "qsq_paper", "qsq_paper_alt", "qsq_paper_alt2", "qsq_true")
    
    
    ## Calculate resolution of q2, cosTL and E_L_Lbrest, E_L_Lbrest_alt, E_L_Lbrest_alt2
    # need to calculate true cosTL and true E_L_Lbrest
    
    # same values E_L and E_L_constr
    
    print("-- input --")
    df.Display(["E_Lb", "E_Lb_alt", "E_Lb_alt2", "E_Lb_true"], 5).Print()
    #df.Display(["E_Lb", "E_Lb_alt", "E_Lb_alt2", "MC_e[B_indx]"], 5).Print()
    
    #df.Display(["EVT_ThrustEmax_E", "EVT_ThrustEmin_E", "E_L", "E_L_constr"], 5).Print()
    #print("-- qsq --")
    df.Display(["qsq","qsq_paper","qsq_alt","qsq_paper_alt","qsq_alt2","qsq_paper_alt2","qsq_true"], 5).Print()

    ## needed for dframe
    #print("qsq (Emin) - qsq paper (Emin) - qsq (Emax) - qsq paper (Emax) - qsq (Delta E) - qsq paper (Delta E) - qsq true")
    #for i in range(15):
    #    print(
    #        dfnew["qsq"][i], " - ", 
    #        dfnew["qsq_paper"][i], " - ",
    #        dfnew["qsq_alt"][i], " - ",
    #        dfnew["qsq_paper_alt"][i], " - ",
    #        dfnew["qsq_alt2"][i], " - ",
    #        dfnew["qsq_paper_alt2"][i], " - ",
    #        dfnew["qsq_true"][i]
    #    )
    

# EOF


