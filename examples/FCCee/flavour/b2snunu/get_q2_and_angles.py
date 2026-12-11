#!/usr/bin/env python

######### get_q2_and_angles.py ###################
#                                                #
# Purpose: get q2 and angle definitions and plot #
#                                                #
##################################################

from argparse import ArgumentParser

from ROOT import RDataFrame, TCanvas, TLegend, kAzure, kCyan, kMagenta, kViolet, kOrange, kYellow, gStyle, gROOT, TVector3
from array import array
import numpy as np
import os, sys


### My definitions ###



TitleDict = {
    "qsq"      : ["#font[12]{q^{2}}", "GeV^{2}/#font[12]{c}^{4}", 50, 0., 25.],
    "qsq_paper": ["#font[12]{q^{2}}_{paper}", "GeV^{2}/#font[12]{c}^{4}", 60, -35., 25.],
    "E_Lb"     : ["#it{E}(#it{#Lambda}_{#it{b}}^{0})", "GeV", 70, 0, 70],
    "p_Lb"     : ["#it{p}(#it{#Lambda}_{#it{b}}^{0})", "GeV/#font[12]{c}", 70, 0., 70],
    "E_Lb_Lbrest"     : ["#it{E}_{#it{#Lambda}_{#it{b}}^{0}-frame}(#it{#Lambda}_{#it{b}}^{0})", "GeV", 70, 0, 70],
    "p_Lb_Lbrest"     : ["#it{p}_{#it{#Lambda}_{#it{b}}^{0}-frame}(#it{#Lambda}_{#it{b}}^{0})", "GeV/#font[12]{c}", 70, 0., 70],
    "E_L_Lbrest"     : ["#it{E}_{#it{#Lambda}-frame}(#it{#Lambda}_{#it{b}}^{0})", "GeV", 70, 0, 70],
    "cosTL"    : ["cos#it{#theta_{#Lambda}}", "", 40, -1., 1.],
    "qsq_HemDiff"      : ["#font[12]{q^{2}}", "GeV^{2}/#font[12]{c}^{4}", 25, 0., 25.],
    "qsq_paper_HemDiff": ["#font[12]{q^{2}}_{paper}", "GeV^{2}/#font[12]{c}^{4}", 30, -30., 30.],
    "E_Lb_HemDiff"     : ["#it{E}(#it{#Lambda}_{#it{b}}^{0})", "GeV", 70, 0, 70],
    "p_Lb_HemDiff"     : ["#it{p}(#it{#Lambda}_{#it{b}}^{0})", "GeV/#font[12]{c}", 70, 0., 70],
    "cosTL_HemDiff"    : ["cos#it{#theta_{#Lambda}}", "", 40, -1., 1.],
}

DiffDict = {
    "px_Lb_true": ["#it{p_{x,norm}}(#it{#Lambda_{b}}^{0}) - #it{x_{thrust}}",
                   "GeV/#font[12]{c}", 100, -2, 2],
    "py_Lb_true": ["#it{p_{y,norm}}(#it{#Lambda_{b}}^{0}) - #it{y_{thrust}}",
                   "GeV/#font[12]{c}", 100, -2, 2],
    "pz_Lb_true": ["#it{p_{z,norm}}(#it{#Lambda_{b}}^{0}) - #it{z_{thrust}}",
                   "GeV/#font[12]{c}", 100, -2, 2],
    "px_nunu_true": ["#it{p_{x,norm}}(#it{#nu#bar{#nu}}) - #it{x_{thrust}}",
                     "GeV/#font[12]{c}", 100, -2, 2],
    "py_nunu_true": ["#it{p_{y,norm}}(#it{#nu#bar{#nu}}) - #it{y_{thrust}}",
                     "GeV/#font[12]{c}", 100, -2, 2],
    "pz_nunu_true": ["#it{p_{z,norm}}(#it{#nu#bar{#nu}}) - #it{z_{thrust}}",
                     "GeV/#font[12]{c}", 100, -2, 2],
    "EVT_NpPi"  : ["N(#it{#Lambda})", "", 100, 5, 5],
    "E_L"       : ["#it{E}(#it{#Lambda})", "GeV", 100, -0.5, 0.5],
}

otherDict = {
    "px_Lb_true": ["#it{p_{x,norm}}(#it{#Lambda_{b}}^{0}) - #it{p_{x,norm}}(#it{#Lambda})",
                   "GeV/#font[12]{c}", 100, -2, 2],
    "py_Lb_true": ["#it{p_{y,norm}}(#it{#Lambda_{b}}^{0}) - #it{p_{y,norm}}(#it{#Lambda})",
                   "GeV/#font[12]{c}", 100, -2, 2],
    "pz_Lb_true": ["#it{p_{z,norm}}(#it{#Lambda_{b}}^{0}) - #it{p_{z,norm}}(#it{#Lambda})",
                   "GeV/#font[12]{c}", 100, -2, 2],
}



PullDict = {
    "px_Lb_true": ["(#it{p_{x,norm}}(#it{#Lambda_{b}}^{0}) - #it{x_{thrust}})/#it{#Delta x_{thrust}}",
                   "GeV/#font[12]{c}", 100, -0.5, 0.5],
    "py_Lb_true": ["(#it{p_{y,norm}}(#it{#Lambda_{b}}^{0}) - #it{y_{thrust}})/#it{#Delta y_{thrust}}",
                   "GeV/#font[12]{c}", 100, -0.5, 0.5],
    "pz_Lb_true": ["(#it{p_{z,norm}}(#it{#Lambda_{b}}^{0}) - #it{z_{thrust}})/#it{#Delta z_{thrust}}",
                   "GeV/#font[12]{c}", 100, -0.5, 0.5],
    "px_nunu_true": ["(#it{p_{x,norm}}(#it{#nu#bar{#nu}}) - #it{x_{thrust}})/#it{#Delta x_{thrust}}",
                     "GeV/#font[12]{c}", 100, -2, 2],
    "py_nunu_true": ["(#it{p_{y,norm}}(#it{#nu#bar{#nu}}) - #it{y_{thrust}})/#it{#Delta y_{thrust}}",
                   "GeV/#font[12]{c}", 100, -2, 2],
    "pz_nunu_true": ["(#it{p_{z,norm}}(#it{#nu#bar{#nu}}) - #it{z_{thrust}})/#it{#Delta z_{thrust}}",
                     "GeV/#font[12]{c}", 100, -2, 2],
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
    if "HemDiff" in key:
        leg = "#it{E_{min,hem}^{vis}} + #it{E_{max,hem}^{vis}} + #it{E}_{#it{#Lambda}}"##it{#Delta E}
    elif "RecoilDiff" in key:
        leg = "M_{Z} - #it{E_{both,hem}^{vis}} + #it{E}_{#it{#Lambda}}"
    elif "SignalSide" in key:
        leg = "M_{Z}/2 - #it{E_{min,hem}^{vis}} + #it{E}_{#it{#Lambda}}"
    elif "alt" in key:
        leg = "#it{E_{max,hem}^{vis}}"
    elif "true" in key:
        leg = "#it{E_{true}}"
    else:
        leg = "#it{E_{min,hem}^{vis}}"
    return leg



def draw_pulls(dframe, myfolder, var0, var1, unc=None, norm=None, norm2=None, add=None):
    gStyle.SetLegendTextSize(0.05)
    c = TCanvas('c', 'c', 800, 600)
    #leg = TLegen(0.68, 0.68, 0.88, 0.91)

    myDict = DiffDict
    if add != None:
        myDict = otherDict
    else:
        add = ""

    myvar0 = var0
    if norm != None:
        myvar0 = f"{var0}/{norm}"
    myvar1 = var1
    if norm2 != None:
        myvar1 = f"{var1}/{norm2}"


    myvar = f"{myvar0} - {myvar1}"
    if unc != None:
        myunc = unc
        myvar = f"({myvar0} - {myvar1})/{myunc}"
        add = "_wUnc"
        myDict = PullDict
        if norm2 != None:
            myunc = f"{unc}/{norm2}"

             
    h = dframe.Define("Pull", myvar).Histo1D(("h", "h", myDict[var0][2], myDict[var0][3], myDict[var0][4]), "Pull")
    ## Axis title as var0
    h.SetTitle("")

    unitInX = ""
    title = myDict[var0][0]
    if var0 in ["E_L", "px_Lb_true", "px_nunu_true", "py_Lb_true", "py_nunu_true", "pz_Lb_true", "pz_nunu_true"] and unc != None:
        title = title + " [" + myDict[var0][1] + "]"
        unitInX = " "+myDict[var0][1]
        
    h.GetXaxis().SetTitle( title )

    binsize = (myDict[var0][4] - myDict[var0][3])/myDict[var0][2]
    print(myDict[var0][4], myDict[var0][3], myDict[var0][2], binsize)
    
    h.GetYaxis().SetTitle("Candidates/(" + str(round(binsize, 3)) + unitInX + ")")

    h.Draw("P E1")
    c.SaveAs(f"{myfolder}Comparison_pull_{var0}{add}.pdf")

    c.Close()
    return None

    
    

def draw_vars(dframe, myfolder, var0, var1, var2, var3, var4=None, var5=None, var6=None):
    gStyle.SetLegendTextSize(0.05)
    c = TCanvas('c', 'c', 800, 600)
    bottom = 0.68
    if var4: bottom -= 0.055
    if var5: bottom -= 0.055
    if var6: bottom -= 0.055
    leg = TLegend(0.15, bottom, 0.58, 0.91)

    
    print(" >> Draw var", var0, var1, var2, var3, var4, var5, var6)

    ## Already only in our xaxis window - otherwise messing with the maximum in y 
    
    histo_q2a = dframe.Histo1D((var0, var0, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var0)
    maxi = histo_q2a.GetMaximum()
    print("xmaxi:", maxi)

    histo_q2a.SetTitle("")
    title = TitleDict[var0][0]
    if var0 in ["E_Lb", "p_Lb", "qsq", "qsq_paper"]:
        title = title + " [" + TitleDict[var0][1] + "]"
    histo_q2a.GetXaxis().SetTitle( title )
    #binsize = (xmaxi - xmini)/100
    binsize = (TitleDict[var0][4] - TitleDict[var0][3])/TitleDict[var0][2]
    print(TitleDict[var0][4], TitleDict[var0][3], TitleDict[var0][2], binsize)
    histo_q2a.GetYaxis().SetTitle("Candidates/("+str(round(binsize, 1))+" "+TitleDict[var0][1]+")")
    histo_q2a.SetLineColor(kAzure-2)
    histo_q2a.SetMarkerColor(kAzure-2)
    
    #histo_q2b = dframe.Histo1D(var1)
    histo_q2b = dframe.Histo1D((var0, var0, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var1)
    maxi = max(maxi, histo_q2b.GetMaximum())
    print("xmaxi:", histo_q2b.GetMaximum())

    histo_q2b.SetLineColor(kCyan+3)
    histo_q2b.SetMarkerColor(kCyan+3)
    
    #histo_q2c = dframe.Histo1D(var2)
    histo_q2c = dframe.Histo1D((var0, var0, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var2)
    maxi = max(maxi, histo_q2c.GetMaximum())
    print("xmaxi:", histo_q2c.GetMaximum())

    histo_q2c.SetLineColor(kViolet-7)
    histo_q2c.SetMarkerColor(kViolet-7)
    
    if var4:
        histo_q2d = dframe.Histo1D((var4, var4, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var4)
        maxi = max(maxi, histo_q2d.GetMaximum())
        print("xmaxi:", histo_q2d.GetMaximum())
        
        histo_q2d.SetLineColor(kMagenta-6)
        histo_q2d.SetMarkerColor(kMagenta-6)

    if var5:
        histo_q2e = dframe.Histo1D((var5, var5, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var5)
        maxi = max(maxi, histo_q2e.GetMaximum())
        print("xmaxi:", histo_q2e.GetMaximum())

        histo_q2e.SetLineColor(kOrange+2)
        histo_q2e.SetMarkerColor(kOrange+2)

    if var6:
        histo_q2f = dframe.Histo1D((var6, var6, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var6)
        maxi = max(maxi, histo_q2f.GetMaximum())
        print("xmaxi:", histo_q2f.GetMaximum())
        histo_q2f.SetLineColor(kYellow-3)
        histo_q2f.SetMarkerColor(kYellow-3)

    histo_q2g = dframe.Histo1D((var3, var3, TitleDict[var0][2], TitleDict[var0][3], TitleDict[var0][4]), var3)
    print("xmaxi:", histo_q2g.GetMaximum())
    histo_q2a.SetMaximum(1.2*maxi)
    histo_q2a.DrawCopy("P E1")
    histo_q2b.DrawCopy("P E1 SAME")
    histo_q2c.DrawCopy("P E1 SAME")
    if var4: histo_q2d.DrawCopy("P E1 SAME")
    if var5: histo_q2e.DrawCopy("P E1 SAME")
    if var6: histo_q2f.DrawCopy("P E1 SAME")

    
    histo_q2g.SetLineColor(kYellow-3)
    histo_q2g.SetMarkerColor(kYellow-3)
    #histo_q2g.SetMarkerSize(2)
    histo_q2g.DrawCopy("P E1 SAME") 
   
    c.Update()

    leg.AddEntry(histo_q2a.GetPtr(), get_leg(var0), "lp") 
    leg.AddEntry(histo_q2b.GetPtr(), get_leg(var1), "lp") 
    leg.AddEntry(histo_q2c.GetPtr(), get_leg(var2), "lp") 
    if var4:
        leg.AddEntry(histo_q2d.GetPtr(), get_leg(var4), "lp")
    if var5:
        leg.AddEntry(histo_q2e.GetPtr(), get_leg(var5), "lp")
    if var6:
        leg.AddEntry(histo_q2f.GetPtr(), get_leg(var6), "lp") 
    leg.AddEntry(histo_q2g.GetPtr(), get_leg(var3), "lp")

    leg.Draw()
    c.Update()
    
    c.SaveAs(f"{myfolder}Comparison_{var0}.pdf")
    c.Close()
    return None


def get_angle(dframe, myfolder, varTrue, varReco):
    print("\n > Start with:", varTrue, varReco)
    if  varTrue == "p_Lb_true" and varReco == "EVT_Thrust":
        df = (dframe.Define("vecTrue", "TVector3(px_Lb_true[0], py_Lb_true[0], pz_Lb_true[0])")
              .Define("vecReco", "TVector3(EVT_Thrust_X, EVT_Thrust_Y, EVT_Thrust_Z)")
              .Define("cosAlpha", "(vecReco.Unit()).Dot(vecTrue.Unit())")
              )
        xTitle = "cos #alpha(#vec{p}_{#Lambda_{b}^{0}}^{true}, #vec{a}_{thrust})"
    elif varTrue =="p_nunu_true" and varReco == "EVT_Thrust":
        df = (dframe.Define("vecTrue", "TVector3(px_nunu_true[0], py_nunu_true[0], pz_nunu_true[0])")
              .Define("vecReco", "TVector3(EVT_Thrust_X, EVT_Thrust_Y, EVT_Thrust_Z)")
              .Define("cosAlpha", "(vecReco.Unit()).Dot(vecTrue.Unit())")
              )
        xTitle = "cos #alpha(#vec{p}_{#nu#bar{#nu}}^{true}, #vec{a}_{thrust})"
    elif varTrue == "p_Lb_true" and varReco == "pPiCandidates_p":
        df = (dframe.Define("vecTrue", "TVector3(px_Lb_true[0], py_Lb_true[0], pz_Lb_true[0])")
              .Define("vecReco", "TVector3(pPiCandidates_px[0], pPiCandidates_py[0], pPiCandidates_pz[0])")
              .Define("cosAlpha", "(vecReco.Unit()).Dot(vecTrue.Unit())"))
        xTitle = "cos #alpha(#vec{p}_{#Lambda_{b}^{0}}^{true}, #vec{p}_{#Lambda}^{reco})"
    else:
        print("!!! Not recognising the varTrue and varReco inputs !!!")
        return None


    c = TCanvas('c', 'c', 800, 600)
    histo = df.Histo1D(("cosAlpha", "cosAlpha", 100, 0.7, 1), "cosAlpha")
    maxi = histo.GetMaximum()

    histo.SetTitle("")
    histo.GetXaxis().SetTitle( xTitle )
    binsize = (1-0.7)/100
    histo.GetYaxis().SetTitle("Candidates/("+str(round(binsize, 4))+")")
    
    histo.Draw("P E1")
    c.SaveAs(f"{myfolder}Comparison_angle_{varTrue}_vs_{varReco}.pdf")

    c.Close()
    return 


def get_true_vars(dframe):
    # Loop over entries..
    # Neutrinos are D2 & D3. 
    
    #df_filtered = df.Filter("std::abs(MC_PDF) == 5122")
   
    df = dframe.AsNumpy(["MC_PDG","MC_n","MC_D1","MC_D2","MC_D3","MC_D4",
                         "MC_px","MC_py","MC_pz","MC_p","MC_e",
                         "qsq", "qsq_paper","qsq_alt", "qsq_paper_alt",
                         "qsq_HemDiff", "qsq_paper_HemDiff",
                         "E_Lb", "E_Lb_alt", "E_Lb_HemDiff",
                         "p_Lb", "p_Lb_alt", "p_Lb_HemDiff",
                         "E_L_Lbrest", "E_L_Lbrest_alt", "E_L_Lbrest_HemDiff",
                         "cosTL", "cosTL_alt", "cosTL_HemDiff",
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

### Main part ###

if __name__ == '__main__':
    gStyle.SetOptStat("")
    gROOT.SetBatch(True)
    gROOT.LoadMacro("./lhcbstyle.C")

    fname = my_args()

    df = RDataFrame("events", fname)
    
    ## Add cosTL_true + E_L_Lb calculation
    dframe = df#get_true_vars(df)
    

    print("\n >> Plotting hemisphere variables")
    ## Do we understand our hemispheres? 

    myfolder = "myPlots/"
    if not os.path.isdir(myfolder):
        os.mkdir(myfolder)
    
    print("\n > Pulls first")
    draw_pulls(dframe, myfolder,"px_Lb_true", "EVT_Thrust_X", unc="EVT_Thrust_XErr",
               norm="p_Lb_true",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"py_Lb_true", "EVT_Thrust_Y", unc="EVT_Thrust_YErr",
               norm="p_Lb_true",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"pz_Lb_true", "EVT_Thrust_Z", unc="EVT_Thrust_ZErr",
               norm="p_Lb_true",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")

    draw_pulls(dframe, myfolder,"px_nunu_true", "EVT_Thrust_X", unc="EVT_Thrust_XErr",
               norm="sqrt(px_nunu_true*px_nunu_true + py_nunu_true*py_nunu_true + pz_nunu_true*pz_nunu_true)",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"py_nunu_true", "EVT_Thrust_Y", unc="EVT_Thrust_YErr",
               norm="sqrt(px_nunu_true*px_nunu_true + py_nunu_true*py_nunu_true + pz_nunu_true*pz_nunu_true)",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"pz_nunu_true", "EVT_Thrust_Z", unc="EVT_Thrust_ZErr",
               norm="sqrt(px_nunu_true*px_nunu_true + py_nunu_true*py_nunu_true + pz_nunu_true*pz_nunu_true)",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    
    print("\n > Difference second")
    draw_pulls(dframe, myfolder,"px_Lb_true", "EVT_Thrust_X", 
               norm="p_Lb_true",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"py_Lb_true", "EVT_Thrust_Y", 
               norm="p_Lb_true",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"pz_Lb_true", "EVT_Thrust_Z", 
               norm="p_Lb_true",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")

    draw_pulls(dframe, myfolder,"px_nunu_true", "EVT_Thrust_X", 
               norm="sqrt(px_nunu_true*px_nunu_true + py_nunu_true*py_nunu_true + pz_nunu_true*pz_nunu_true)",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"py_nunu_true", "EVT_Thrust_Y", 
               norm="sqrt(px_nunu_true*px_nunu_true + py_nunu_true*py_nunu_true + pz_nunu_true*pz_nunu_true)",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    draw_pulls(dframe, myfolder,"pz_nunu_true", "EVT_Thrust_Z", 
               norm="sqrt(px_nunu_true*px_nunu_true + py_nunu_true*py_nunu_true + pz_nunu_true*pz_nunu_true)",
               norm2="sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z+EVT_Thrust_Z)")
    

    print("\n >> Compare momenta of true Lb momenta and reconstructed L momenta")
    draw_pulls(dframe, myfolder,"px_Lb_true", "pPiCandidates_px[0]", norm="p_Lb_true", norm2="pPiCandidates_p[0]",
               add="compareMomenta")
    draw_pulls(dframe, myfolder,"py_Lb_true", "pPiCandidates_py[0]", norm="p_Lb_true", norm2="pPiCandidates_p[0]",
               add="compareMomenta")
    draw_pulls(dframe, myfolder,"pz_Lb_true", "pPiCandidates_pz[0]", norm="p_Lb_true", norm2="pPiCandidates_p[0]",
               add="compareMomenta")

    print("\n >> Calcualte the angle between the two vectors")
    get_angle(dframe, myfolder,"p_Lb_true", "EVT_Thrust")
    get_angle(dframe, myfolder,"p_nunu_true", "EVT_Thrust")
    get_angle(dframe, myfolder,"p_Lb_true", "pPiCandidates_p")
    
    # Which hemisphere is our signal hemisphere ? angle is "(EVT_Thrust_X*pPiCandidates_px + EVT_Thrust_Y*pPiCandidates_py + EVT_Thrust_Z*pPiCandidates_pz)/(sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z*EVT_Thrust_Z)*pPiCandidates_p)>>h(100, -2, 2)"
    # Same as thrust angle? : events->Draw("(EVT_Thrust_X*pPiCandidates_px + EVT_Thrust_Y*pPiCandidates_py + EVT_Thrust_Z*pPiCandidates_pz)/(sqrt(EVT_Thrust_X*EVT_Thrust_X + EVT_Thrust_Y*EVT_Thrust_Y + EVT_Thrust_Z*EVT_Thrust_Z)*pPiCandidates_p - cos(pPiCandidates_anglethrust))>>h(100, -2, 2)")

    
    # Check cut "has_anglethrust_emin>0" saved in "CUT_hasCandEmin"

    ## Do we understand our inputs?
    # "Vertex_d2PV" : distance of to PV and significance "Vertex_d2PV/Vertex_d2PVErr"
    
    # E_L = E_L_constr : calculation with pPiCandidates_p and pPiCandidates_mass / 1.115683 GeV ?

    print("\n >> Draw comparisons")
    draw_pulls(dframe, myfolder,"E_L", "E_L_constr")
    ## These are exactly the same... 
    #draw_pulls(dframe, myfolder,"EVT_NpPi", "E_L_size")
    
    ## Do these shapes make sense?
    draw_vars(dframe, myfolder,"E_Lb", "E_Lb_alt", "E_Lb_HemDiff", "E_Lb_true",
              "E_Lb_RecoilDiff", "E_Lb_SignalSide")
    draw_vars(dframe, myfolder,"p_Lb", "p_Lb_alt", "p_Lb_HemDiff",
              "p_Lb_true", "p_Lb_RecoilDiff", "p_Lb_SignalSide")

    draw_vars(dframe, myfolder,"E_Lb_Lbrest", "E_Lb_Lbrest_alt", "E_Lb_Lbrest_HemDiff",
              "E_Lb_Lbrest_true", "E_Lb_Lbrest_RecoilDiff", "E_Lb_Lbrest_SignalSide")
    draw_vars(dframe, myfolder,"p_Lb_Lbrest", "p_Lb_Lbrest_alt", "p_Lb_Lbrest_HemDiff",
              "p_Lb_Lbrest_true", "p_Lb_Lbrest_RecoilDiff", "p_Lb_Lbrest_SignalSide")
    
    ## Truth matching:
    # Check MC_Vertex_PDG(mother/gmother)
    
    ## Vars in Lb rest-frame
    draw_vars(dframe, myfolder,"E_L_Lbrest", "E_L_Lbrest_alt", "E_L_Lbrest_HemDiff",
              "E_L_Lbrest_true", "E_L_Lbrest_RecoilDiff", "E_L_Lbrest_SignalSide")
    draw_vars(dframe, myfolder,"cosTL", "cosTL_alt", "cosTL_HemDiff",
              "cosTL_true", "cosTL_RecoilDiff", "cosTL_SignalSide")

    ## q2
    draw_vars(dframe, myfolder,"qsq", "qsq_alt", "qsq_HemDiff",
              "qsq_true", "qsq_RecoilDiff", "qsq_SignalSide")
    draw_vars(dframe, myfolder,"qsq_paper", "qsq_paper_alt", "qsq_paper_HemDiff",
              "qsq_paper_true", "qsq_paper_RecoilDiff", "qsq_paper_SignalSide")

    print("\n >> Draw reduced comaprisons")
    
    draw_vars(dframe, myfolder,"E_Lb_HemDiff", "E_Lb_RecoilDiff", "E_Lb_SignalSide", "E_Lb_true")
    draw_vars(dframe, myfolder,"p_Lb_HemDiff", "p_Lb_RecoilDiff", "p_Lb_SignalSide", "p_Lb_true")

    draw_vars(dframe, myfolder,"qsq_HemDiff", "qsq_RecoilDiff", "qsq_SignalSide", "qsq_true")
    draw_vars(dframe, myfolder,"qsq_HemDiff", "qsq_paper_RecoilDiff", "qsq_paper_SignalSide", "qsq_true")
    
    
    ## Calculate resolution of q2, cosTL and E_L_Lbrest, E_L_Lbrest_alt, E_L_Lbrest_HemDiff
    # need to calculate true cosTL and true E_L_Lbrest
    
    print("\n-- input --")
    df.Display(["E_Lb_HemDiff", "E_Lb_RecoilDiff", "E_Lb_SignalSide", "E_Lb_true"], 5).Print()
    #df.Display(["E_Lb", "E_Lb_alt", "E_Lb_HemDiff", "E_Lb_true"], 5).Print()
    #df.Display(["E_Lb", "E_Lb_alt", "E_Lb_HemDiff", "MC_e[B_indx]"], 5).Print()
    
    #df.Display(["EVT_ThrustEmax_E", "EVT_ThrustEmin_E", "E_L", "E_L_constr"], 5).Print()
    #print("-- qsq --")
    #df.Display(["qsq","qsq_paper","qsq_alt","qsq_paper_alt","qsq_HemDiff","qsq_paper_HemDiff","qsq_true"], 5).Print()
    df.Display(["qsq_HemDiff","qsq_paper_HemDiff","qsq_RecoilDiff", "qsq_paper_RecoilDiff", "qsq_SignalSide", "qsq_paper_SignalSide", "qsq_true"], 5).Print()

    ## needed for dframe
    #print("qsq (Emin) - qsq paper (Emin) - qsq (Emax) - qsq paper (Emax) - qsq (Delta E) - qsq paper (Delta E) - qsq true")
    #for i in range(15):
    #    print(
    #        dfnew["qsq"][i], " - ", 
    #        dfnew["qsq_paper"][i], " - ",
    #        dfnew["qsq_alt"][i], " - ",
    #        dfnew["qsq_paper_alt"][i], " - ",
    #        dfnew["qsq_HemDiff"][i], " - ",
    #        dfnew["qsq_paper_HemDiff"][i], " - ",
    #        dfnew["qsq_true"][i]
    #    )
    

# EOF


