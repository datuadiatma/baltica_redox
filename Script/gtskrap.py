"""
gtskrap
~~~~~~~

This module provides a wrapper to plot geologic timescales and formational
boundary in matplotlib

author: Datu Adiatma
email: me[at]adtma[dot]pw / yadiatma[at]fsu[dot]edu

"""
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

import matplotlib.image as mpimg
from matplotlib.patches import Rectangle, Polygon

# Global Stage, Lithostrat, and Profile PNG

ordo = pd.DataFrame({
    'epoch' : ['Floian', 'Dap.', 'Darr.'],
    'lower_boundary' : [112.8, 72.5, 60.7],
    
    'upper_boundary' : [72.5, 60.7, 12],
    'color' : ['#41B087', '#66C092', '#74C69C']
})

bios = pd.DataFrame({
    'epoch' : ['T. phyllograptoides', 'C. balticus', 'P. densus', 'P. elongatus', 'I. mobergi', 'A. dumosus', 'A. zhejiangensis', 'L. sinicus', 'E. cumbrensis', '', 'H. lentus', 'N. fasciculatus'],
    'lower_boundary' : [112.8, 88.15, 80.87, 75.3, 67.78, 63.12, 60.7, 54.2, 46.42, 38.3, 28.68, 18.85],
    'upper_boundary' : [88.15, 80.87, 75.3, 67.78, 63.12, 60.7, 54.2, 46.42, 38.3, 28.68, 18.85, 12]
})

lithos = pd.DataFrame({
    'epoch' : ['Tøyen', 'K.', 'Alm.'],
    'lower_boundary' : [112.8, 38.3, 28.68],
    'upper_boundary' : [38.3, 28.68, 12]
})

bios = pd.read_csv('../Data/Krapperup_Biostratigraphy.csv')

def get_vertices(df, zone, x = 0.2, w= 0.5):
    lb = df[df.epoch == zone]['lower_boundary'].values[0]
    ub = df[df.epoch == zone]['upper_boundary'].values[0]

    h = np.abs(lb-ub)
    uub = ub - (0.25*h)
    llb = lb + (0.25*h)


    x0 = x
    x01 = x + 0.1*w
    x02 = x + 0.2*w
    x08 = x + 0.8*w
    x09 = x + 0.9*w
    x10 = x + w

    vert = [(x0, lb), (x0, ub),
            (x01, ub), (x02, uub),
            (x08, uub), (x09, ub),
            (x10, ub), (x10, lb),
            (x09, lb), (x08, llb),
            (x02, llb), (x01, lb) 
            ]
    return vert

vert_dum = get_vertices(bios, 'A. dumosus')

    # Plot Stages
def gts_krap(axa):
    trans = axa.get_yaxis_transform()
    ordo['h'] = ordo['lower_boundary'] - ordo['upper_boundary']
    bios['h'] = bios['lower_boundary'] - bios['upper_boundary']
    rot = [90, 0, 90]

    lithos['h'] = lithos['lower_boundary'] - lithos['upper_boundary']
    for ind in ordo.index:
        axa.add_patch(Rectangle(xy=[0, ordo['upper_boundary'][ind]],
                                width=0.2,
                                height=ordo['h'][ind],
                                transform=trans, ec='black',
                                fc=ordo['color'][ind]))
        
        axa.text(0.1, ordo['lower_boundary'][ind]-0.5*ordo['h'][ind], 
                    str(ordo['epoch'][ind]), rotation=rot[ind],
                    horizontalalignment='center', verticalalignment='center',
                    transform = trans, fontsize=12)

    for ind in bios.index:

        if str(bios['epoch'][ind]) == "blank":
            txt = ""
        else:
            txt = str(bios['epoch'][ind])

        axa.add_patch(Rectangle(xy=[0.2, bios['upper_boundary'][ind]],
                                width=0.5,
                                height=bios['h'][ind],
                                transform=trans, ec='black',
                                fc=bios['fc'][ind]))
        
        axa.text(0.45, bios['lower_boundary'][ind]-0.5*bios['h'][ind], 
                    txt, rotation=0,
                    horizontalalignment='center', verticalalignment='center',
                    transform = trans, fontsize=7, style='italic')



    for ind in lithos.index:
        axa.add_patch(Rectangle(xy=[0.7, lithos['upper_boundary'][ind]],
                                width=0.1,
                                height=lithos['h'][ind],
                                transform=trans, ec='black',
                                fc="white"))
        
        axa.text(0.75, lithos['lower_boundary'][ind]-0.5*lithos['h'][ind], 
                    str(lithos['epoch'][ind]), rotation=rot[ind],
                    horizontalalignment='center', verticalalignment='center',
                    transform = trans, fontsize=12)
    
    # give more space to A. dumosus
    axa.add_patch(Polygon(vert_dum, ec='k', fc='white', aa=True,transform=trans))
    axa.text(-0.075, 0.99, "(m)", transform=axa.transAxes, 
         horizontalalignment='center', fontsize=12)

    # Read the image
    img = mpimg.imread('../Figure/Krapperup.png')
    axa.spines['right'].set_visible(False)
    # Use axis coordinates (0 to 1 range) with transform
    axa.imshow(img, extent=[0.8, 1, 0, 1], aspect='auto', 
            transform=axa.transAxes)

    axa.text(0.1, 1.02, "Global\nStage", transform=axa.transAxes, 
            horizontalalignment='center', fontsize=10)

    axa.text(0.45, 1.02, "Graptolite\nBiozone", transform=axa.transAxes, 
            horizontalalignment='center', fontsize=10)

    axa.text(0.85, 1.02, "Formation", transform=axa.transAxes, 
            horizontalalignment='center', fontsize=10)