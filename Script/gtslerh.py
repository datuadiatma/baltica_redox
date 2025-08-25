import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

import matplotlib.image as mpimg
from matplotlib.patches import Rectangle, Polygon

bios = pd.read_csv('../Data/Lerhamn_Biostratigraphy.csv')

lithos = pd.DataFrame({
    'epoch' : ['Tøyen'],
    'lower_boundary' : [85],
    'upper_boundary' : [7]})

ordo = pd.DataFrame({
    'epoch' : ['Trema.','Floian', '', 'Darr.'],
    'lower_boundary' : [85, 63.64, 30.70, 29.40],
    'upper_boundary' : [63.64, 30.70, 29.40, 5],
    'color' : ['#33A97E','#41B087', '#66C092', '#74C69C']
})

def gts_lerh(axa):
    # Plot Stages
    trans = axa.get_yaxis_transform()
    ordo['h'] = ordo['lower_boundary'] - ordo['upper_boundary']
    bios['h'] = bios['lower_boundary'] - bios['upper_boundary']
    rot = [90, 90, 90, 90]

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
            fc = "grey"
        else:
            txt = str(bios['epoch'][ind])
            fc = "white"
        
        axa.add_patch(Rectangle(xy=[0.2, bios['upper_boundary'][ind]],
                                width=0.5,
                                height=bios['h'][ind],
                                transform=trans, ec='black',
                                fc=fc))
        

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

    # Read the image
    img = mpimg.imread('../Figure/LR_profile_new.png')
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
    axa.text(-0.075, 1, "(m)", transform=axa.transAxes, 
         horizontalalignment='center', fontsize=12)