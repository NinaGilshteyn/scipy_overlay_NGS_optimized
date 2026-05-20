# Author: Nina Gilshteyn, M.S.
# Affiliation: Deeds Lab, UCLA — Department of Integrative Biology & Physiology
# Status: Manuscript in preparation — "The Biology is in The Tails: Skewness and Upregulation in scRNA-seq Data"
#         Based on: Gilshteyn, N. (2024). The Biology is in The Tails: Skewness and Upregulation in scRNA-seq.
#         UCLA. ProQuest ID: Gilshteyn_ucla_0031N_23577. Merritt ID: ark:/13030/m5b96p3g.
#         Retrieved from https://escholarship.org/uc/item/8p46s4ck
# Profile: ninagilshteyn.github.io · github.com/NinaGilshteyn

import matplotlib.pyplot as plt


def fit_to_adobe(width_in_adobe, height_in_adobe,fig, ax,outputname, BAR, ymax_bar, yticks_bar):
    AX_W_PT = width_in_adobe
    AX_H_PT = height_in_adobe
    # Padding for Margins around the axes (in points) to make room for labels/ticks/title
    # TUNE THESE to taste
    LEFT_PT   = 85    # room for y label + log tick labels
    RIGHT_PT  = 15
    BOTTOM_PT = 55    # room for x label + ticks
    TOP_PT    = 20    # room for title (set to 0 if no title)

    print('DEFAULT PT_PER_IN = 72')
    PT_PER_IN = 72
    FIG_W_IN = (LEFT_PT + AX_W_PT + RIGHT_PT) / PT_PER_IN
    FIG_H_IN = (BOTTOM_PT + AX_H_PT + TOP_PT) / PT_PER_IN
    fig.set_size_inches(FIG_W_IN, FIG_H_IN)
    left   = LEFT_PT / (FIG_W_IN * PT_PER_IN)
    bottom = BOTTOM_PT / (FIG_H_IN * PT_PER_IN)
    width  = AX_W_PT / (FIG_W_IN * PT_PER_IN)
    height = AX_H_PT / (FIG_H_IN * PT_PER_IN)
    ax.set_position([left, bottom, width, height])

    if BAR == 1:
        tick_len = max(3, int(height_in_adobe * 0.12))  # e.g. 10pt axis -> ~3�4
        ax.tick_params(length=tick_len)
        ax.set_ylim(0, ymax_bar)
        ax.set_yticks(yticks_bar)
    else:
        print('writing to disk')
# Export
    OUT = outputname
    fig.savefig(f"{OUT}.eps")                 # Illustrator-friendly vector
    fig.savefig(f"{OUT}.png", dpi=600)        # raster check

    plt.close(fig)
