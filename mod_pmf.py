# Author: Nina Gilshteyn, M.S.
# Affiliation: Deeds Lab, UCLA — Department of Integrative Biology & Physiology
# Status: Manuscript in preparation — "The Biology is in The Tails: Skewness and Upregulation in scRNA-seq Data"
#         Based on: Gilshteyn, N. (2024). The Biology is in The Tails: Skewness and Upregulation in scRNA-seq.
#         UCLA. ProQuest ID: Gilshteyn_ucla_0031N_23577. Merritt ID: ark:/13030/m5b96p3g.
#         Retrieved from https://escholarship.org/uc/item/8p46s4ck
# Profile: ninagilshteyn.github.io · github.com/NinaGilshteyn

import numpy as np
import pandas as pd
from scipy.stats import nbinom
from scipy.stats import poisson
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, LogFormatterMathtext
import seaborn as sns


def parametric(data, dfname, MEAN, MEDIAN, WEIGHT,
 width_in_adobe, height_in_adobe,
axis_thickness,
manual_xtick_switch,
manual_xticks,
input_ymax,
ymax,
manual_yticks,
tick_tickness,
tick_length):
    print(data)
    # Mean and std from dataset
    mu = np.mean(data)
    sigma = np.std(data)

    # Variance
    var = sigma**2

    # Compute negative binomial parameters
    r = mu**2 / (var - mu)

    # scipy parameterization:
    # p = r / (r + mu)

    p = r / (r + mu)


    N = len(data)



    #### now we are making the overlay
     

    print('Generating Overlay Histograms')


    # -----------------------------
    # Continuous-width histogram bins
    # -----------------------------
    num_bins = int(np.sqrt(len(data)))
    num_edges = num_bins + 1

    #bins = np.linspace(start, stop, NUMBER_OF_BIN_EDGES) 

    bin_edges = np.linspace(0, max(data), num_edges)   # bins = np.linspace(start, stop, NUMBER_OF_BIN_EDGES)
    print('output of -np.linspace-:', bin_edges)

    # -----------------------------
    # ##############  CONVERT PMF TO EXPECTED COUNTS PER HISTOGRAM BIN
    # to Convert PMF to expected counts PER HISTOGRAM BIN we 
    # are basically taking the probabilty at each integer and
    # summing them together within a bin. Then we generated
    # the expected counts within in each bin by saying what 
    # percent of the observed data will be in each bin where the percent is 
    # determined by frequentist probability. If there is a 30% chance 
    # of landing in the bin then 30% of the data will land in the bin. 
    # this is like flipping a coin. If 50% heads and you flip 40 times then
    # 20 of the times will be heads (but you have to actually have a large enough sample)
    # -----------------------------

    x_vals = np.arange(0, int(np.max(data)) + 1)
    print('x vals:', x_vals)

    pmf_vals = nbinom.pmf(x_vals, r, p)
    print('pmf_vals:', pmf_vals)

    bin_probs, _ = np.histogram(
        x_vals,
        bins=bin_edges,
        weights=pmf_vals
    )



    print('completed bin_probs list:', bin_probs)
    expected_counts = bin_probs * len(data)

    print('expected counts:', expected_counts)


    # Bin centers and widths for plotting
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    bin_widths = np.diff(bin_edges)

    print('bin_centers:', bin_centers)
    print('bin_widths:', bin_widths)

    # -----------------------------
    # Plot histogram + PMF-binned overlay
    # -----------------------------
    fig, ax = plt.subplots(figsize=(6, 5))

    sns.histplot(
        data,
        bins=num_bins,
        stat="count",
        color="#882255",
        edgecolor="#882255",
        linewidth=0,
        alpha=0.6,
        ax=ax
    )

    ax.bar(
        bin_centers,
        expected_counts,
        width=bin_widths,
        color="#bfbfff",
        edgecolor="#bfbfff",
        linewidth=0,
        alpha=0.6,
   )

    # -----------------------------
    # Log y-axis
    # -----------------------------
    ax.set_yscale("log")
    ax.set_ylim(1, 10000)

    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1))
    ax.yaxis.set_major_formatter(LogFormatterMathtext())

    ax.tick_params(direction="in", which="both")


    ############################################## AXES ################################################
    ax.spines['bottom'].set_linewidth(axis_thickness)
    ax.spines['left'].set_linewidth(axis_thickness)
    ax.spines['top'].set_visible(True)
    ax.spines['right'].set_visible(True)
    ax.spines['top'].set_linewidth(axis_thickness)
    ax.spines['right'].set_linewidth(axis_thickness)

    #################################################### X TICK MARKS #################################### 
    if manual_xtick_switch <0:
        print('auto generating x ticks')
    else:
        ax.set_xticks(manual_xticks)

    ################################################## Y TICK MARKS########################################


    if input_ymax > 0:
        # Set dynamic top limit with padding
        top = ymax * 1.2
        ax.set_ylim(0.4, top)
        # Automatically set ticks on log scale, base 10
        number_of_ticks = (np.log(ymax))+1   # 10 ^ number_of_ticks = ymax
        log_locator = LogLocator(base=10.0, subs=[1.0], numticks=number_of_ticks)
        ax.yaxis.set_major_locator(log_locator)

    elif input_ymax <0:
        print('y limit not provided by user. Auto-generating y-limit.') 
    elif input_ymax == 0:
        ax.set_yticks(manual_yticks)

    ################################################ Final touches on TICK MARKS and AXIS

    ax.set_xlabel('')
    ax.set_ylabel('') #remove labels to make adobe easier 
    ################################################ Fitting to adobe ###################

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
    ax.tick_params(direction="in", width = tick_tickness, length = tick_length, which='both', labelsize=8)
    plt.savefig(f"{dfname}_mean{MEAN}_med{MEDIAN}_W{WEIGHT}_negativebinomial_overlay.png", dpi=300)
    plt.savefig(f"{dfname}_mean{MEAN}_med{MEDIAN}_W{WEIGHT}_negativebinomial_overlay.eps", dpi=300)


######################################################
######################################################
######################################################

    pmf_vals = poisson.pmf(x_vals, mu)
    print('pmf_vals:', pmf_vals)

    bin_probs, _ = np.histogram(
        x_vals,
        bins=bin_edges,
        weights=pmf_vals
    )

    print('completed bin_probs list:', bin_probs)
    expected_counts = bin_probs * len(data)

    print('expected counts:', expected_counts)


    # Bin centers and widths for plotting
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    bin_widths = np.diff(bin_edges)

    print('bin_centers:', bin_centers)
    print('bin_widths:', bin_widths)

    # -----------------------------
    # Plot histogram + PMF-binned overlay
    # -----------------------------
    fig, ax = plt.subplots(figsize=(6, 5))

    sns.histplot(
        data,
        bins=num_bins,
        stat="count",
        color="#882255",
        edgecolor="#882255",
        linewidth=1,
        alpha=0.6,
        ax=ax
    )

    ax.bar(
        bin_centers,
        expected_counts,
        width=bin_widths,
        color="#bfbfff",
        edgecolor="#bfbfff",
        linewidth=1,
        alpha=0.6,
   )

    # -----------------------------
    # Log y-axis
    # -----------------------------
    ax.set_yscale("log")
    ax.set_ylim(1, 10000)

    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1))
    ax.yaxis.set_major_formatter(LogFormatterMathtext())

    ax.tick_params(direction="in", which="both")

    ############################################## AXES ################################################
    ax.spines['bottom'].set_linewidth(axis_thickness)
    ax.spines['left'].set_linewidth(axis_thickness)
    ax.spines['top'].set_visible(True)
    ax.spines['right'].set_visible(True)
    ax.spines['top'].set_linewidth(axis_thickness)
    ax.spines['right'].set_linewidth(axis_thickness)

    #################################################### X TICK MARKS #################################### 
    if manual_xtick_switch <0:
        print('auto generating x ticks')
    else:
        ax.set_xticks(manual_xticks)

    ################################################## Y TICK MARKS########################################


    if input_ymax > 0:
        # Set dynamic top limit with padding
        top = ymax * 1.2
        ax.set_ylim(0.4, top)
        # Automatically set ticks on log scale, base 10
        number_of_ticks = (np.log(ymax))+1   # 10 ^ number_of_ticks = ymax
        log_locator = LogLocator(base=10.0, subs=[1.0], numticks=number_of_ticks)
        ax.yaxis.set_major_locator(log_locator)

    elif input_ymax <0:
        print('y limit not provided by user. Auto-generating y-limit.') 
    elif input_ymax == 0:
        ax.set_yticks(manual_yticks)

    ################################################ Final touches on TICK MARKS and AXIS

    ax.set_xlabel('')
    ax.set_ylabel('') #remove labels to make adobe easier 
    ################################################ Fitting to adobe ###################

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
    ax.tick_params(direction="in", width = tick_tickness, length = tick_length, which='both', labelsize=8)

    plt.savefig(f"{dfname}_mean{MEAN}_med{MEDIAN}_W{WEIGHT}_possion_overlay.png", dpi=300)
    plt.savefig(f"{dfname}_mean{MEAN}_med{MEDIAN}_W{WEIGHT}_possion_overlay.eps", dpi=300)


######################################################
######################################################
######################################################


# -----------------------------
# Zero-inflated negative binomial PMF
# -----------------------------

    observed_zero_fraction = np.mean(data == 0)
    nb_zero_probability = nbinom.pmf(0, r, p)
    pi = observed_zero_fraction - nb_zero_probability  # extra zero probability

    print("observed_zero_fraction:", observed_zero_fraction)
    print("nb_zero_probability:", nb_zero_probability)
    print("pi (estimated extra zero probability):", pi)


    x_vals = np.arange(0, int(np.max(data)) + 1)

    nb_pmf_vals = nbinom.pmf(x_vals, r, p)

    zinb_pmf_vals = (1 - pi) * nb_pmf_vals

    # add extra zero inflation only at x = 0
    zinb_pmf_vals[x_vals == 0] += pi

    print("zinb pmf sum:", zinb_pmf_vals.sum())

    bin_probs, _ = np.histogram(
        x_vals,
        bins=bin_edges,
        weights=zinb_pmf_vals
    )

    print('completed bin_probs list:', bin_probs)
    expected_counts = bin_probs * len(data)

    print('expected counts:', expected_counts)


    # Bin centers and widths for plotting
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    bin_widths = np.diff(bin_edges)

    print('bin_centers:', bin_centers)
    print('bin_widths:', bin_widths)

    # -----------------------------
    # Plot histogram + PMF-binned overlay
    # -----------------------------
    fig, ax = plt.subplots(figsize=(6, 5))

    sns.histplot(
        data,
        bins=num_bins,
        stat="count",
        color="#882255",
        edgecolor="#882255",
        linewidth=0,
        ax=ax
    )

    ax.bar(
        bin_centers,
        expected_counts,
        width=bin_widths,
        color="#bfbfff",
        edgecolor="#bfbfff",
        linewidth=0,
        alpha=0.4,
   )

    # -----------------------------
    # Log y-axis
    # -----------------------------
    ax.set_yscale("log")
    ax.set_ylim(1, 10000)

    ax.yaxis.set_major_locator(LogLocator(base=10))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1))
    ax.yaxis.set_major_formatter(LogFormatterMathtext())

    ax.tick_params(direction="in", which="both")

    ################################################ Fitting to adobe ###################

    ############################################## AXES ################################################
    ax.spines['bottom'].set_linewidth(axis_thickness)
    ax.spines['left'].set_linewidth(axis_thickness)
    ax.spines['top'].set_visible(True)
    ax.spines['right'].set_visible(True)
    ax.spines['top'].set_linewidth(axis_thickness)
    ax.spines['right'].set_linewidth(axis_thickness)

    #################################################### X TICK MARKS #################################### 
    if manual_xtick_switch <0:
        print('auto generating x ticks')
    else:
        ax.set_xticks(manual_xticks)

    ################################################## Y TICK MARKS########################################


    if input_ymax > 0:
        # Set dynamic top limit with padding
        top = ymax * 1.2
        ax.set_ylim(0.4, top)
        # Automatically set ticks on log scale, base 10
        number_of_ticks = (np.log(ymax))+1   # 10 ^ number_of_ticks = ymax
        log_locator = LogLocator(base=10.0, subs=[1.0], numticks=number_of_ticks)
        ax.yaxis.set_major_locator(log_locator)

    elif input_ymax <0:
        print('y limit not provided by user. Auto-generating y-limit.') 
    elif input_ymax == 0:
        ax.set_yticks(manual_yticks)

    ################################################ Final touches on TICK MARKS and AXIS

    ax.set_xlabel('')
    ax.set_ylabel('') #remove labels to make adobe easier 
    ################################################ Fitting to adobe ###################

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
    ax.tick_params(direction="in", width = tick_tickness, length = tick_length, which='both', labelsize=8)

    plt.savefig(f"{dfname}_mean{MEAN}_med{MEDIAN}_W{WEIGHT}_ZINB_overlay.png", dpi=300)
   
    plt.savefig(f"{dfname}_mean{MEAN}_med{MEDIAN}_W{WEIGHT}_ZINB_overlay.eps", dpi=300)















################################################################
#########################################################
###########################################################

    #### tests:


    # Store print statement info in a dictionary
    results_dict = {
        'question': [
            'r > 0, r',
            '0 < p <= 1',
            'var',
            'mean',
            'observed_zero_fraction',
            'nb_zero_probability',
            'pi'
        ],

        'answer': [
            r,
            p,
            var,
            mu,
            observed_zero_fraction,
            nb_zero_probability,
            pi
        ]
    }
    # Convert to dataframe
    results_df = pd.DataFrame(results_dict)

    # Save to csv
    results_df.to_csv(f'parameters_{dfname}.csv', index=False)







###########################################################
############################################################
###############################################################
    # Generate samples
    x = np.arange(np.min(data), np.max(data)+1)
    nb_pmf  = nbinom.pmf(x, r, p)
    pois_pmf = poisson.pmf(x, mu)
   
    plt.figure(figsize=(8,5))

    print('Generating_Probability Mass Functions Complete')

    plt.bar(x, pois_pmf, label='Poisson')
    plt.savefig(f'pos_pmf_{dfname}.png')
    plt.savefig(f'pos_pmf_{dfname}.eps')
    plt.close()

    plt.bar(x, nb_pmf, label='Negative Binomial')
    plt.savefig(f'nb_pmf_{dfname}.png')
    plt.savefig(f'nb_pmf_{dfname}.eps')
    plt.close()


    return x, nb_pmf, pois_pmf
