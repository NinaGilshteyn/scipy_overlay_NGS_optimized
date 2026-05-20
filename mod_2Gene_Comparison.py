# Author: Nina Gilshteyn, M.S.
# Affiliation: Deeds Lab, UCLA — Department of Integrative Biology & Physiology
# Status: Manuscript in preparation — "The Biology is in The Tails: Skewness and Upregulation in scRNA-seq Data"
#         Based on: Gilshteyn, N. (2024). The Biology is in The Tails: Skewness and Upregulation in scRNA-seq.
#         UCLA. ProQuest ID: Gilshteyn_ucla_0031N_23577. Merritt ID: ark:/13030/m5b96p3g.
#         Retrieved from https://escholarship.org/uc/item/8p46s4ck
# Profile: ninagilshteyn.github.io · github.com/NinaGilshteyn

import pandas as pd
import numpy as np 
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import LogLocator
import matplotlib.ticker as ticker
import argparse 



from FINAL_mod_adobe_axis_size import fit_to_adobe
def bootstrap(a,b,number_simulations,dfname,manual_xtick_switch,):
    numsim = number_simulations
    sim_dMeans = np.zeros(numsim)
    sim_dMedians = np.zeros(numsim)
    sim_metaweights = np.zeros(numsim)
    for i in range(numsim):
    #simulate sampling variation under assumptions
        sim1 = np.random.choice(a,len(a))
        sim2 = np.random.choice(b,len(b))
    #calculate stats on simulated data
        sim_dMean = np.mean(sim1) - np.mean(sim2)   
        sim_dMedian = np.median(sim1) - np.median(sim2)
        sim_metaweight = np.abs(sim_dMean) - np.abs(sim_dMedian)
    ### store stats 
        sim_dMeans[i] = sim_dMean
        sim_dMedians[i] = sim_dMedian
        sim_metaweights[i] = sim_metaweight
    
    #### dMean bounds 
    obs1 = np.mean(a) - np.mean(b)
    sim_dMeans = np.sort(sim_dMeans)
    CIL1 = (2*obs1) - sim_dMeans[9949]
    CIU1 = (2*obs1) - sim_dMeans[49]
    
    #### dMedian bounds 
    obs2 = np.median(a) - np.median(b)
    sim_dMedians = np.sort(sim_dMedians)
    CIL2 = (2*obs2) - sim_dMedians[9949]
    CIU2 = (2*obs2) - sim_dMedians[49]

    #### metaweight bounds

    obs3 = np.abs(obs1)-np.abs(obs2)
    sim_metaweights = np.sort(sim_metaweights)
    CIL3 = (2*obs3) - sim_metaweights[9949]
    CIU3 = (2*obs3) - sim_metaweights[49]


   
    summary_dict = {
        'obs_dMean': obs1,
        'CIL_dMean': CIL1,
        'CIU_dMean': CIU1,

        'obs_dMedian': obs2,
        'CIL_dMedian': CIL2,
        'CIU_dMedian': CIU2,

        'obs_metaweight': obs3,
        'CIL_metaweight': CIL3,
        'CIU_metaweight': CIU3,
    }

    summary_df = (
        pd.DataFrame.from_dict(summary_dict, orient='index', columns=['value'])
          .reset_index()
          .rename(columns={'index': 'variable'})
    )

    summary_df.to_csv(f'FNA_confidence_intervals_99percent_{dfname}.csv', index=False)



    stats = [
        ('sim_dMeans', sim_dMeans, obs1,CIL1,CIU1),
        ('sim_dMedians', sim_dMedians, obs2,CIL2,CIU2),
        ('sim_metaweights', sim_metaweights, obs3,CIL3,CIU3),
    ]

    for name, x, obs, CIL,CIU in stats:
        binz = int(np.sqrt(len(x)))

        g = sns.displot(x, bins=binz, color = '#80ff80', log_scale = (False,True))
        plt.axvline(obs, color='r')
        plt.axvline(CIL, color='k')
        plt.axvline(CIU, color='k')
        g.fig.suptitle(f'{dfname} {name} {obs:.2f};({CIL:.2f}-{CIU:.2f} numsim:{numsim})')
        g.savefig(f'{dfname}_{name}_bootstrap_hist_{numsim}simulations.png')
        g.savefig(f'{dfname}_{name}_bootstrap_hist_{numsim}simulations.eps')
        plt.close()


    sim_dMeans = pd.DataFrame(sim_dMeans)
    sim_dMedians = pd.DataFrame(sim_dMedians)
    sim_metaweights = pd.DataFrame(sim_metaweights)

    output_df = pd.concat([sim_dMeans, sim_dMedians, sim_metaweights], axis =1 )
    output_df.columns = ['sim_dMeans', 'sim_dMedians', 'sim_metaweights']
    output_df.to_csv(f'simulated_stats_bootstrap_{dfname}.csv')
    return summary_df


def pval(a,b, cluster_switch, number_simulations,dfname, adobe_switch, width, height,manual_xtick_switch,manual_xticks,):

############################################# Srtatuy
    numsim = number_simulations
    sim_dMeans = np.zeros(numsim)
    sim_dMedians = np.zeros(numsim)
    sim_metaweights = np.zeros(numsim)
    
    #c = pd.concat([a,b], axis =0)      # bigbox
    #print('bixbox first like this', c)
    #c = np.array(c)
    #print('bigbox then like array:', c)
    c = np.concatenate([a.to_numpy(), b.to_numpy()])
    print('bigbox then like array:', c)
    print('len box1:', len(a))   
    print('len box2:', len(b))
    print('len bigbox:', len(c))
   
    for i in range(numsim):
        print('number simulation:', i)
    #simulate sampling variation under assumptions
        sim1 = np.random.choice(c,len(a))
        sim2 = np.random.choice(c,len(b))
    #calculate stats on simulated data
        sim_dMean = np.mean(sim1) - np.mean(sim2)   
        sim_dMedian = np.median(sim1) - np.median(sim2)
        sim_metaweight = np.abs(sim_dMean) - np.abs(sim_dMedian)
    ### store stats 
        sim_dMeans[i] = sim_dMean
        sim_dMedians[i] = sim_dMedian
        sim_metaweights[i] = sim_metaweight

    # add up instances as or more extreme values under the nll / num sim
    ## we are doing 1 sided because it is absolute value 




        if cluster_switch > 0:
            print('not calculating p_value')
        elif cluster_switch < 0:

            #### dMean 

            obs1 = np.mean(a) - np.mean(b)
            obs2 = np.median(a) - np.median(b)
            obs3 = np.abs(obs1)-np.abs(obs2)



            ################################################# writing P-val to disk###########################
            if obs1 > 0:
                pval1 = (np.sum(sim_dMeans >= obs1) + np.sum(sim_dMean <= -obs1)) / numsim
            elif obs1 < 0:
                pval1 = (np.sum(sim_dMeans <= obs1) + np.sum(sim_dMeans >= -obs1)) / numsim
            else:
                #no real change in mean
                pval1 = 1

            #### dMedian  

            if obs2 > 0:
                pval2 = (np.sum(sim_dMedians >= obs2) + np.sum(sim_dMedians <= -obs2))/ numsim  
            elif obs2 < 0:
                pval2 = (np.sum(sim_dMedians >= -obs2) + np.sum(sim_dMedians <= obs2))/ numsim  
            elif obs2 == 0:
                #no real change in median
                pval2 = 1
 
            #### metaweight bounds
           
            if obs3 > 0:
                pval3 = (np.sum(sim_metaweights >= obs3)+ np.sum(sim_metaweights <= -obs3)) / numsim
            elif obs3 <0:
                pval3 = (np.sum(sim_metaweights >= -obs3)+ np.sum(sim_metaweights <= obs3)) / numsim
            elif obs3 ==0:
                #no real change in metaweight
                pval3=1        

            summary_dict = {
                'obs_dMean': obs1,
                'pval_dMean': pval1,

                'obs_dMedian': obs2,
                'pval_dMedian': pval2,

                'obs_metaweight': obs3,
                'pval_metaweight': pval3,
            }

            pval_df = (
                pd.DataFrame.from_dict(summary_dict, orient='index', columns=['value'])
                  .reset_index()
                  .rename(columns={'index': 'variable'})
            )
        
            pval_df = pval_df.T
            pval_df.to_csv(f'FNA_pvals_{dfname}.csv', index=False)

    stats = [
        ('sim_dMeans', sim_dMeans, obs1,pval1),
        ('sim_dMedians', sim_dMedians, obs2,pval2),
        ('sim_metaweights', sim_metaweights, obs3,pval3),]



###############################################  Getting Image ##################################
    if adobe_switch == 0 :
        for name, x, obs, pval in stats:
                binz = int(np.sqrt(len(x)))
                g = sns.displot(x, bins=binz, color = '#80ff80')
                plt.axvline(obs, color='r')
                g.fig.suptitle(f'{dfname} {name} pval: {pval:.3f} numsim:{numsim}')

                g.savefig(f'{dfname}_{name}_NHST_hist.png')
                g.savefig(f'{dfname}_{name}_NHST_hist.eps')
                plt.close()
    elif adobe_switch > 1: 
        print('creating adobe image')
        for name, x, obs, pval in stats:
                binz = int(np.sqrt(len(x)))
                g = sns.displot(x, bins=binz, color = '#bfbfff', log_scale=(False,True))
                ax = g.ax

        #################################################### X TICK MARKS #################################### 

                if manual_xtick_switch <0:
                    print('auto generating x ticks')
                else:
                    ax.set_xticks(manual_xticks)

        ################################################## Y TICK MARKS########################################
                ymax = numsim
                top = ymax * 1.2
                ax.set_ylim(0.4, top)
            # Automatically set ticks on log scale, base 10
                number_of_ticks = (np.log(ymax))+1   # 10 ^ number_of_ticks = ymax
                log_locator = ticker.LogLocator(base=10.0, subs=[1.0], numticks=number_of_ticks)
                ax.yaxis.set_major_locator(log_locator)
 

        ################################################ Final touches on TICK MARKS and AXIS
        
                ax.set_xlabel('')
                ax.set_ylabel('') #remove labels to make adobe easier 
        ################################################ Fitting to adobe ###################

    #add here if the code doesn't work again
        ############################################## AXES ################################################

                ax.tick_params(direction="in", width = 1, length = 10, which='both', labelsize=8)
                axis_thickness = 2
                ax.spines['bottom'].set_linewidth(axis_thickness)
                ax.spines['left'].set_linewidth(axis_thickness)
                ax.spines['top'].set_visible(True)
                ax.spines['right'].set_visible(True)
                ax.spines['top'].set_linewidth(axis_thickness)
                ax.spines['right'].set_linewidth(axis_thickness)

                plt.axvline(obs, color='#882255', linewidth=3)
                FIG= g.fig
                AX = g.ax
                fit_to_adobe(width_in_adobe = width, height_in_adobe = height,fig=FIG, ax=AX,outputname = f'{dfname}_{name}_NHST_hist_{numsim}_simulations', BAR=-1, ymax_bar=0, yticks_bar=0)
                plt.show()                
                plt.close()

    elif adobe_switch < 0:
        print('USER opt out of image')

    parser = argparse.ArgumentParser(description = 'input number simulation')
    parser.add_argument('number', help = 'number of simulations')
    args = parser.parse_args()

    sim_dMeans = pd.DataFrame(sim_dMeans)
    sim_dMedians = pd.DataFrame(sim_dMedians)
    sim_metaweights = pd.DataFrame(sim_metaweights)

    output_df = pd.concat([sim_dMeans, sim_dMedians, sim_metaweights], axis=1)
    output_df.columns = ['sim_dMeans', 'sim_dMedians', 'sim_metaweights']

    jobnumber = args.number

    output_df.to_csv(f'simulated_stats_NHST_{dfname}_jobnumber_{jobnumber}.csv', index=False)

    return output_df, pval_df



def get_image_only(x, manual_xtick_switch, manual_xticks, numsim, obs,width, height):
    print('ensure number simulations is the sum of all jobs')

    binz = int(np.sqrt(len(x)))
    g = sns.displot(x, bins=binz, color = '#bfbfff', edgecolor='#bfbfff', linewidth=4, log_scale=(False,True))
    ax = g.ax

    #################################################### X TICK MARKS #################################### 

    if manual_xtick_switch <0:
        print('auto generating x ticks')
    else:
        ax.set_xticks(manual_xticks)

    ################################################## Y TICK MARKS########################################
    ymax = int(numsim)
    print('ymax:', ymax)
    top = ymax * 1.2
    ax.set_ylim(0.4, top)

    # Automatically set ticks on log scale, base 10
    number_of_ticks = (np.log(ymax))+1   # 10 ^ number_of_ticks = ymax
    log_locator = ticker.LogLocator(base=10.0, subs=[1.0], numticks=number_of_ticks)
    ax.yaxis.set_major_locator(log_locator)

    ################################################ Final touches on TICK MARKS and AXIS

    ax.set_xlabel('')
    ax.set_ylabel('') #remove labels to make adobe easier 

    ################################################ Fitting to adobe ###################

    #add here if the code doesn't work again

    ############################################## AXES ################################################

    ax.tick_params(direction="in", width = 1, length =2 , which='both', labelsize=8)
    axis_thickness = 2
    ax.spines['bottom'].set_linewidth(axis_thickness)
    ax.spines['left'].set_linewidth(axis_thickness)
    ax.spines['top'].set_visible(True)
    ax.spines['right'].set_visible(True)
    ax.spines['top'].set_linewidth(axis_thickness)
    ax.spines['right'].set_linewidth(axis_thickness)

    plt.axvline(obs, color='#882255', linewidth=3)
    FIG = g.fig
    AX = g.ax
    fit_to_adobe(width_in_adobe = width, height_in_adobe = height,
                 fig=FIG, ax=AX,
                 outputname = f'NHST_hist_{numsim}_simulations',
                 BAR=-1, ymax_bar=0, yticks_bar=0)
    #plt.show()
    plt.close()



def get_image_only2(x, manual_xtick_switch, manual_xticks, 
numsim, obs,obs2,width, height, dfname, stat_vline_axis_switch):
    print('ensure number simulations is the sum of all jobs')

    binz = int(np.sqrt(len(x)))
    g = sns.displot(x, bins=binz, color = '#bfbfff', edgecolor='#bfbfff', linewidth=4, log_scale=(False,True))
    ax = g.ax

    #################################################### X TICK MARKS #################################### 

    if manual_xtick_switch <0:
        print('auto generating x ticks')
    else:
        ax.set_xticks(manual_xticks)

    ################################################## Y TICK MARKS########################################
    ymax = 10000
    print('ymax:', ymax)
    top = ymax * 1.2
    ax.set_ylim(0.4, top)

    # Automatically set ticks on log scale, base 10
    number_of_ticks = (np.log(ymax))+1   # 10 ^ number_of_ticks = ymax
    log_locator = ticker.LogLocator(base=10.0, subs=[1.0], numticks=number_of_ticks)
    ax.yaxis.set_major_locator(log_locator)

    ################################################ Final touches on TICK MARKS and AXIS

    ax.set_xlabel('')
    ax.set_ylabel('') #remove labels to make adobe easier 

    ################################################ Fitting to adobe ###################

    #add here if the code doesn't work again

    ############################################## AXES ################################################

    ax.tick_params(direction="in", width = 1, length =2 , which='both', labelsize=8)
    axis_thickness = 2
    ax.spines['bottom'].set_linewidth(axis_thickness)
    ax.spines['left'].set_linewidth(axis_thickness)
    ax.spines['top'].set_visible(True)
    ax.spines['right'].set_visible(True)
    ax.spines['top'].set_linewidth(axis_thickness)
    ax.spines['right'].set_linewidth(axis_thickness)
    if stat_vline_axis_switch > 1:
        plt.axvline(obs, color='#882255', linewidth=1)
        plt.axvline(obs2, color='#E69F00', linewidth=1)
    else:
        print('no mean and median axis vline')

    FIG = g.fig
    AX = g.ax
    fit_to_adobe(width_in_adobe = width, height_in_adobe = height,
                 fig=FIG, ax=AX,
                 outputname = f'hist_{dfname}_mean{obs}_median{obs2}',
                 BAR=-1, ymax_bar=0, yticks_bar=0)
    #plt.show()
    plt.close()



















