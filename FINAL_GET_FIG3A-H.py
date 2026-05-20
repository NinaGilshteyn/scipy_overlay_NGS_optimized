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
import pandas as pd
### import my modules
from FINAL_mod_adobe_axis_size import fit_to_adobe
from mod_2Gene_Comparison import get_image_only2
from FINAL_overlay_function import gene_hist_overlay
print('hello worlds')
from mod_pmf import parametric

########################## input values #########################
#string to null data
string = 'pos_subset_rep1_DMSO.csv'
df = pd.read_csv(string, header = 0, index_col = 0)
df = df.drop('GeneName', axis = 1)
df = df.T
print(df.head(3))
YMAX = 10000
Markers = [
    'ENSG00000142937-RPS8',
    'ENSG00000203618-GP1BB',
    'ENSG00000156508-EEF1A1',
    'ENSG00000137818-RPLP1',
    'ENSG00000066279-ASPM',
    'ENSG00000147454-SLC25A37',
    'ENSG00000250361-GYPB',
    'ENSG00000164506-STXBP5',
    'ENSG00000140988-RPS2',
    'ENSG00000213934-HBG1',
    'ENSG00000225546-LINC02476',
    'ENSG00000130208-APOC1',
    'ENSG00000130203-APOE',
    'ENSG00000196565-HBG2',
    'ENSG00000130656-HBZ'
]

N = len(df)
tick_array1 = [1] #ADD HERE VALUES WHEN YOU WANT TO ADJUST X-AXIS
for i in Markers:
    A = np.median(df[i])
    B = np.mean(df[i])
    C = B-A
    print('input data', df[i])
    gene = f'{i}'+'DMSO'
    get_image_only2(x = df[i], manual_xtick_switch=-1, manual_xticks = tick_array1, 
numsim=N,obs = A, obs2 = B, 
width=102.4879, height=88.7811, dfname = gene, stat_vline_axis_switch =-1)
    get_image_only2(x = df[i], manual_xtick_switch=-1, manual_xticks = tick_array1, 
numsim=N,obs = A, obs2 = B, 
width=102.4879, height=88.7811, dfname = gene+'axvline', stat_vline_axis_switch =1 )


    a,b,c = parametric(df[i], f'{i}_DMSO', A, B, C, 
width_in_adobe=102.4879, height_in_adobe=88.7811,
axis_thickness=2,
manual_xtick_switch=-1,
manual_xticks=1,
input_ymax=10000,
ymax=YMAX,
manual_yticks=-1,
tick_tickness=1,
tick_length=3)
    print('parametric complete')

################################################
################################################

#string to null data
string = 'pos_subset_rep1_Dasa.csv'
#df = pd.read_csv(string, header = 0, index_col = None)
#print(df.head(3))

df = pd.read_csv(string, header = 0, index_col = 0)
df = df.drop('GeneName', axis = 1)
df = df.T


print(df.head(3))



YMAX = 10000
Markers = [
    'ENSG00000142937-RPS8',
    'ENSG00000203618-GP1BB',
    'ENSG00000156508-EEF1A1',
    'ENSG00000137818-RPLP1',
    'ENSG00000066279-ASPM',
    'ENSG00000147454-SLC25A37',
    'ENSG00000250361-GYPB',
    'ENSG00000164506-STXBP5',
    'ENSG00000140988-RPS2',
    'ENSG00000213934-HBG1',
    'ENSG00000225546-LINC02476',
    'ENSG00000130208-APOC1',
    'ENSG00000130203-APOE',
    'ENSG00000196565-HBG2',
    'ENSG00000130656-HBZ'
]

N = len(df)
tick_array1 = [1] #ADD HERE VALUES WHEN YOU WANT TO ADJUST X-AXIS
for i in Markers:
    A = np.median(df[i])
    B = np.mean(df[i])
    C = B-A
    print('input data', df[i])
    gene = f'{i}'+'Dasa'
    get_image_only2(x = df[i], manual_xtick_switch=-1, manual_xticks = tick_array1, 
numsim=N,obs = A, obs2 = B, 
width=102.4879, height=88.7811, dfname = gene, stat_vline_axis_switch =-1)
    get_image_only2(x = df[i], manual_xtick_switch=-1, manual_xticks = tick_array1, 
numsim=N,obs = A, obs2 = B, 
width=102.4879, height=88.7811, dfname = gene+'axvline', stat_vline_axis_switch =1 )


    a,b,c = parametric(df[i], f'{i}_DASA', A, B, C, 
width_in_adobe=102.4879, height_in_adobe=88.7811,
axis_thickness=2,
manual_xtick_switch=-1,
manual_xticks=1,
input_ymax=10000,
ymax=YMAX,
manual_yticks=-1,
tick_tickness=1,
tick_length=3)
    print('parametric complete')
