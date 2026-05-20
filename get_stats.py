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
string = 'raji.csv'
df = pd.read_csv(string, header = 0, index_col = 0)
df = df.drop('Cell_Type',axis =1)
print(df.head(3))




#Markers = ['CD19','TRO']


#df = df['CD19']

#binz = int(len(df)**0.5)
#a = sns.displot(df, bins =binz)
#a.savefig('CD19_hist.png')


b = np.mean(df, axis = 0)
print('mean:', b)

b = pd.DataFrame(b)
b.columns = ['means']


c = np.median(df, axis = 0)
print('medains:', c)

c = pd.DataFrame(c)
c.columns = ['medians']
df = df.T
print(df.head(3))

print(df.index)
c.index = df.index 

#print('means df')
#print(b.head(3))
print('medians df')
print(c.head(3))

# Merge on row index
merged = pd.merge(b,c,left_index=True,right_index=True)

print('merged df')
print(merged.head(3))

# Difference column
merged['weights'] = merged['means'] - merged['medians']

print(merged.head(3))

t2merged = merged[merged['medians'] < 5] 
t2merged = t2merged[t2merged['medians'] > 1]


print(t2merged.head(3))

#t2merged.columns = ['means','medians','weights']
#print(t2merged.head(3))


t2merged = t2merged.sort_values(by="means", ascending = False)

print('sorted_true', t2merged.head(3))

t2merged.to_csv('raji_median_between_1and5_sorted_stats.csv')



