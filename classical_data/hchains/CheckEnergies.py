#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from glob import glob
import os, sys, re


# In[ ]:


for i in glob("*/*"):
    if os.path.exists(os.path.join(i,'Energy.csv'))==False:
        print(i)


# In[ ]:


df = pd.concat([pd.read_csv(i,index_col=0) for i in glob("*/*/Energy.csv")],axis=1).T.reset_index().drop(columns=['index']).melt(id_vars=['Name','Basis Set'],value_vars=['HF','CCSD','CASCI','SHCI'],var_name='Method',value_name='Energy').astype({'Energy':float})


# In[ ]:


df.to_excel("energies.xlsx")


# In[ ]:


os.getcwd()


# In[ ]:


sns.catplot(df,x='Name',y='Energy',hue='Method',col='Basis Set',kind='bar')


# In[ ]:


diffdf = []
for basis in df['Basis Set'].unique():
    for molecule in df['Name'].unique():
        subset = df[(df['Basis Set'] == basis) & (df['Name'] == molecule)]
        subset.loc[:, 'Energy'] = subset.loc[:, 'Energy'].values - subset.loc[subset['Method'] == 'SHCI', 'Energy'].values
        diffdf.append(subset)

diffdf = pd.concat(diffdf) 


# In[ ]:


sns.catplot(diffdf,x='Name',y='Energy',hue='Method',col='Basis Set',kind='bar')


# In[ ]:




