#%%
import numpy
import pprint
import os
from os.path import join as opj
import pandas as pd
# from pandas import MultiIndex as mi
# from tqdm import tqdm
# import time
# import multiprocessing as mp
# import math
import sys
sys.path.insert(0, os.path.abspath(r"C:\git_repos\tsklenar\dep_utilities"))
# import tim_utils
from tim_utils import read_a_pickle,write_list_pickle,write_dict_pickle
#%%
import matplotlib.pyplot as plt
import statsmodels.api as sm 
from statsmodels.formula.api import ols
import patsy 
from patsy import dmatrices
from statsmodels.graphics.api import abline_plot  
#%%
full_df=pd.read_pickle(r'E:\DEP_nrcs_gully_test6\gap_distance_results\cleaned_full_results_with_st_mlra.pkl')

no_sca_nan=full_df[full_df.sca.notnull()==True]

del(full_df)
no_sca_nan["unique_id"]=no_sca_nan.huc_12.astype("string")+no_sca_nan.flow_id.astype("string")
gully_heads=no_sca_nan[no_sca_nan.rel_len==0]
max_sca_vals=gully_heads.groupby(["res","snap_dist","unique_id"]).max(numeric_only=True)
max_sca_vals=max_sca_vals.reset_index()
max_sca_vals=max_sca_vals[["res","snap_dist","unique_id","sca"]]
max_sca_vals=max_sca_vals.rename(columns={"sca":"max_sca"})
gully_heads=gully_heads.merge(max_sca_vals,on=["res","snap_dist","unique_id"])
gully_heads=gully_heads[gully_heads.sca==gully_heads.max_sca]
absolute_sca_min=1.0/((1.0+(2.0**0.5))/2) #for a single 1m pixel
dropped_sca_zero_df=gully_heads[~(gully_heads.sca>=absolute_sca_min)]
gully_heads=gully_heads[(gully_heads.sca>=absolute_sca_min)] #remove near-zero scas
gully_heads=gully_heads[(gully_heads.spi.notnull()==True)] #remove null slope values
gully_heads["sca_ln"]=numpy.log(gully_heads.sca)
gully_heads["spi_ln"]=numpy.log(gully_heads.spi)
gully_heads["mod_spi_ln"]=numpy.log(gully_heads.mod_spi)
min_cti_val=gully_heads.cti.min()
gully_heads["shifted_cti"]=gully_heads.cti-min_cti_val+0.0001
gully_heads["shifted_cti_ln"]=numpy.log(gully_heads.shifted_cti)
gully_heads["slope"]=numpy.divide(gully_heads.spi,gully_heads.sca)
gully_heads["plan_curve"]=numpy.multiply(numpy.divide(gully_heads.cti,gully_heads.spi),-1)

gully_heads.to_pickle(r'E:\DEP_nrcs_gully_test6\gap_distance_results\gully_heads_for_stats.pkl')

